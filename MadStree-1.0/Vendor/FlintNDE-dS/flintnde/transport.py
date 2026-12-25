"""一般矩阵微分方程的普通点 Taylor 输运与统一奇点局部桥接。

实现按 ``Y'=A(z)Y`` 的列向量约定递推解系数。路径可以由用户完整指定，也可以在
已声明奇点的前提下沿直线自动分段；自描述 adaptive path 遇到奇点时，先自动选择
Frobenius、shearing 后 Frobenius 或认证的指数广义幂级数，在入射侧反解局部常数，
再在出射侧求值。普通段的 Cauchy 圆和步长严格留在最近奇点以内。

快速路径包括：``PartialFractionSystem`` 极点--留数递推；``sample_points``
段内 dense output（保存点不再需要成为路径节点）；嵌入式单链截断认证
（``transport_path_refined(..., certification_mode="embedded")``）。
"""

from __future__ import annotations

import os
import time
import warnings
from dataclasses import replace
from math import ceil, log2
from pathlib import Path
from typing import Any
from collections.abc import Sequence

from flint import acb, acb_mat, acb_poly, arb, ctx

from .boundary import ExponentialBoundary, FrobeniusBoundary
from .core import (
    acb_midpoint_matrix,
    relative_difference_inf,
    retained_serialization_digits,
)
from .local_solutions import (
    build_local_solution_basis,
    build_numerical_local_solution_basis,
)
from .savepoints import (
    SavePointWriter,
    singular_boundary_record_from_constants,
    vector_record,
)
from .singularities import RationalMatrixSystem
from .systems import AnalyticMatrixSystem, PartialFractionSystem
from .polynomial_letters import PolynomialLetterSystem
from .vertex_sectors import VertexAffineSystem, VertexSectorSystem, _b4_blocks_enabled, _physical_series


def vector_taylor_coefficients(
    matrix_coefficients: list[acb_mat], initial_vector: acb_mat
) -> list[acb_mat]:
    """递推 ``Y'=A Y`` 的一个或多个解列的 Taylor 系数。"""

    if not matrix_coefficients:
        raise ValueError("matrix coefficient list must not be empty")
    dimension = matrix_coefficients[0].nrows()
    if initial_vector.nrows() != dimension or initial_vector.ncols() < 1:
        raise ValueError("initial vector dimension mismatch")
    order = len(matrix_coefficients)
    if (dimension <= 2 and order >= 128) or (dimension <= 8 and order >= 256):
        return _convolution_series(matrix_coefficients, initial_vector)
    solution = [acb_mat(initial_vector)]
    for degree in range(len(matrix_coefficients)):
        total = acb_mat(dimension, initial_vector.ncols())
        for matrix_degree in range(degree + 1):
            total += matrix_coefficients[matrix_degree] * solution[degree - matrix_degree]
        solution.append(total / acb(degree + 1))
    return solution


def _convolution_series(matrices, initial):
    """按解的依赖顺序分治；仅在左半段已知后向右半段累加卷积。"""
    dimension = initial.nrows()
    solution = [acb_mat(initial)]
    rhs = [matrix * initial for matrix in matrices]
    kernels = {}

    def solve(left, right):
        if right - left <= 16:
            for i in range(left, right):
                total = rhs[i]
                for j in range(left, i):
                    total += matrices[i - j - 1] * solution[j + 1]
                solution.append(total / (i + 1))
            return
        middle = (left + right) // 2
        solve(left, middle)
        length = right - left - 1
        if length not in kernels:
            kernels[length] = [
                [acb_poly([matrix[i, k] for matrix in matrices[:length]]) for k in range(dimension)]
                for i in range(dimension)
            ]
        # 左块首项是 Y_{left+1}，右块 rhs[j] 取乘积的 j-left-1 阶。
        for column in range(initial.ncols()):
            block = [acb_poly([v[k, column] for v in solution[left + 1:middle + 1]])
                     for k in range(dimension)]
            for i, row in enumerate(kernels[length]):
                product = sum((a * b for a, b in zip(row, block)), acb_poly())
                for j in range(middle, right):
                    rhs[j][i, column] += product[j - left - 1]
        solve(middle, right)

    solve(0, len(matrices))
    return solution


def _matrix_column(matrix: acb_mat, column: int) -> acb_mat:
    """复制一个矩阵列，供逐物理解报告使用。"""

    result = acb_mat(matrix.nrows(), 1)
    for row in range(matrix.nrows()):
        result[row, 0] = matrix[row, column]
    return result


def evaluate_vector_series(coefficients: list[acb_mat], delta: acb) -> acb_mat:
    """用 Horner 法计算列向量 Taylor 多项式。"""

    if not coefficients:
        raise ValueError("solution coefficient list must not be empty")
    value = acb_mat(coefficients[-1])
    for coefficient in reversed(coefficients[:-1]):
        value = value * delta + coefficient
    return value


_VANDERMONDE_POWER_CACHE: list[tuple[tuple[acb, ...], acb_mat, int]] = []
_VANDERMONDE_POWER_CACHE_LIMIT = 8
_VANDERMONDE_POWER_CACHE_CELLS = 100_000


def _vandermonde_power_matrix(order: int, deltas: Sequence[acb]) -> tuple[acb_mat, bool]:
    """批量求值幂矩阵 ``P``（每行 ``[1, d, d^2, ...]``）的同模式段缓存。

    acb 不可散列，且工作位数下的十进制字符串键在 ulp 以内可碰撞，故按逐元素
    精确相等做线性检索：局部坐标为精确球时同值命中；带半径的球 ``==`` 恒假
    即恒 miss，只损失缓存不损失正确性。命中项移到队尾，容量按条目数与元素
    总数双封顶，防止大点集模式常驻内存。
    """

    for index in range(len(_VANDERMONDE_POWER_CACHE) - 1, -1, -1):
        cached_deltas, cached_power, precision = _VANDERMONDE_POWER_CACHE[index]
        if (
            precision == ctx.prec and cached_power.ncols() == order + 1
            and len(cached_deltas) == len(deltas)
            and cached_deltas[0] == deltas[0]
            and all(a == b for a, b in zip(cached_deltas, deltas))
        ):
            _VANDERMONDE_POWER_CACHE.pop(index)
            _VANDERMONDE_POWER_CACHE.append((cached_deltas, cached_power, precision))
            return cached_power, True
    rows = []
    for delta in deltas:
        row = [acb(1)]
        for _ in range(order):
            row.append(row[-1] * delta)
        rows.append(row)
    power = acb_mat(rows)
    if len(deltas) * (order + 1) <= _VANDERMONDE_POWER_CACHE_CELLS:
        _VANDERMONDE_POWER_CACHE.append((tuple(deltas), power, ctx.prec))
        while (
            len(_VANDERMONDE_POWER_CACHE) > _VANDERMONDE_POWER_CACHE_LIMIT
            or sum(
                len(entry[0]) * entry[1].ncols() for entry in _VANDERMONDE_POWER_CACHE
            )
            > _VANDERMONDE_POWER_CACHE_CELLS
        ):
            _VANDERMONDE_POWER_CACHE.pop(0)
    return power, False


def _evaluate_vector_series_vandermonde(
    coefficients: list[acb_mat], deltas: Sequence[acb]
) -> tuple[list[acb_mat], str]:
    """等距/同模式批量点值：幂矩阵一次乘替代逐分量子积树。

    ``P @ C`` 把逐 ``(行, 列)`` 分量的多点求值合并为一次 ``acb_mat`` 乘法，
    ``P`` 行为局部坐标幂次并按同模式段缓存复用；系数经 ``.table()`` 整表堆
    叠，避免逐元素派发。输出与既有路径同样做中点化；与逐点 Horner 只差求
    和重结合的舍入地板，球半径自证。
    """

    order = len(coefficients) - 1
    dimension = coefficients[0].nrows()
    column_count = coefficients[0].ncols()
    stacked = acb_mat([matrix.entries() for matrix in coefficients])
    # 幂表与乘积同时驻留；限制单批元素数，不改变点序。
    batch = max(1, _VANDERMONDE_POWER_CACHE_CELLS // (order + 1 + dimension * column_count))
    values = []
    cached = True
    for start in range(0, len(deltas), batch):
        power, hit = _vandermonde_power_matrix(order, deltas[start:start + batch])
        cached = cached and hit
        for flat in (power * stacked).table():
            values.append(acb_mat(dimension, column_count, [v.mid() for v in flat]))
    return values, ("vandermonde_cached" if cached else "vandermonde_fresh")


def evaluate_vector_series_many(
    coefficients: list[acb_mat],
    deltas: list[acb],
    *,
    fast_threshold: int = 8,
) -> tuple[list[acb_mat], str]:
    """批量计算同一 Taylor 向量多项式。

    同一输运节点覆盖的局部坐标按分量交给 FLINT ``acb_poly.evaluate``；大桶使用
    子积树/余数树快速多点求值，小桶使用 Horner，避免树构造固定开销。开启
    ``FH_VANDERMONDE``（缺省开）时，大桶改走幂矩阵一次乘：多分量批量点值
    合并为 ``P @ C``，``P`` 按同模式段缓存；单分量桶与关闭门禁时保持原路径。
    """

    if not coefficients:
        raise ValueError("solution coefficient list must not be empty")
    if not deltas:
        return [], "none"
    if fast_threshold < 2:
        raise ValueError("fast multipoint threshold must be at least 2")
    dimension = coefficients[0].nrows()
    column_count = coefficients[0].ncols()
    if any(
        coefficient.nrows() != dimension or coefficient.ncols() != column_count
        for coefficient in coefficients
    ):
        raise ValueError("solution coefficient matrices must have one common shape")
    if (
        os.environ.get("FH_VANDERMONDE", "1") == "1"
        and len(deltas) >= fast_threshold
        and dimension * column_count >= 2
    ):
        return _evaluate_vector_series_vandermonde(coefficients, deltas)
    algorithm = "fast" if len(deltas) >= fast_threshold else "iter"
    values = [acb_mat(dimension, column_count) for _ in deltas]
    for row in range(dimension):
        for column in range(column_count):
            polynomial = acb_poly(
                [coefficient[row, column] for coefficient in coefficients]
            )
            evaluated = polynomial.evaluate(deltas, algorithm=algorithm)
            for point_index, value in enumerate(evaluated):
                values[point_index][row, column] = value
    return [acb_midpoint_matrix(value) for value in values], algorithm


def _assign_dense_sample_points(
    sample_points: list[acb],
    path: list[acb],
    segment_radii: list[arb | None],
) -> list[tuple[int | None, acb | None]]:
    """把段内采样点路由到覆盖它的输运段，返回 ``(段号, 局部坐标)``。

    采样点必须严格位于某普通段的 Cauchy 圆盘内并落在线段范围内；恰为路径节点
    的点由节点 snapshot/保存机制覆盖，这里拒绝重复路由。采样点不改变路径，也
    不产生新的递推起点；绕行点则属于路径节点并建立新的递推起点。
    """

    assignments: list[tuple[int | None, acb | None]] = []
    for point in sample_points:
        chosen: tuple[int | None, acb | None] = (None, None)
        for index, (start, target) in enumerate(zip(path[:-1], path[1:])):
            local = point - start
            if abs(local).contains(0):
                raise ValueError(
                    f"sample point {point.str(retained_serialization_digits())} coincides with a path node; "
                    "use the node snapshot instead"
                )
            radius = segment_radii[index]
            if radius is None:
                continue
            step = target - start
            if not (abs(local) < radius and abs(local) <= abs(step)):
                continue
            ratio = local / step
            # 端点允许球半径级容差；与节点重合的点仍由 contains(0) 分支拒绝
            if not (
                abs(ratio.imag) <= arb("1e-12")
                and ratio.real >= arb("-1e-12")
                and ratio.real <= arb("1") + arb("1e-12")
            ):
                continue
            if chosen[0] is not None:
                raise ValueError(
                    f"sample point {point.str(retained_serialization_digits())} is covered by more than one segment"
                )
            chosen = (index, local)
        if chosen[0] is None:
            raise ValueError(
                f"sample point {point.str(retained_serialization_digits())} lies outside every segment Cauchy disk"
            )
        assignments.append(chosen)
    return assignments


def _sample_request(point: acb) -> dict[str, Any]:
    """为段内采样点构造保存记录请求。"""

    return {
        "coordinate": point.str(retained_serialization_digits()),
        "working_coordinate": point.str(retained_serialization_digits()),
        "classification": "ordinary",
        "singularity_identifier": None,
        "role": "sample",
    }


def build_straight_path(
    system: AnalyticMatrixSystem | PartialFractionSystem,
    start: acb,
    target: acb,
    *,
    step_fraction: float = 0.20,
) -> list[acb]:
    """按最近奇点距离的一定比例构造直线路径。"""

    if not 0 < step_fraction < 1:
        raise ValueError("step_fraction must lie between zero and one")
    points = [acb(start)]
    current = acb(start)
    direction = target - start
    total_distance = abs(direction)
    if total_distance.contains(0):
        return points
    if isinstance(system, PartialFractionSystem) and not system.poles:
        return [acb(start), acb(target)]
    unit = direction / total_distance
    for _ in range(100000):
        remaining = abs(target - current)
        if remaining.contains(0):
            return points
        radius = system.nearest_singularity_distance(current)
        proposed = radius * arb(str(step_fraction))
        step = remaining if float(remaining.mid()) <= float(proposed.mid()) else proposed
        current = acb(target) if step is remaining else current + unit * step
        points.append(acb(current))
        if abs(target - current).contains(0):
            return points
    raise RuntimeError("automatic path construction exceeded the segment limit")


def _resolve_transport_boundary(
    system: AnalyticMatrixSystem | RationalMatrixSystem,
    boundary: Any,
    path: list[acb],
    order: int,
    target_relative_error: arb | None,
) -> tuple[acb_mat, dict[str, Any] | None]:
    """把普通列向量或奇点 ``{a,b,C}`` 边界转换为首个执行点的列向量。"""

    start = getattr(path, "start_classification", None)
    if start is None or start.kind == "ordinary":
        if isinstance(boundary, (FrobeniusBoundary, ExponentialBoundary)):
            raise TypeError("singular boundary data require a singular path start")
        if not isinstance(boundary, acb_mat):
            raise TypeError("ordinary path start requires an acb_mat initial column vector")
        return acb_mat(boundary), None
    if not isinstance(system, RationalMatrixSystem):
        raise TypeError("singular {a,b,C} boundary requires its RationalMatrixSystem")
    working_system = getattr(path, "_working_system", None)
    if not isinstance(working_system, RationalMatrixSystem):
        raise TypeError("singular-start path lacks its exact working RationalMatrixSystem")
    inventory = working_system.singularity_inventory()
    record = inventory.find_finite(start.singularity_identifier)
    if record is None or record.location is None or record.location_exact is None:
        raise ValueError("singular boundary requires an exact Q(i) start point")
    basis = build_local_solution_basis(working_system, record.location_exact, order)
    constants, boundary_report = basis.resolve_boundary(boundary)
    local_point = path[0] - record.location
    vector = acb_midpoint_matrix(basis.evaluate(local_point) * constants.to_acb())
    method = (
        "regular_singular_boundary_initialization"
        if basis.method == "regular_singular_power_log"
        else f"{basis.method}_boundary_initialization"
    )
    report = _singular_initialization_report(
        basis,
        record,
        path,
        working_system,
        local_point,
        order,
        boundary_report,
        method,
        target_relative_error,
    )
    return vector, report


def _accuracy_target(value: Any | None) -> arb | None:
    """规范化可选相对精度目标，并拒绝无意义的阈值。"""

    if value is None:
        return None
    target = arb(str(value))
    if not 0 < target < 1:
        raise ValueError("target_relative_error must lie strictly between zero and one")
    return target


def _assess_formal_evaluation(
    evaluation: dict[str, Any],
    target_relative_error: arb | None,
) -> None:
    """评估实际选中分支的五阶诊断；失败只警告并保留计算结果。"""

    diagnostics = evaluation.get(
        "selected_branch_diagnostics", evaluation.get("branch_diagnostics", ())
    )
    issues: list[str] = []
    for index, diagnostic in enumerate(diagnostics, 1):
        sector_index = diagnostic.get("sector_index", index)
        ratio_text = diagnostic.get("next_five_over_previous_five")
        decreasing = diagnostic.get("next_five_over_previous_five_below_one")
        if decreasing is not True:
            ratio_label = "undefined" if ratio_text is None else ratio_text
            issues.append(
                f"in sector {sector_index} the ratio between consecutive "
                f"five-term blocks is {ratio_label}, which is not below 1"
            )
        refinement_text = diagnostic.get("five_order_relative_refinement")
        if target_relative_error is not None:
            meets_target = (
                refinement_text is not None
                and arb(refinement_text) < target_relative_error
            )
            diagnostic["target_relative_error"] = target_relative_error.str(retained_serialization_digits())
            diagnostic["five_order_relative_refinement_meets_target"] = bool(meets_target)
            if not meets_target:
                refinement_label = "undefined" if refinement_text is None else refinement_text
                issues.append(
                    f"in sector {sector_index} the five-term relative refinement "
                    f"{refinement_label} does not meet the target "
                    f"{target_relative_error.str(12)}"
                )
    evaluation["formal_accuracy_checks_passed"] = not issues
    evaluation["formal_accuracy_issues"] = issues
    if issues:
        warnings.warn(
            "the formal-asymptotic series is not converging reliably, so the "
            "result is retained but not certified: " + "; ".join(issues),
            UserWarning,
            stacklevel=3,
        )


def _transport_points_and_save_requests(path: list[Any]) -> tuple[list[acb], tuple[dict[str, Any], ...]]:
    """解析普通 ``list`` 中的 ``(coordinate,"save")``，并保留 AdaptivePath 元数据。"""

    adaptive_requests = getattr(path, "save_requests", None)
    if adaptive_requests is not None:
        return path, tuple(adaptive_requests)
    points: list[acb] = []
    requests: list[dict[str, Any]] = []
    for index, item in enumerate(path):
        tagged = isinstance(item, (list, tuple)) and len(item) == 2 and item[1] == "save"
        value = item[0] if tagged else item
        point = acb(value)
        points.append(point)
        if tagged:
            requests.append(
                {
                    "coordinate": point.str(retained_serialization_digits()),
                    "working_coordinate": point.str(retained_serialization_digits()),
                    "classification": "ordinary",
                    "singularity_identifier": None,
                    "role": "path",
                    "execution_index": index,
                }
            )
    return points, tuple(requests)


def _writer_for_requests(
    requests: tuple[dict[str, Any], ...],
    output_directory: str | Path | None,
    summary_filename: str,
    digits: int,
    enabled: bool,
) -> SavePointWriter | None:
    """只在路径确有 save 标签时建立输出根。"""

    if not enabled or not requests:
        return None
    return SavePointWriter(
        Path.cwd() if output_directory is None else Path(output_directory),
        summary_filename=summary_filename,
        digits=digits,
    )


def _write_ordinary_requests(
    writer: SavePointWriter | None,
    requests: tuple[dict[str, Any], ...],
    execution_index: int,
    vector: acb_mat,
) -> None:
    """在指定执行点完成后立即保存全部对应 ordinary 标签。"""

    if writer is None:
        return
    for request in requests:
        if request["classification"] == "ordinary" and request["execution_index"] == execution_index:
            writer.write(
                request,
                {
                    "resultType": "ordinary_vector",
                    "result": vector_record(vector, writer.digits),
                },
            )


def _write_singular_start_request(
    writer: SavePointWriter | None,
    requests: tuple[dict[str, Any], ...],
    path: list[acb],
    boundary: Any,
    order: int,
) -> None:
    """把已验证的奇点起点恢复为对应局部基的可复用边界。"""

    if writer is None:
        return
    start_requests = [
        request
        for request in requests
        if request["classification"] != "ordinary" and request["role"] == "start"
    ]
    if not start_requests:
        return
    working_system = getattr(path, "_working_system", None)
    if not isinstance(working_system, RationalMatrixSystem):
        raise TypeError("saved singular start requires its exact RationalMatrixSystem")
    inventory = working_system.singularity_inventory()
    for request in start_requests:
        if not isinstance(boundary, (FrobeniusBoundary, ExponentialBoundary)):
            raise TypeError("saved singular start requires a certified singular boundary")
        record = inventory.find_finite(request["singularity_identifier"])
        if record is None or record.location_exact is None:
            raise ValueError("saved singular start requires an exact Q(i) finite center")
        basis = build_local_solution_basis(working_system, record.location_exact, order)
        constants, _report = basis.resolve_boundary(boundary)
        if basis.method == "regular_singular_power_log" and isinstance(
            boundary, FrobeniusBoundary
        ):
            result_type = "frobenius_boundary"
            result = {
                "schema": "flintnde_frobenius_boundary_v1",
                "terms": boundary.to_json(),
                "localBasisMethod": basis.method,
            }
        else:
            result_type, result = singular_boundary_record_from_constants(
                basis, constants.to_acb(), writer.digits
            )
        writer.write(
            request,
            {
                "resultType": result_type,
                "result": result,
            },
        )


def _write_singular_bridge_requests(
    writer: SavePointWriter | None,
    requests: tuple[dict[str, Any], ...],
    singularity_identifier: str,
    basis: Any,
    constants: acb_mat,
) -> None:
    """在 continuation-ready bridge 的入射侧反解后即时保存中间奇点边界。"""

    if writer is None:
        return
    for request in requests:
        if (
            request["classification"] != "ordinary"
            and request["role"] == "detour"
            and request["singularity_identifier"] == singularity_identifier
        ):
            result_type, result = singular_boundary_record_from_constants(
                basis, constants, writer.digits
            )
            writer.write(request, {"resultType": result_type, "result": result})


def _write_singular_target_request(
    writer: SavePointWriter | None,
    requests: tuple[dict[str, Any], ...],
    path: list[acb],
    vector: acb_mat,
    order: int,
) -> None:
    """由终点入射匹配值反解局部常数，再输出可复用的 Frobenius 领头数据。"""

    if writer is None:
        return
    target_requests = [
        request
        for request in requests
        if request["classification"] != "ordinary" and request["role"] == "target"
    ]
    if not target_requests:
        return
    working_system = getattr(path, "_working_system", None)
    if not isinstance(working_system, RationalMatrixSystem):
        raise TypeError("saved singular target requires its exact RationalMatrixSystem")
    inventory = working_system.singularity_inventory()
    for request in target_requests:
        record = inventory.find_finite(request["singularity_identifier"])
        if record is None or record.location is None or record.location_exact is None:
            raise ValueError("saved singular target requires an exact Q(i) finite center")
        basis = build_local_solution_basis(working_system, record.location_exact, order)
        if not basis.continuation_ready:
            raise NotImplementedError(
                f"saving a singular target requires a local basis that supports "
                f"continuation, but the basis built with method '{basis.method}' "
                f"does not; remove this save request or supply an exact rational "
                f"system"
            )
        constants = basis.evaluate(path[-1] - record.location).solve(vector)
        result_type, result = singular_boundary_record_from_constants(
            basis, constants, writer.digits
        )
        writer.write(
            request,
            {
                "resultType": result_type,
                "result": result,
            },
        )


def _singular_initialization_report(
    basis: Any,
    record: Any,
    path: list[acb],
    working_system: RationalMatrixSystem,
    local_point: acb,
    order: int,
    boundary_report: dict[str, Any],
    method: str,
    target_relative_error: arb | None,
) -> dict[str, Any]:
    """构造奇点起点的统一初始化报告，并附加局部求值诊断。

    单列 ``transport_path`` 与批量 ``_resolve_frobenius_boundary_batch`` 共用；
    两者只在 ``method`` 标签上不同。
    """

    report = {
        "segment_index": 0,
        "method": method,
        "singularity_identifier": record.identifier,
        "singularity": record.location_exact,
        "working_variable": getattr(path, "working_variable", working_system.variable_name),
        "ordinary_match_point": path[0].str(retained_serialization_digits()),
        "local_coordinate": local_point.str(retained_serialization_digits()),
        "order": order,
        "maximum_log_degree": basis.maximum_log_degree,
        "local_basis": basis.manifest,
        "branch_convention": "python-flint principal acb log/power branch",
        "boundary": boundary_report,
    }
    evaluation_report = basis.evaluation_report(local_point)
    if evaluation_report is not None:
        selected_sectors = sorted(
            {
                item["verified_sector"]
                for item in boundary_report.get("term_resolutions", ())
                if "verified_sector" in item
            }
        )
        if selected_sectors:
            diagnostics = evaluation_report.get("branch_diagnostics", ())
            evaluation_report["selected_sector_indices"] = selected_sectors
            evaluation_report["selected_branch_diagnostics"] = [
                {**diagnostics[index - 1], "sector_index": index}
                for index in selected_sectors
                if 0 < index <= len(diagnostics)
            ]
        _assess_formal_evaluation(evaluation_report, target_relative_error)
        report["local_evaluation"] = evaluation_report
    return report


def _transport_ordinary_segment(
    analytic_system: AnalyticMatrixSystem | PartialFractionSystem,
    vector_or_vectors: acb_mat,
    start: acb,
    target: acb,
    index: int,
    *,
    order: int,
    radius_fraction: float,
    sample_count: int | None,
    method_label: str,
    first_step: dict | None = None,
    endpoint_only: bool = False,
    extra_report: dict[str, Any] | None = None,
) -> tuple[acb_mat, dict[str, Any], list[acb_mat] | None]:
    """执行一个普通点 Taylor 段并返回推进后的矢量、段报告与解系数。

    单列 ``transport_path`` 与多列 ``_transport_frobenius_boundary_batch`` 共用；
    保存点写入、snapshot 收集和逐列报告由调用方负责。返回的解系数供段内 dense
    output 求值与嵌入式截断认证的前缀求值复用；``PartialFractionSystem`` 走极点
    状态递推直接得到解系数，不做 Cauchy 采样。仅需端点且延迟回基通过时不返回系数。
    """

    unbounded_polynomial = (
        isinstance(analytic_system, (PartialFractionSystem, PolynomialLetterSystem)) and not analytic_system.poles
    )
    nearest = (
        None
        if unbounded_polynomial
        else analytic_system.nearest_singularity_distance(start)
    )
    radius = None if nearest is None else acb(nearest * arb(str(radius_fraction)))
    delta = target - start
    if radius is not None and float(abs(delta).mid()) >= float(abs(radius).mid()):
        raise ValueError(
            f"{analytic_system.name}: segment {index} leaves its Cauchy disk; refine the path"
        )
    segment_clock = time.perf_counter()
    delayed = (
        endpoint_only and first_step is None and order > 1
        and isinstance(analytic_system, (VertexAffineSystem, VertexSectorSystem))
        and analytic_system.eigen is not None
        and not (_b4_blocks_enabled(vector_or_vectors.ncols())
                 and analytic_system.eigen.source_pieces is not None)
    )
    if isinstance(analytic_system, (PartialFractionSystem, PolynomialLetterSystem)):
        if delayed:
            inverse = analytic_system.eigen.global_v_inverse
            tail = list(analytic_system._eigen_tail(start, order, vector_or_vectors))
            endpoint = vector_or_vectors + (inverse * evaluate_vector_series(tail, delta)) * delta
            # 回基后若相消损及输出位数，用同一组本征系数恢复逐阶物理基求值。
            bits = ceil(retained_serialization_digits() * log2(10))
            if all(v.is_finite() and v.rel_accuracy_bits() >= bits for v in endpoint.entries()):
                solution_coefficients = None
            else:
                solution_coefficients = _physical_series(vector_or_vectors, inverse, tail)
        elif first_step is None:
            solution_coefficients = analytic_system.solution_taylor_coefficients(
                start, order, vector_or_vectors
            )
        else:
            # 同一请求的首段初值相同，后续段不能再共享解。
            if "coefficients" not in first_step:
                first_step["coefficients"] = analytic_system.solution_taylor_coefficients(
                    start, first_step["order"], vector_or_vectors
                )
            solution_coefficients = first_step["coefficients"][:order + 1]
        method = f"{method_label}_{analytic_system.recurrence_method}"
        reported_sample_count = None
    else:
        matrix_coefficients = analytic_system.taylor_matrix_coefficients(
            start,
            order,
            radius=radius,
            sample_count=sample_count,
        )
        solution_coefficients = vector_taylor_coefficients(
            matrix_coefficients, vector_or_vectors
        )
        method = method_label
        reported_sample_count = sample_count or max(32, 2 * order)
    if solution_coefficients is not None:
        endpoint = evaluate_vector_series(solution_coefficients, delta)
    result = acb_midpoint_matrix(endpoint)
    elapsed = time.perf_counter() - segment_clock
    report: dict[str, Any] = {
        "segment_index": index,
        "method": method,
        "order": order,
        "sample_count": reported_sample_count,
        "step_over_convergence_radius": (
            0.0 if nearest is None else float((abs(delta) / nearest).mid())
        ),
        "cauchy_radius_over_nearest_singularity": (
            None if nearest is None else radius_fraction
        ),
        "entire_polynomial_connection": nearest is None,
        "elapsed_seconds": elapsed,
    }
    if extra_report:
        report.update(extra_report)
    return result, report, solution_coefficients


def transport_path(
    system: AnalyticMatrixSystem | PartialFractionSystem | RationalMatrixSystem,
    initial_vector: Any,
    path: list[acb],
    *,
    order: int,
    sample_count: int | None = None,
    radius_fraction: float = 0.60,
    target_relative_error: Any | None = None,
    save_output_directory: str | Path | None = None,
    save_summary_filename: str = "flintnde_save_points.json",
    save_digits: int | None = None,
    write_save_points: bool = True,
    sample_points: list[Any] | None = None,
    collect_patches: bool = False,
) -> tuple[list[acb_mat], list[dict[str, Any]], float, list[dict[str, Any]] | None]:
    """沿普通路径或含统一奇点 bridge 的 adaptive path 输运列向量。

    普通 ``list[acb]`` 保持原接口。由 ``build_adaptive_path`` 返回的列表子类可和
    ``RationalMatrixSystem`` 直接配合；主函数在开始计算前读取全部 transition，确认
    哪些线段需要从奇点局部基反向求常数。

    ``sample_points`` 是段内 dense output 求值点：不改变路径，逐段复用局部解
    Taylor 系数 Horner 求值；启用保存时其结果以 ``role="sample"`` 记录写入。
    ``collect_patches=True`` 时额外返回逐段解系数补丁，供嵌入式截断认证复用。
    启用 ``sample_points`` 或 ``collect_patches`` 时返回四元组，第四个元素为
    ``{"sample_results": [...], "patches": [...] | None}``；否则保持既有三返回値。
    """

    path, save_requests = _transport_points_and_save_requests(path)
    if len(path) < 2:
        raise ValueError("transport path needs at least two points")
    if not 0 < radius_fraction < 1:
        raise ValueError("radius_fraction must lie between zero and one")
    accuracy_target = _accuracy_target(target_relative_error)
    if save_digits is None:
        save_digits = retained_serialization_digits()
    writer = _writer_for_requests(
        save_requests,
        save_output_directory,
        save_summary_filename,
        save_digits,
        write_save_points,
    )
    transitions = getattr(path, "_transitions", None)
    specialization_report: dict[str, Any] | None = None
    if isinstance(system, RationalMatrixSystem):
        if transitions is None:
            raise TypeError(
                "RationalMatrixSystem transport requires a path returned by build_adaptive_path"
            )
        working_system = getattr(path, "_working_system")
        inventory = working_system.singularity_inventory()
        specialized, specialization_report = (
            working_system.specialize_polynomial_simple_poles(inventory)
        )
        analytic_system = (
            specialized
            if specialized is not None
            else working_system.to_analytic_system(inventory)
        )
    else:
        if transitions is not None and any(
            item.get("method") == "regular_singular_bridge" for item in transitions
        ):
            raise TypeError(
                "a path with singular local bridges must receive its RationalMatrixSystem"
            )
        working_system = None
        inventory = None
        analytic_system = system

    total_clock = time.perf_counter()
    dense_points = (
        None if sample_points is None else [acb(value) for value in sample_points]
    )
    dense_by_segment: dict[int, list[tuple[int, acb]]] = {}
    if dense_points:
        segment_radii: list[arb | None] = []
        for segment_index, segment_start in enumerate(path[:-1]):
            transition = (
                transitions[segment_index]
                if transitions is not None
                else {"method": "ordinary_taylor"}
            )
            if transition["method"] == "regular_singular_bridge":
                segment_radii.append(None)
            else:
                segment_radii.append(
                    (
                        abs(path[segment_index + 1] - segment_start) * arb(2)
                        if isinstance(analytic_system, PartialFractionSystem)
                        and not analytic_system.poles
                        else analytic_system.nearest_singularity_distance(segment_start)
                        * arb(str(radius_fraction))
                    )
                )
        assignments = _assign_dense_sample_points(dense_points, path, segment_radii)
        for dense_index, (segment_index, local) in enumerate(assignments):
            if segment_index is not None and local is not None:
                dense_by_segment.setdefault(segment_index, []).append((dense_index, local))
    patches: list[dict[str, Any]] | None = [] if collect_patches else None
    sample_results: list[dict[str, Any]] = []
    vector, boundary_report = _resolve_transport_boundary(
        system, initial_vector, path, order, accuracy_target
    )
    snapshots = [acb_mat(vector)]
    reports: list[dict[str, Any]] = (
        [] if boundary_report is None else [boundary_report]
    )
    _write_singular_start_request(writer, save_requests, path, initial_vector, order)
    _write_ordinary_requests(writer, save_requests, 0, vector)
    for index, (start, target) in enumerate(zip(path[:-1], path[1:]), start=1):
        transition = (
            transitions[index - 1]
            if transitions is not None
            else {"method": "ordinary_taylor"}
        )
        step_reports = [
            report
            for report in getattr(path, "step_reports", ())
            if report["execution_segment_index"] == index
        ]
        if transition["method"] == "regular_singular_bridge":
            if working_system is None or inventory is None:
                raise TypeError("singular local bridge requires an exact Q(i) working system")
            singularity = transition["singularity"]
            record = inventory.find_finite(singularity.singularity_identifier)
            if record is None or record.location is None:
                raise ValueError("local bridge singularity is absent from the working inventory")
            if record.location_exact is None:
                raise ValueError(
                    f"{record.identifier}: exact local bridge currently requires a Q(i) root"
                )
            segment_clock = time.perf_counter()
            basis = build_local_solution_basis(working_system, record.location_exact, order)
            if not basis.continuation_ready:
                raise NotImplementedError(
                    f"the local basis built with method '{basis.method}' cannot "
                    f"carry the path through this internal singularity because the "
                    f"required Stokes connection data are unavailable; reroute the "
                    f"path around the singularity or use an exact rational system"
                )
            incoming_basis = basis.evaluate(start - record.location)
            constants = incoming_basis.solve(vector)
            _write_singular_bridge_requests(
                writer,
                save_requests,
                record.identifier,
                basis,
                constants,
            )
            vector = acb_midpoint_matrix(
                basis.evaluate(target - record.location) * constants
            )
            elapsed = time.perf_counter() - segment_clock
            snapshots.append(acb_mat(vector))
            _write_ordinary_requests(writer, save_requests, index, vector)
            ratios = [
                report["step_over_convergence_radius"] for report in step_reports
            ]
            bridge_report = {
                    "segment_index": index,
                    "method": f"{basis.method}_bridge",
                    "singularity_identifier": record.identifier,
                    "singularity": record.location_exact,
                    "order": order,
                    "maximum_log_degree": basis.maximum_log_degree,
                    "local_basis": basis.manifest,
                    "branch_convention": "python-flint principal acb log/power branch",
                    "step_over_convergence_radius": ratios,
                    "maximum_step_over_convergence_radius": max(
                        (value for value in ratios if value is not None), default=None
                    ),
                    "elapsed_seconds": elapsed,
                }
            incoming_evaluation = basis.evaluation_report(start - record.location)
            outgoing_evaluation = basis.evaluation_report(target - record.location)
            if incoming_evaluation is not None or outgoing_evaluation is not None:
                if incoming_evaluation is not None:
                    _assess_formal_evaluation(incoming_evaluation, accuracy_target)
                if outgoing_evaluation is not None:
                    _assess_formal_evaluation(outgoing_evaluation, accuracy_target)
                bridge_report["local_evaluation"] = {
                    "incoming": incoming_evaluation,
                    "outgoing": outgoing_evaluation,
                }
            reports.append(bridge_report)
            if patches is not None:
                patches.append({"segment_index": index, "method": "singular_bridge"})
            continue

        segment_dense = dense_by_segment.get(index - 1, [])
        vector, segment_report, solution_coefficients = _transport_ordinary_segment(
            analytic_system,
            vector,
            start,
            target,
            index,
            endpoint_only=patches is None and not segment_dense,
            order=order,
            radius_fraction=radius_fraction,
            sample_count=sample_count,
            method_label="ordinary_taylor",
            extra_report=(
                {"system_specialization": specialization_report}
                if specialization_report is not None
                else None
            ),
        )
        snapshots.append(acb_mat(vector))
        _write_ordinary_requests(writer, save_requests, index, vector)
        reports.append(segment_report)
        if patches is not None:
            patches.append(
                {
                    "segment_index": index,
                    "method": segment_report["method"],
                    "center": start,
                    "delta": target - start,
                    "order": order,
                    "solution_coefficients": solution_coefficients,
                }
            )
        dense_values, dense_algorithm = ([], "none")
        if segment_dense:
            dense_values, dense_algorithm = evaluate_vector_series_many(
                solution_coefficients,
                [local for _dense_index, local in segment_dense],
            )
        segment_report["dense_evaluation"] = {
            "algorithm": dense_algorithm,
            "point_count": len(segment_dense),
        }
        for (dense_index, _local), dense_value in zip(segment_dense, dense_values):
            if writer is not None:
                writer.write(
                    _sample_request(dense_points[dense_index]),
                    {
                        "resultType": "ordinary_vector",
                        "result": vector_record(dense_value, writer.digits),
                    },
                )
            sample_results.append(
                {
                    "coordinate": dense_points[dense_index].str(retained_serialization_digits()),
                    "segment_index": index,
                    "evaluation_algorithm": dense_algorithm,
                    "value": acb_mat(dense_value),
                }
            )
    _write_singular_target_request(writer, save_requests, path, vector, order)
    if writer is not None:
        writer.finalize()
    if dense_points or patches is not None:
        return (
            snapshots,
            reports,
            time.perf_counter() - total_clock,
            {"sample_results": sample_results, "patches": patches},
        )
    return snapshots, reports, time.perf_counter() - total_clock


def _resolve_frobenius_boundary_batch(
    system: RationalMatrixSystem,
    boundaries: list[FrobeniusBoundary],
    path: list[acb],
    order: int,
    target_relative_error: arb | None,
    known_roots: Sequence[Any] | None = None,
    numerical_roots: Sequence[Any] | None = None,
    numerical_precision_digits: int | None = None,
    column_weights: Sequence[Any] | None = None,
    preparation: dict[str, Any] | None = None,
    basis_letters: Any = None,
) -> tuple[acb_mat, list[dict[str, Any]]]:
    """一次构造局部基，并把多个 Frobenius 边界变成同一匹配点的解列。

    ``numerical_roots`` 提供小数化证书谱时改走数值 Frobenius 路线：局部矩阵
    仍从精确有理系统提取，谱判定与 ``{a,b,C}`` 匹配按斩杀线执行。
    ``column_weights`` 提供与 ``boundaries`` 等长的权重时，在匹配点先按
    ``Y w`` 合成物理向量列，后续普通段只输运该向量（``U(Yw)=(UY)w``）。
    ``preparation`` 是调用方持有的跨链准备缓存：高阶链存入的 exact 局部基
    按前缀性质复用给低阶链（逐位一致，与独立低阶构造等价），不支持前缀
    视图的构造或数值路线则独立重建；``basis_letters`` 提供与 ``fast_system``
    同源的已认证 letter 系统且走 exact 路线时，局部基改经 ``polynomial_letters``
    委托构造（数值路线不受该参数影响，始终用完整有理系统）。
    """

    start = getattr(path, "start_classification", None)
    if start is None or start.kind != "regular_singular":
        raise TypeError("Frobenius batch requires a regular-singular path start")
    working_system = getattr(path, "_working_system", None)
    if not isinstance(working_system, RationalMatrixSystem):
        raise TypeError("Frobenius batch path lacks its exact working RationalMatrixSystem")
    inventory = working_system.singularity_inventory()
    record = inventory.find_finite(start.singularity_identifier)
    if record is None or record.location is None or record.location_exact is None:
        raise ValueError("Frobenius batch requires an exact Q(i) start point")
    if numerical_roots is not None:
        basis = build_numerical_local_solution_basis(
            working_system,
            record.location_exact,
            order,
            known_roots=numerical_roots,
            input_precision_digits=numerical_precision_digits,
        )
    else:
        basis_system = working_system
        if basis_letters is not None and os.environ.get(
            "FH_BOUNDARY_LETTERS_BASIS", "1"
        ) == "1":
            basis_system = replace(working_system, polynomial_letters=basis_letters)
        basis = None
        cached = preparation.get("local_basis") if preparation is not None else None
        if cached is not None and cached[1] >= order and cached[2] is basis_letters:
            basis = cached[0] if cached[1] == order else cached[0].prefix_view(order)
            if basis is None:
                basis = build_local_solution_basis(
                    basis_system, record.location_exact, order, known_roots=known_roots
                )
        else:
            basis = build_local_solution_basis(
                basis_system, record.location_exact, order, known_roots=known_roots
            )
            if preparation is not None:
                preparation["local_basis"] = (basis, order, basis_letters)
    local_point = path[0] - record.location
    evaluated_basis = basis.evaluate(local_point)
    vectors = acb_mat(system.dimension, len(boundaries))
    reports: list[dict[str, Any]] = []
    for column, boundary in enumerate(boundaries):
        constants, boundary_report = basis.resolve_boundary(boundary)
        constant_matrix = (
            constants if isinstance(constants, acb_mat) else constants.to_acb()
        )
        vector = acb_midpoint_matrix(evaluated_basis * constant_matrix)
        for row in range(system.dimension):
            vectors[row, column] = vector[row, 0]
        report = _singular_initialization_report(
            basis,
            record,
            path,
            working_system,
            local_point,
            order,
            boundary_report,
            "regular_singular_boundary_initialization_batch",
            target_relative_error,
        )
        reports.append(report)
    if column_weights is not None:
        weight_column = acb_mat([[acb(weight)] for weight in column_weights])
        vectors = vectors * weight_column
    return vectors, reports


def _transport_frobenius_boundary_batch(
    system: RationalMatrixSystem,
    boundaries: list[FrobeniusBoundary],
    path: list[acb],
    *,
    order: int,
    radius_fraction: float,
    target_relative_error: arb | None,
    collect_patches: bool = False,
    known_roots: Sequence[Any] | None = None,
    fast_system: PartialFractionSystem | None = None,
    numerical_roots: Sequence[Any] | None = None,
    numerical_precision_digits: int | None = None,
    column_weights: Sequence[Any] | None = None,
    preparation: dict[str, Any] | None = None,
) -> tuple[
    list[acb_mat], list[dict[str, Any]], list[dict[str, Any]], float,
    list[dict[str, Any]] | None,
]:
    """共享局部基和普通段矩阵系数，批量输运多个 Frobenius 解列。

    ``collect_patches=True`` 时额外返回逐段解系数补丁，供嵌入式截断认证的
    前缀求值复用。``fast_system`` 提供已认证极点的 letter 部分分式系统时，
    普通段直接走极点递推；exact 路线开 ``FH_BOUNDARY_LETTERS_BASIS``
    （缺省开）时，局部基同样经该 letter 系统委托构造。``numerical_roots``
    提供小数化证书谱时，起点局部基走数值 Frobenius 路线。``column_weights``
    提供物理权重时，匹配点先合成单个加权向量列，普通段只输运该列。
    ``preparation`` 是调用方持有的跨链准备缓存（奇点清单、解析系统、exact
    局部基前缀）；同一物理准备在主/参考链间只计算一次。
    """

    path, save_requests = _transport_points_and_save_requests(path)
    if save_requests:
        raise NotImplementedError("Frobenius batch does not yet support save points")
    if len(path) < 2:
        raise ValueError("transport path needs at least two points")
    if not 0 < radius_fraction < 1:
        raise ValueError("radius_fraction must lie between zero and one")
    transitions = getattr(path, "_transitions", None)
    if transitions is None or any(
        item.get("method") != "ordinary_taylor" for item in transitions
    ):
        raise NotImplementedError(
            "Frobenius batch currently requires an ordinary path after the singular launch"
        )
    working_system = getattr(path, "_working_system", None)
    if not isinstance(working_system, RationalMatrixSystem):
        raise TypeError("Frobenius batch path lacks its exact working RationalMatrixSystem")
    if preparation is not None and "inventory" in preparation:
        inventory = preparation["inventory"]
    else:
        inventory = working_system.singularity_inventory()
        if preparation is not None:
            preparation["inventory"] = inventory
    if fast_system is not None:
        analytic_system = fast_system
    elif preparation is not None and "analytic_system" in preparation:
        analytic_system = preparation["analytic_system"]
    else:
        specialized = None
        if working_system.block_partition:
            specialized, _specialization_report = working_system.specialize_polynomial_simple_poles(inventory)
        analytic_system = (
            specialized if specialized is not None
            else working_system.to_analytic_system(inventory)
        )
        if preparation is not None:
            preparation["analytic_system"] = analytic_system
    total_clock = time.perf_counter()
    vectors, boundary_reports = _resolve_frobenius_boundary_batch(
        system,
        boundaries,
        path,
        order,
        target_relative_error,
        known_roots,
        numerical_roots,
        numerical_precision_digits,
        column_weights,
        preparation,
        basis_letters=fast_system,
    )
    column_count = 1 if column_weights is not None else len(boundaries)
    snapshots = [acb_mat(vectors)]
    reports: list[dict[str, Any]] = []
    patches: list[dict[str, Any]] | None = [] if collect_patches else None
    for index, (start, target) in enumerate(zip(path[:-1], path[1:]), start=1):
        vectors, segment_report, solution_coefficients = _transport_ordinary_segment(
            analytic_system,
            vectors,
            start,
            target,
            index,
            order=order,
            radius_fraction=radius_fraction,
            sample_count=None,
            method_label="ordinary_taylor_batch",
            endpoint_only=patches is None,
            extra_report={
                "column_count": column_count,
                "letter_fast_path": fast_system is not None,
            },
        )
        snapshots.append(acb_mat(vectors))
        reports.append(segment_report)
        if patches is not None:
            patches.append(
                {
                    "segment_index": index,
                    "method": segment_report["method"],
                    "center": start,
                    "delta": target - start,
                    "order": order,
                    "solution_coefficients": solution_coefficients,
                }
            )
    return (
        snapshots,
        reports,
        boundary_reports,
        time.perf_counter() - total_clock,
        patches,
    )


def _embedded_prefix_snapshots(
    snapshots: list[acb_mat],
    patches: list[dict[str, Any]],
    primary_order: int,
) -> tuple[list[acb_mat], list[arb]]:
    """从单链高阶运行的解系数补丁提取主阶前缀 snapshot 与逐段截断差。

    递推的前缀性质保证前 ``primary_order+1`` 个解系数与独立低阶运行逐位相同，
    所以主链结果只需对前缀多项式重新 Horner 求值；奇点 bridge 段没有 Taylor
    补丁，其主链値直接复用参考链値。
    """

    primary_snapshots = [acb_mat(snapshots[0])]
    truncations: list[arb] = []
    for node_index in range(1, len(snapshots)):
        patch = patches[node_index - 1]
        if patch.get("method") == "singular_bridge":
            raise ValueError(
                "embedded prefix extraction cannot certify a singular bridge"
            )
        coefficients = patch["solution_coefficients"][: primary_order + 1]
        prefix_value = acb_midpoint_matrix(
            evaluate_vector_series(coefficients, patch["delta"])
        )
        primary_snapshots.append(acb_mat(prefix_value))
        truncations.append(
            relative_difference_inf(prefix_value, snapshots[node_index])
        )
    return primary_snapshots, truncations


def _embedded_prefix_sample_results(
    reference_results: list[dict[str, Any]],
    patches: list[dict[str, Any]],
    primary_order: int,
    local_points: list[acb],
) -> list[dict[str, Any]]:
    """从单段参考链系数前缀重算用户可见的主阶 dense 值。"""

    if len(reference_results) != len(local_points):
        raise ValueError("embedded dense result count does not match sample points")
    if not reference_results:
        return []
    if len(patches) != 1 or patches[0].get("method") == "singular_bridge":
        raise ValueError("embedded dense extraction requires one ordinary Taylor patch")
    coefficients = patches[0]["solution_coefficients"][: primary_order + 1]
    values, algorithm = evaluate_vector_series_many(coefficients, local_points)
    return [
        {
            **record,
            "evaluation_algorithm": algorithm,
            "value": acb_midpoint_matrix(value),
        }
        for record, value in zip(reference_results, values)
    ]


def transport_frobenius_boundaries_refined(
    system: RationalMatrixSystem,
    boundaries: list[FrobeniusBoundary],
    path: list[acb],
    *,
    primary_order: int,
    reference_order: int,
    radius_fraction: float = 0.60,
    target_relative_error: Any | None = None,
    certification_mode: str = "certified",
    known_roots: Sequence[Any] | None = None,
    fast_system: PartialFractionSystem | None = None,
    numerical_roots: Sequence[Any] | None = None,
    numerical_precision_digits: int | None = None,
    column_weights: Sequence[Any] | None = None,
) -> dict[str, Any]:
    """对同一系统的多个 Frobenius 初值共享构造，并逐列报告 refinement。

    ``certification_mode="embedded"`` 只跑 reference_order 一条链，主链
    结果取解系数前缀；``"certified"``（缺省）保留独立双链完整重算用于论文级认证。
    ``known_roots`` 提供正则奇点起点的已知 indicial roots（含重复）时，
    局部基 manifest 走验证式构造，不解特征多项式。``fast_system`` 是调用方
    已在探针点对表通过的 letter 部分分式系统，用于普通段极点递推。
    ``numerical_roots`` 提供小数化证书谱（含重复）且 ``numerical_precision_digits``
    给出其可靠十进制位数时，起点局部基改走数值 Frobenius 路线；谱门禁仍先由
    exact 路线抛错后由调用方显式选择。``column_weights`` 提供与
    ``boundaries`` 等长的物理权重时，两条链都在匹配点先合成单个加权向量，
    refinement 差值也只按该加权向量报告（舍入次序改变，不逐位等同全列合成）。
    certified 双链共享奇点清单、解析系统与 exact 局部基系数前缀（前缀性质与
    embedded 认证所依据的逐阶局部递推相同，低阶前缀与独立低阶构造逐位一致）；
    两条链的普通段输运与阶数截断仍独立运行，refinement 差值继续度量阶数差。
    """

    if not boundaries:
        raise ValueError("Frobenius boundary batch must not be empty")
    if reference_order <= primary_order:
        raise ValueError("reference_order must exceed primary_order")
    if certification_mode not in ("embedded", "certified"):
        raise ValueError('certification_mode must be "embedded" or "certified"')
    if (numerical_roots is None) != (numerical_precision_digits is None):
        raise ValueError(
            "numerical_roots and numerical_precision_digits must be supplied together"
        )
    if column_weights is not None and len(column_weights) != len(boundaries):
        raise ValueError(
            "column_weights length must equal the Frobenius boundary count"
        )
    requested_certification_mode = certification_mode
    singular_boundary_forced_certified = certification_mode == "embedded"
    if singular_boundary_forced_certified:
        warnings.warn(
            "embedded certification cannot reuse a Frobenius boundary initialization; "
            "running independent primary/reference chains instead",
            UserWarning,
            stacklevel=2,
        )
        certification_mode = "certified"
    accuracy_target = _accuracy_target(target_relative_error)
    difference_columns = 1 if column_weights is not None else len(boundaries)
    if certification_mode == "embedded":
        chain = _transport_frobenius_boundary_batch(
            system,
            boundaries,
            path,
            order=reference_order,
            radius_fraction=radius_fraction,
            target_relative_error=accuracy_target,
            collect_patches=True,
            known_roots=known_roots,
            fast_system=fast_system,
            numerical_roots=numerical_roots,
            numerical_precision_digits=numerical_precision_digits,
            column_weights=column_weights,
        )
        primary_snapshots, truncations = _embedded_prefix_snapshots(
            chain[0], chain[4], primary_order
        )
        primary_segments = [
            {**report, "method": f"{report['method']}_embedded_prefix"}
            if "method" in report
            else report
            for report in chain[1]
        ]
        differences = [
            relative_difference_inf(
                _matrix_column(primary_snapshots[-1], column),
                _matrix_column(chain[0][-1], column),
            )
            for column in range(difference_columns)
        ]
        result = {
            "certification_mode": "embedded",
            "primary_snapshots": primary_snapshots,
            "reference_snapshots": chain[0],
            "primary_segments": primary_segments,
            "reference_segments": chain[1],
            "primary_boundary_reports": chain[2],
            "reference_boundary_reports": chain[2],
            "primary_seconds": chain[3],
            "reference_seconds": chain[3],
            "segment_truncation_differences_inf": truncations,
            "segment_truncation_differences_midpoint": [
                float(value.mid()) for value in truncations
            ],
        }
    else:
        # 高阶链先行填充准备缓存，主链复用 exact 局部基前缀（与独立低阶构造
        # 逐位一致）与同一奇点清单/解析系统；两条链的输运与阶数截断保持独立。
        preparation: dict[str, Any] = {}
        reference = _transport_frobenius_boundary_batch(
            system,
            boundaries,
            path,
            order=reference_order,
            radius_fraction=radius_fraction,
            target_relative_error=accuracy_target,
            known_roots=known_roots,
            fast_system=fast_system,
            numerical_roots=numerical_roots,
            numerical_precision_digits=numerical_precision_digits,
            column_weights=column_weights,
            preparation=preparation,
        )
        primary = _transport_frobenius_boundary_batch(
            system,
            boundaries,
            path,
            order=primary_order,
            radius_fraction=radius_fraction,
            target_relative_error=accuracy_target,
            known_roots=known_roots,
            fast_system=fast_system,
            numerical_roots=numerical_roots,
            numerical_precision_digits=numerical_precision_digits,
            column_weights=column_weights,
            preparation=preparation,
        )
        differences = [
            relative_difference_inf(
                _matrix_column(primary[0][-1], column),
                _matrix_column(reference[0][-1], column),
            )
            for column in range(difference_columns)
        ]
        result = {
            "certification_mode": "certified",
            "primary_snapshots": primary[0],
            "reference_snapshots": reference[0],
            "primary_segments": primary[1],
            "reference_segments": reference[1],
            "primary_boundary_reports": primary[2],
            "reference_boundary_reports": reference[2],
            "primary_seconds": primary[3],
            "reference_seconds": reference[3],
        }
    meets_target = [
        None if accuracy_target is None else bool(difference < accuracy_target)
        for difference in differences
    ]
    if any(value is False for value in meets_target):
        warnings.warn(
            "NDE batch refinement accuracy warning; results retained",
            UserWarning,
            stacklevel=2,
        )
    result.update(
        {
            "relative_differences_inf": differences,
            "certification_mode_requested": requested_certification_mode,
            "singular_boundary_forced_certified": singular_boundary_forced_certified,
            "relative_differences_midpoint": [float(value.mid()) for value in differences],
            "target_relative_error": (
                None if accuracy_target is None
                else accuracy_target.str(retained_serialization_digits())
            ),
            "target_relative_error_met": meets_target,
        }
    )
    return result


def transport_path_refined(
    system: AnalyticMatrixSystem | PartialFractionSystem | RationalMatrixSystem,
    initial_vector: Any,
    path: list[acb],
    *,
    primary_order: int,
    reference_order: int,
    primary_sample_count: int | None = None,
    reference_sample_count: int | None = None,
    radius_fraction: float = 0.60,
    target_relative_error: Any | None = None,
    save_output_directory: str | Path | None = None,
    save_summary_filename: str = "flintnde_save_points.json",
    save_digits: int | None = None,
    certification_mode: str = "certified",
    sample_points: list[Any] | None = None,
) -> dict[str, Any]:
    """输运并认证末点精度。

    ``certification_mode="certified"``（缺省）运行独立双链。用户结果、dense sample
    和保存点均来自 ``primary_order`` 主链；``reference_order`` 链只用于精度核验。
    ``"embedded"`` 仅对单段普通 Taylor 路径复用 reference_order 解系数前缀；
    多段路径无法据此传播低阶初值误差，含奇点局部段也不能复用，因此两者均升级为
    独立 ``"certified"`` 双链。含保存点的请求也升级为双链，使保存文件严格来自主链。
    ``sample_points`` 为段内 dense output 求值点，不改变路径。
    """

    if reference_order <= primary_order:
        raise ValueError("reference_order must exceed primary_order")
    if certification_mode not in ("embedded", "certified"):
        raise ValueError('certification_mode must be "embedded" or "certified"')
    requested_certification_mode = certification_mode
    if save_digits is None:
        save_digits = retained_serialization_digits()
    transport_nodes, save_requests = _transport_points_and_save_requests(path)
    transitions = getattr(path, "_transitions", ())
    start_classification = getattr(path, "start_classification", None)
    target_classification = getattr(path, "target_classification", None)
    has_singular_local_step = (
        any(item.get("method") == "regular_singular_bridge" for item in transitions)
        or (
            start_classification is not None
            and start_classification.kind != "ordinary"
        )
        or (
            target_classification is not None
            and target_classification.kind != "ordinary"
        )
    )
    singular_local_forced_certified = (
        certification_mode == "embedded" and has_singular_local_step
    )
    multi_segment_forced_certified = (
        certification_mode == "embedded" and len(transport_nodes) > 2
    )
    save_points_forced_certified = (
        certification_mode == "embedded" and bool(save_requests)
    )
    if (
        singular_local_forced_certified
        or multi_segment_forced_certified
        or save_points_forced_certified
    ):
        reasons = []
        if singular_local_forced_certified:
            reasons.append("singular local data cannot be reused")
        if multi_segment_forced_certified:
            reasons.append("low-order state errors cannot be propagated by segment prefixes")
        if save_points_forced_certified:
            reasons.append("saved values must be produced by the primary chain")
        warnings.warn(
            "embedded certification upgraded to independent primary/reference chains: "
            + "; ".join(reasons),
            UserWarning,
            stacklevel=2,
        )
        certification_mode = "certified"
    accuracy_target = _accuracy_target(target_relative_error)
    if certification_mode == "embedded":
        snapshots, reports, elapsed, extra = transport_path(
            system,
            initial_vector,
            path,
            order=reference_order,
            sample_count=reference_sample_count,
            radius_fraction=radius_fraction,
            target_relative_error=accuracy_target,
            save_output_directory=save_output_directory,
            save_summary_filename=save_summary_filename,
            save_digits=save_digits,
            sample_points=sample_points,
            collect_patches=True,
        )
        primary_snapshots, truncations = _embedded_prefix_snapshots(
            snapshots, extra["patches"], primary_order
        )
        primary_segments = [
            {**report, "method": f"{report['method']}_embedded_prefix"}
            if "method" in report
            else report
            for report in reports
        ]
        difference = relative_difference_inf(primary_snapshots[-1], snapshots[-1])
        result = {
            "certification_mode": "embedded",
            "certification_mode_requested": requested_certification_mode,
            "singular_local_forced_certified": singular_local_forced_certified,
            "multi_segment_forced_certified": multi_segment_forced_certified,
            "save_points_forced_certified": save_points_forced_certified,
            "primary_snapshots": primary_snapshots,
            "reference_snapshots": snapshots,
            "primary_segments": primary_segments,
            "reference_segments": reports,
            "primary_seconds": elapsed,
            "reference_seconds": elapsed,
            "segment_truncation_differences_inf": truncations,
            "segment_truncation_differences_midpoint": [
                float(value.mid()) for value in truncations
            ],
        }
        if sample_points is not None:
            result["sample_results"] = _embedded_prefix_sample_results(
                extra["sample_results"],
                extra["patches"],
                primary_order,
                [acb(point) - transport_nodes[0] for point in sample_points],
            )
        meets_target = None if accuracy_target is None else bool(difference < accuracy_target)
        if meets_target is False:
            warnings.warn(
                "NDE embedded truncation accuracy warning; result retained: "
                f"truncation difference {difference.str(20)} does not meet "
                f"{accuracy_target.str(20)}",
                UserWarning,
                stacklevel=2,
            )
        result.update(
            {
                "relative_difference_inf": difference,
                "relative_difference_midpoint": float(difference.mid()),
                "target_relative_error": (
                    None if accuracy_target is None else accuracy_target.str(retained_serialization_digits())
                ),
                "target_relative_error_met": meets_target,
            }
        )
        return result

    primary = transport_path(
        system,
        initial_vector,
        path,
        order=primary_order,
        sample_count=primary_sample_count,
        radius_fraction=radius_fraction,
        target_relative_error=accuracy_target,
        save_output_directory=save_output_directory,
        save_summary_filename=save_summary_filename,
        save_digits=save_digits,
        sample_points=sample_points,
    )
    reference = transport_path(
        system,
        initial_vector,
        path,
        order=reference_order,
        sample_count=reference_sample_count,
        radius_fraction=radius_fraction,
        target_relative_error=accuracy_target,
        write_save_points=False,
    )
    difference = relative_difference_inf(primary[0][-1], reference[0][-1])
    meets_target = None if accuracy_target is None else bool(difference < accuracy_target)
    if meets_target is False:
        warnings.warn(
            "NDE refinement accuracy warning; result retained: relative difference "
            f"{difference.str(20)} does not meet {accuracy_target.str(20)}",
            UserWarning,
            stacklevel=2,
        )
    result = {
        "certification_mode": "certified",
        "certification_mode_requested": requested_certification_mode,
        "singular_local_forced_certified": singular_local_forced_certified,
        "multi_segment_forced_certified": multi_segment_forced_certified,
        "save_points_forced_certified": save_points_forced_certified,
        "primary_snapshots": primary[0],
        "reference_snapshots": reference[0],
        "primary_segments": primary[1],
        "reference_segments": reference[1],
        "primary_seconds": primary[2],
        "reference_seconds": reference[2],
        "relative_difference_inf": difference,
        "relative_difference_midpoint": float(difference.mid()),
        "target_relative_error": (
            None if accuracy_target is None else accuracy_target.str(retained_serialization_digits())
        ),
        "target_relative_error_met": meets_target,
    }
    if sample_points is not None:
        result["sample_results"] = primary[3]["sample_results"]
    return result
