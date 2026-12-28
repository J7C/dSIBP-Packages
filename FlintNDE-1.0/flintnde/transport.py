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

import time
import warnings
from pathlib import Path
from typing import Any
from collections.abc import Sequence

from flint import acb, acb_mat, acb_poly, arb

from .boundary import ExponentialBoundary, FrobeniusBoundary
from .core import (
    acb_midpoint_matrix,
    matrix_norm_inf,
    relative_difference_inf,
    retained_serialization_digits,
)
from .letters import letter_partial_fraction_system, polynomial_letter_system
from .pole_history import PoleHistorySystem
from .polynomial_letters import PolynomialLetterSystem
from .local_solutions import (
    build_letter_local_solution_basis,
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


def evaluate_vector_series_many(coefficients: list[acb_mat], deltas: list[acb], *,
                                fast_threshold: int = 8) -> tuple[list[acb_mat], str]:
    """Evaluate a batch and return midpoints for the public dense-output API."""
    values, algorithm = _evaluate_series_balls(coefficients, deltas, fast_threshold=fast_threshold)
    return [acb_midpoint_matrix(value) for value in values], algorithm


def _evaluate_series_balls(
    coefficients: list[acb_mat],
    deltas: list[acb],
    *,
    fast_threshold: int = 8,
) -> tuple[list[acb_mat], str]:
    """批量计算同一 Taylor 向量多项式。

    多分量大桶分批共享幂矩阵；其余按分量使用 FLINT 多点求值或 Horner。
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
    # 多分量共享局部幂；按块限制临时幂表，避免大网格占满内存。
    if (len(deltas) >= fast_threshold and dimension * column_count >= 8
            and len(coefficients) * dimension * column_count <= 262144):
        stacked = acb_mat([matrix.entries() for matrix in coefficients])
        values = []
        batch = max(1, 65536 // (len(coefficients) + dimension * column_count))
        for offset in range(0, len(deltas), batch):
            powers = []
            for delta in deltas[offset:offset + batch]:
                row = [acb(1)]
                for _ in range(1, len(coefficients)):
                    row.append(row[-1] * delta)
                powers.append(row)
            for row in (acb_mat(powers) * stacked).tolist():
                values.append(acb_mat(dimension, column_count, row))
        return values, "vandermonde"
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
    return values, algorithm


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
        step = remaining if remaining.mid() <= proposed.mid() else proposed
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


def _local_radius(value: acb_mat) -> arb:
    """Maximum row sum of radii, relative to the column/matrix norm."""
    if value.ncols() > 1:
        return _diagnostic_maximum((_local_radius(_matrix_column(value, j)), j)
                                   for j in range(value.ncols()))[0]
    radius = arb(0)
    for i in range(value.nrows()):
        radius = radius.max(sum((value[i, j].rad() for j in range(value.ncols())), arb(0)))
    norm = matrix_norm_inf(value)
    if not radius.is_finite() or not norm.is_finite():
        return arb.pos_inf()
    if norm.contains(0):
        return arb(0) if radius.is_zero() else arb.pos_inf()
    return (radius / norm).upper()


def _point_difference(low, high):
    if high.ncols() > 1:
        return _diagnostic_maximum(
            (_point_difference(_matrix_column(low, j), _matrix_column(high, j)), j)
            for j in range(high.ncols()))[0]
    if matrix_norm_inf(high).contains(0):
        return matrix_norm_inf(low - high)
    return relative_difference_inf(low, high)


def _formal_passed(reports):
    for segment in reports:
        evaluation = segment.get("local_evaluation") or {}
        for record in (evaluation, evaluation.get("incoming"), evaluation.get("outgoing")):
            if record and record.get("formal_accuracy_checks_passed") is False:
                return False
    return True


def _sample_value(value):
    """Record the uncertainty before returning the usual midpoint."""
    return {"value": acb_midpoint_matrix(value),
            "local_relative_radius": _local_radius(value).str(retained_serialization_digits())}


def _diagnostic_maximum(entries):
    maximum, where = arb(0), None
    for value, point in entries:
        value = arb(value)
        if not value.is_finite():
            return arb.pos_inf(), point
        if value.upper() > maximum.upper():
            where = point
        maximum = maximum.max(value)
    return maximum, where


def _probe_order(system, coefficients):
    """Look beyond gaps in the series, including a delayed first contribution."""
    order = len(coefficients) - 1
    if isinstance(system, PartialFractionSystem):
        degree = system.polynomial_degree
    elif isinstance(system, PoleHistorySystem):
        degree = system.max_numerator_degree
    elif isinstance(system, PolynomialLetterSystem):
        degree = max((len(p) - 2 for p, _ in system.terms), default=0)
    else:
        return None
    last = coefficients[-1]
    zero_tail = any(all(last[i, j].is_zero() for i in range(last.nrows()))
                    for j in range(last.ncols()))
    if degree < order and not zero_tail:
        return None
    # For polynomial A of degree d, d+1 consecutive zero vectors end the recurrence.
    if (isinstance(system, PartialFractionSystem) and not system.poles and degree < order
            and all(x.is_zero() for c in coefficients[-degree-1:] for x in c.entries())):
        return None
    return max(order + min(512, max(order, 2)), degree + 1)


def _probe_patch(system, initial, start, delta, index, coefficients, endpoint,
                 locals_, samples, projected):
    order = _probe_order(system, coefficients)
    if order is None:
        return {}
    node = {"node": index}
    if order - (len(coefficients) - 1) > 512:
        return {"extra_order_difference": "+inf", "worst_extra_order_output": node,
                "extra_order_skipped": "required extension exceeds 512 coefficients"}
    options = {"use_projection": projected} if isinstance(system, PoleHistorySystem) else {}
    extended = system.solution_taylor_coefficients(start, order, initial, **options)
    differences = [(_point_difference(endpoint, evaluate_vector_series(extended, delta)), node)]
    for point, low in zip(locals_, samples, strict=True):
        high = evaluate_vector_series(extended, point)
        differences.append((_point_difference(low, high),
                            {"sample": (start + point).str(retained_serialization_digits())}))
    worst, where = _diagnostic_maximum(differences)
    return {"extra_order": order, "extra_order_difference": worst.str(retained_serialization_digits()),
            "worst_extra_order_output": where}


def _check_outputs(result, reference_samples, target):
    """Combine the order comparison at all nodes and samples with local diagnostics."""
    nodes = zip(result["primary_snapshots"][1:], result["reference_snapshots"][1:], strict=True)
    worst = arb(0)
    location = None

    def include(delta, point):
        nonlocal worst, location
        if location is None or delta.upper() > worst.upper():
            location = point
        worst = worst.max(delta)

    for index, (low, high) in enumerate(nodes, 1):
        include(_point_difference(low, high), {"node": index})
    samples = result.get("sample_results", [])
    for low, high in zip(samples, reference_samples, strict=True):
        if low["coordinate"] != high["coordinate"]:
            raise ValueError("primary and reference sample coordinates differ")
        delta = _point_difference(low["value"], high["value"])
        low["order_difference"] = delta.str(retained_serialization_digits())
        include(delta, {"sample": low["coordinate"]})
    reports = result["primary_segments"] + result["reference_segments"]
    radii = []
    for chain, values in (("primary", samples), ("reference", reference_samples)):
        for index, segment in enumerate(result[chain + "_segments"], 1):
            radii.append((segment.get("local_relative_radius", "0"), {"chain": chain, "node": index}))
        for value in values:
            radii.append((value["local_relative_radius"], {"chain": chain, "sample": value["coordinate"]}))
    radius, radius_location = _diagnostic_maximum(radii)
    formal_ok = _formal_passed(reports)
    guard, guard_location = _diagnostic_maximum(
        (segment["extra_order_difference"], segment["worst_extra_order_output"])
        for segment in result["reference_segments"] if "extra_order_difference" in segment
    )
    endpoint = result["relative_difference_inf"]
    if endpoint is not None:
        worst = worst.max(endpoint)
    result.update(
        comparison_scope="path nodes and requested samples",
        checked_output_count=len(result["primary_snapshots"]) - 1 + len(samples),
        max_output_difference=worst.str(retained_serialization_digits()),
        worst_output=location,
        max_local_relative_radius=radius.str(retained_serialization_digits()),
        worst_radius_output=radius_location,
        worst_extra_order_output=guard_location,
        extra_order_difference=guard.str(retained_serialization_digits()),
        formal_accuracy_checks_passed=formal_ok,
        working_precision_adequate=None if target is None else bool(radius < target),
        target_relative_error_met=None if target is None else bool(
            endpoint is not None and formal_ok and worst < target and radius < target and guard < target
        ),
    )
    if result["target_relative_error_met"] is False and "certification_mode" in result:
        label = "embedded truncation" if result["certification_mode"] == "embedded" else "refinement"
        warnings.warn(
            f"NDE {label} accuracy warning; result retained: target {target.str(10)}, "
            f"order difference {worst.str(10)}, local radius {radius.str(10)}, "
            f"extra order difference {guard.str(10)}, formal checks {formal_ok}",
            UserWarning, stacklevel=3,
        )
    return result


def _transport_ordinary_segment(
    analytic_system: AnalyticMatrixSystem | PartialFractionSystem | PolynomialLetterSystem,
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
    accuracy_target: arb | None = None,
    sample_locals: Sequence[acb] = (),
    dense_output: list[acb_mat] | None = None,
    extra_report: dict[str, Any] | None = None,
    use_projection: bool = True,
) -> tuple[acb_mat, dict[str, Any], list[acb_mat]]:
    """执行一个普通点 Taylor 段并返回推进后的矢量、段报告与解系数。

    ``use_projection`` 控制有理系统是否走低秩投影；关闭时直接用原分母递推。
    同一初值的首段系数按该开关缓存，投影失精回退后的系数对另一条链同样有效。

    单列 ``transport_path`` 与多列 ``_transport_frobenius_boundary_batch`` 共用；
    保存点写入、snapshot 收集和逐列报告由调用方负责。返回的解系数供段内 dense
    output 求值与嵌入式截断认证的前缀求值复用；``PartialFractionSystem`` 走极点
    状态递推直接得到解系数，不做 Cauchy 采样。
    """

    if not isinstance(use_projection, bool):
        raise TypeError("use_projection must be a bool")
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
    if radius is not None and not abs(delta) < abs(radius):
        raise ValueError(
            f"{analytic_system.name}: segment {index} leaves its Cauchy disk; refine the path"
        )
    segment_clock = time.perf_counter()
    recurrence = isinstance(analytic_system, (PartialFractionSystem, PoleHistorySystem, PolynomialLetterSystem))
    diagnostics = {} if first_step is None else first_step.setdefault("diagnostics", {})
    if recurrence:
        suffix = "pole_recurrence"
        if isinstance(analytic_system, PoleHistorySystem):
            suffix = "factor_history_recurrence"
        elif isinstance(analytic_system, PolynomialLetterSystem):
            suffix = analytic_system.recurrence_method
        method = f"{method_label}_{suffix}"
        reported_sample_count = None
        # Only the first segment with identical initial data may reuse coefficients.
        cache = first_step if first_step is not None else {"order": order}
        reusable = "coefficients" in cache and (
            cache.get("use_projection") == use_projection or cache.get("projection_fallback")
        )
        if not reusable:
            options = {}
            if isinstance(analytic_system, PoleHistorySystem):
                options = {"diagnostics": diagnostics, "use_projection": use_projection}
            cache.pop("projection_fallback", None)
            cache["coefficients"] = analytic_system.solution_taylor_coefficients(
                start, cache["order"], vector_or_vectors, **options
            )
            cache["use_projection"] = use_projection
        solution_coefficients = cache["coefficients"][:order + 1]
    else:
        matrix_coefficients = analytic_system.taylor_matrix_coefficients(
            start, order, radius=radius, sample_count=sample_count,
        )
        solution_coefficients = vector_taylor_coefficients(matrix_coefficients, vector_or_vectors)
        method = method_label
        reported_sample_count = sample_count or max(32, 2 * order)

    while True:
        evaluated = evaluate_vector_series(solution_coefficients, delta)
        radius_before_restart = _local_radius(evaluated)
        samples, algorithm = _evaluate_series_balls(solution_coefficients, sample_locals)
        projected = diagnostics.get("recurrence") == "projected"
        reason = None
        if projected:
            limit = accuracy_target if accuracy_target is not None else arb("1e-12")
            if not radius_before_restart < limit:
                reason = "endpoint radius"
            elif any(not _local_radius(value) < limit for value in samples):
                reason = "sample radius"
        probe = {}
        if reason is None and recurrence and accuracy_target is not None:
            probe = _probe_patch(analytic_system, vector_or_vectors, start, delta, index,
                                 solution_coefficients, evaluated, sample_locals, samples, projected)
            if projected and not arb(probe.get("extra_order_difference", 0)) < accuracy_target:
                reason = "extra order comparison"
        if reason is None:
            break
        # Retry once from the original initial data. Never reuse the rejected prefix.
        diagnostics["projection_fallback"] = reason
        cache["coefficients"] = analytic_system.solution_taylor_coefficients(
            start, cache["order"], vector_or_vectors, use_projection=False, diagnostics=diagnostics
        )
        cache["use_projection"] = False
        cache["projection_fallback"] = True
        solution_coefficients = cache["coefficients"][:order + 1]

    if dense_output is not None:
        dense_output.extend(samples)
    result = acb_midpoint_matrix(evaluated)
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
        "midpoint_restart": True,
        "local_relative_radius": radius_before_restart.str(retained_serialization_digits()),
        "elapsed_seconds": elapsed,
    }
    report.update(diagnostics)
    report.update(probe)
    if dense_output is not None:
        report["dense_evaluation"] = {"algorithm": algorithm, "point_count": len(samples)}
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
    use_projection: bool = True,
) -> tuple[list[acb_mat], list[dict[str, Any]], float, list[dict[str, Any]] | None]:
    """沿普通路径或含统一奇点 bridge 的 adaptive path 输运列向量。

    ``use_projection``（缺省 ``True``）让有理系统的普通段走低秩投影；显式传
    ``False`` 时跳过投影，直接用原分母递推。分解不可用或局部半径失精时仍按原规则回退。

    普通 ``list[acb]`` 保持原接口。由 ``build_adaptive_path`` 返回的列表子类可和
    ``RationalMatrixSystem`` 直接配合；主函数在开始计算前读取全部 transition，确认
    哪些线段需要从奇点局部基反向求常数。

    ``sample_points`` 是段内 dense output 求值点：不改变路径，逐段复用局部解
    Taylor 系数 Horner 求值；启用保存时其结果以 ``role="sample"`` 记录写入。
    ``collect_patches=True`` 时额外返回逐段解系数补丁，供嵌入式截断认证复用。
    启用 ``sample_points`` 或 ``collect_patches`` 时返回四元组，第四个元素为
    ``{"sample_results": [...], "patches": [...] | None}``；否则保持既有三返回値。
    """

    if hasattr(path, "_working_system"):
        path.validate_system(system)
    path, save_requests = _transport_points_and_save_requests(path)
    if len(path) < 2:
        raise ValueError("transport path needs at least two points")
    if not 0 < radius_fraction < 1:
        raise ValueError("radius_fraction must lie between zero and one")
    if not isinstance(use_projection, bool):
        raise TypeError("use_projection must be a bool")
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
    dense_assignments: list[tuple[int | None, acb | None]] = []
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
        dense_assignments = _assign_dense_sample_points(
            dense_points, path, segment_radii
        )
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

        segment_dense = [
            (dense_index, local)
            for dense_index, (segment_index, local) in enumerate(dense_assignments)
            if segment_index == index - 1 and local is not None
        ]
        dense_values = []
        vector, segment_report, solution_coefficients = _transport_ordinary_segment(
            analytic_system,
            vector,
            start,
            target,
            index,
            order=order,
            radius_fraction=radius_fraction,
            sample_count=sample_count,
            method_label="ordinary_taylor",
            accuracy_target=accuracy_target,
            use_projection=use_projection,
            sample_locals=[local for _, local in segment_dense],
            dense_output=dense_values,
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
        dense_algorithm = segment_report["dense_evaluation"]["algorithm"]
        for (dense_index, _local), dense_value in zip(segment_dense, dense_values):
            if writer is not None:
                writer.write(
                    _sample_request(dense_points[dense_index]),
                    {
                        "resultType": "ordinary_vector",
                        "result": vector_record(acb_midpoint_matrix(dense_value), writer.digits),
                    },
                )
            sample_results.append(
                {
                    "coordinate": dense_points[dense_index].str(retained_serialization_digits()),
                    "segment_index": index,
                    "evaluation_algorithm": dense_algorithm,
                    **_sample_value(dense_value),
                }
            )
    _write_singular_target_request(writer, save_requests, path, vector, order)
    if writer is not None:
        writer.finalize()
    if dense_points is not None or patches is not None:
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
    numerical_roots: Sequence[Any] | None = None,
    numerical_precision_digits: int | None = None,
    fast_letters: Sequence[dict[str, Any]] | None = None,
) -> tuple[acb_mat, list[dict[str, Any]]]:
    """一次构造局部基，并把多个 Frobenius 边界变成同一匹配点的解列。

    ``numerical_roots`` 提供小数化证书谱时改走数值 Frobenius 路线：局部矩阵
    仍从精确有理系统提取，谱判定与 ``{a,b,C}`` 匹配按斩杀线执行。
    ``fast_letters`` 提供与 ``system`` 同系统的 letter 清单时，起点局部基在
    letter 层装配（标量 dLog 展开后乘留数矩阵）。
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
    elif fast_letters is not None:
        basis = build_letter_local_solution_basis(
            fast_letters,
            system.dimension,
            record.location_exact,
            order,
        )
    else:
        basis = build_local_solution_basis(working_system, record.location_exact, order)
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
    numerical_roots: Sequence[Any] | None = None,
    numerical_precision_digits: int | None = None,
    fast_system: PartialFractionSystem | PolynomialLetterSystem | None = None,
    fast_letters: Sequence[dict[str, Any]] | None = None,
    use_projection: bool = True,
) -> tuple[
    list[acb_mat], list[dict[str, Any]], list[dict[str, Any]], float,
    list[dict[str, Any]] | None,
]:
    """共享局部基和普通段矩阵系数，批量输运多个 Frobenius 解列。

    ``collect_patches=True`` 时额外返回逐段解系数补丁，供嵌入式截断认证的
    前缀求值复用。``fast_system`` 提供已认证极点的 letter 部分分式系统时，
    普通段直接走极点递推；``fast_letters`` 提供同系统 letter 清单时，起点
    局部基在 letter 层装配。``numerical_roots`` 提供小数化证书谱时，起点
    局部基走数值 Frobenius 路线。
    """

    if hasattr(path, "_working_system"):
        path.validate_system(system)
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
    if fast_letters is not None and working_system is not system:
        # letter 清单定义在原变量上；无穷远路径的工作系统是反演后的
        # t=1/x 系统，直接代入会得到错误的矩阵，必须 fail closed。
        raise ValueError(
            "fast_letters supports the original variable only; the inverted "
            "working variable of an infinity path is not implemented"
        )
    inventory = working_system.singularity_inventory()
    analytic_system = (
        fast_system if fast_system is not None
        else working_system.to_analytic_system(inventory)
    )
    total_clock = time.perf_counter()
    vectors, boundary_reports = _resolve_frobenius_boundary_batch(
        system,
        boundaries,
        path,
        order,
        target_relative_error,
        numerical_roots,
        numerical_precision_digits,
        fast_letters,
    )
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
            accuracy_target=target_relative_error,
            use_projection=use_projection,
            extra_report={
                "column_count": len(boundaries),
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
        raw = evaluate_vector_series(coefficients, patch["delta"])
        patch["prefix_relative_radius"] = _local_radius(raw).str(retained_serialization_digits())
        prefix_value = acb_midpoint_matrix(raw)
        primary_snapshots.append(acb_mat(prefix_value))
        truncations.append(
            relative_difference_inf(prefix_value, snapshots[node_index])
        )
    return primary_snapshots, truncations


def _embedded_segments(reports, patches):
    return [
        {**report, "method": f"{report['method']}_embedded_prefix",
         "local_relative_radius": patch["prefix_relative_radius"]}
        for report, patch in zip(reports, patches, strict=True)
    ]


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
    values, algorithm = _evaluate_series_balls(coefficients, local_points)
    return [
        {
            **record,
            "evaluation_algorithm": algorithm,
            **_sample_value(value),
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
    numerical_roots: Sequence[Any] | None = None,
    numerical_precision_digits: int | None = None,
    fast_letters: Sequence[dict[str, Any]] | None = None,
    use_projection: bool = True,
) -> dict[str, Any]:
    """对同一系统的多个 Frobenius 初值共享构造，并逐列报告 refinement。

    ``certification_mode="embedded"`` 只跑 reference_order 一条链，主链
    结果取解系数前缀；``"certified"``（缺省）保留独立双链完整重算用于论文级认证。
    ``numerical_roots`` 提供小数化证书谱（含重复）且 ``numerical_precision_digits``
    给出其可靠十进制位数时，起点局部基改走数值 Frobenius 路线；谱门禁仍先由
    exact 路线抛错后由调用方显式选择。``fast_letters`` 提供探针认证过的同系统
    letter 清单时，起点局部基在 letter 层装配，且普通段在 letter 次数与根隔离
    都通过门禁时走极点递推快速路径；两者与 ``numerical_roots`` 互斥。``fast_letters``
    只支持原变量路径，无穷远反演（``sinv`` 工作变量）路径直接拒绝。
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
    fast_system = None
    if fast_letters is not None:
        if numerical_roots is not None:
            raise ValueError(
                "fast_letters supports the exact Frobenius route only; "
                "numerical_roots requires the dense rational system"
            )
        fast_system = letter_partial_fraction_system(
            fast_letters, system.dimension
        )
        if fast_system is None and getattr(path, "_working_system", None) is system:
            inventory = system.singularity_inventory()
            if all(record.location is not None for record in inventory.finite):
                fast_system = polynomial_letter_system(
                    fast_letters, system.dimension, [record.location for record in inventory.finite]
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
    if certification_mode == "embedded":
        chain = _transport_frobenius_boundary_batch(
            system,
            boundaries,
            path,
            order=reference_order,
            radius_fraction=radius_fraction,
            target_relative_error=accuracy_target,
            collect_patches=True,
            numerical_roots=numerical_roots,
            numerical_precision_digits=numerical_precision_digits,
            fast_system=fast_system,
            fast_letters=fast_letters,
            use_projection=use_projection,
        )
        primary_snapshots, truncations = _embedded_prefix_snapshots(
            chain[0], chain[4], primary_order
        )
        primary_segments = _embedded_segments(chain[1], chain[4])
        differences = [
            relative_difference_inf(
                _matrix_column(primary_snapshots[-1], column),
                _matrix_column(chain[0][-1], column),
            )
            for column in range(len(boundaries))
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
        primary = _transport_frobenius_boundary_batch(
            system,
            boundaries,
            path,
            order=primary_order,
            radius_fraction=radius_fraction,
            target_relative_error=accuracy_target,
            numerical_roots=numerical_roots,
            numerical_precision_digits=numerical_precision_digits,
            fast_system=fast_system,
            fast_letters=fast_letters,
            use_projection=use_projection,
        )
        reference = _transport_frobenius_boundary_batch(
            system,
            boundaries,
            path,
            order=reference_order,
            radius_fraction=radius_fraction,
            target_relative_error=accuracy_target,
            numerical_roots=numerical_roots,
            numerical_precision_digits=numerical_precision_digits,
            fast_system=fast_system,
            fast_letters=fast_letters,
            use_projection=use_projection,
        )
        differences = [
            relative_difference_inf(
                _matrix_column(primary[0][-1], column),
                _matrix_column(reference[0][-1], column),
            )
            for column in range(len(boundaries))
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
    column_checks = []
    for col, difference in enumerate(differences):
        check = {"relative_difference_inf": difference}
        for chain in ("primary", "reference"):
            check[chain + "_snapshots"] = [_matrix_column(x, col) for x in result[chain + "_snapshots"]]
            check[chain + "_segments"] = result[chain + "_segments"]
        column_checks.append(_check_outputs(check, [], accuracy_target))
    meets_target = [check["target_relative_error_met"] for check in column_checks]
    result["max_output_differences"] = [check["max_output_difference"] for check in column_checks]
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
    use_projection: bool = True,
) -> dict[str, Any]:
    """计算两阶结果，比较路径节点及全部段内采样点。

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
            use_projection=use_projection,
        )
        primary_snapshots, truncations = _embedded_prefix_snapshots(
            snapshots, extra["patches"], primary_order
        )
        primary_segments = _embedded_segments(reports, extra["patches"])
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
        return _check_outputs(result, extra["sample_results"], accuracy_target)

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
        use_projection=use_projection,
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
        sample_points=sample_points,
        use_projection=use_projection,
    )
    difference = relative_difference_inf(primary[0][-1], reference[0][-1])
    meets_target = None if accuracy_target is None else bool(difference < accuracy_target)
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
    return _check_outputs(result, reference[3]["sample_results"] if sample_points is not None else [],
                          accuracy_target)
