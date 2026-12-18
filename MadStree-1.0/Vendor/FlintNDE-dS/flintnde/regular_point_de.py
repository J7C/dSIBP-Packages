#!/usr/bin/env python3
"""用 python-flint/Acb 求解 pole/residue 形式的 Step3 NDEs。

输入系统必须已经写成
``Y'(k)=(C+Sum_p R_p/(k-p))Y(k)``，并完成物理参数与 convention 数值代入；
模块完成 Watson 边界、普通点 Taylor 输运、exact-manifest-gated 的 ``k=0``
generalized Frobenius 匹配和 finite part。数值矩阵只使用 FLINT AcbMat；SymPy
仅解析 exact InputForm 和控制严格根/共振标签，不参与数值矩阵运算。

公开接口：``FlintPoleResidueSystem.from_payload`` 读取系统，
``build_positive_real_fractional_path`` 生成固定 ``step/R`` 的正实轴路径，
``transport_path`` 完成指定阶数的逐段输运，``solve_k0_finite_part`` 读取 exact
log manifest 后提取 ``k=0`` finite part。
"""

from __future__ import annotations

import math
import re
import time
from dataclasses import dataclass
from typing import Any

import sympy as sp
from flint import acb, acb_mat, arb, fmpq

from .core import (
    acb_midpoint_matrix,
    column_vector,
    identity_matrix,
    relative_difference_inf,
    retained_serialization_digits,
    vector_norm_inf,
)


def _rational_to_fmpq(value: sp.Expr) -> fmpq:
    """把有理实数或 InputForm 十进制转换为 FLINT fmpq。"""

    rational = sp.cancel(value)
    if isinstance(rational, sp.Float):
        rational = sp.Rational(str(rational))
    if not isinstance(rational, sp.Rational):
        raise ValueError(f"expected exact rational scalar, got {rational}")
    return fmpq(int(rational.p), int(rational.q))


def _normalize_mathematica_numeric_inputform(value: Any) -> str:
    """删除 Mathematica 数值精度标记，并转换科学计数法供 SymPy 读取。"""

    text = str(value)
    text = re.sub(r"`(?:\d+(?:\.\d*)?|\.\d+)?", "", text)
    return text.replace("*^", "e")


def exact_inputform_to_acb(value: Any) -> acb:
    """把 exporter 的有理实数或复数 InputForm 记录精确转换为 Acb。"""

    expression = exact_inputform_expression(value)
    return acb(
        _rational_to_fmpq(sp.re(expression)),
        _rational_to_fmpq(sp.im(expression)),
    )


def exact_inputform_expression(value: Any) -> sp.Expr:
    """恢复 InputForm 数值表达式，只用于严格结构和标签控制。"""

    normalized = _normalize_mathematica_numeric_inputform(value)
    expression = sp.expand(sp.sympify(normalized, locals={"I": sp.I}))
    if not bool(expression.is_number):
        raise ValueError(f"non-numeric exact scalar: {value}")
    return expression


def arb_midpoint_float(value: arb) -> float:
    """仅为排序和 JSON 诊断读取 Arb 中点；正式计算保留完整 ball。"""

    return float(value.mid())


def acb_record(value: acb, digits: int | None = None) -> dict[str, str]:
    """把 Acb 数值保存为包含误差半径的可读记录。"""

    if digits is None:
        digits = retained_serialization_digits()
    return {
        "re_ball": str(value.real.str(digits)),
        "im_ball": str(value.imag.str(digits)),
        "abs_ball": str(abs(value).str(digits)),
    }


def acb_value_record(value: acb, digits: int | None = None) -> dict[str, str]:
    """保存 Acb 中点与 ball，供正式结果和精度审计同时使用。"""

    if digits is None:
        digits = retained_serialization_digits()
    return {
        "re": value.real.str(digits, radius=False),
        "im": value.imag.str(digits, radius=False),
        "abs": abs(value).str(digits, radius=False),
        "re_ball": value.real.str(digits),
        "im_ball": value.imag.str(digits),
    }


def arb_record(value: arb, digits: int | None = None) -> str:
    """把 Arb 数值保存为包含误差半径的字符串。"""

    if digits is None:
        digits = retained_serialization_digits()
    return str(value.str(digits))


def vector_value_records(vector: acb_mat, digits: int | None = None) -> list[dict[str, str]]:
    """序列化 Acb 列向量的全部分量。"""

    if digits is None:
        digits = retained_serialization_digits()
    if vector.ncols() != 1:
        raise ValueError("vector_value_records requires a column vector")
    return [acb_value_record(vector[row, 0], digits) for row in range(vector.nrows())]


def minimum_vector_accuracy_digits(vector: acb_mat) -> float:
    """返回非零分量中最小 Acb 相对准确位数。"""

    bits = [
        vector[row, 0].rel_accuracy_bits()
        for row in range(vector.nrows())
        if not abs(vector[row, 0]).contains(0)
    ]
    return math.inf if not bits else min(bits) / math.log2(10)


@dataclass(frozen=True)
class FractionalPathSegment:
    """记录一段按当前最近 pole 半径取步长的正实轴路径。"""

    index: int
    start: acb
    target: acb
    nearest_pole: acb
    radius: arb
    step: arb
    step_over_radius: arb


@dataclass(frozen=True)
class K0LeadingLogCoefficient:
    """保存会影响 ``k -> 0`` 极限的实际 ``k^0 log(k)^q`` 系数向量。"""

    absolute_power_exact: str
    log_degree: int
    coefficient_vector: acb_mat


class FlintPoleResidueSystem:
    """数值矩阵 ``Omega(k)=C+Sum_p R_p/(k-p)`` 的 Acb 表示。"""

    def __init__(
        self,
        *,
        request_id: str,
        dimension: int,
        poles: list[acb],
        constant: acb_mat,
        residues: list[acb_mat],
        zero_pole_position: int,
    ) -> None:
        if constant.nrows() != dimension or constant.ncols() != dimension:
            raise ValueError(f"{request_id}: constant matrix dimension mismatch")
        if len(poles) != len(residues):
            raise ValueError(f"{request_id}: pole/residue count mismatch")
        if any(matrix.nrows() != dimension or matrix.ncols() != dimension for matrix in residues):
            raise ValueError(f"{request_id}: residue matrix dimension mismatch")
        self.request_id = request_id
        self.dimension = dimension
        self.poles = poles
        self.constant = constant
        self.residues = residues
        self.zero_pole_position = zero_pole_position

    @classmethod
    def from_payload(cls, payload: dict[str, Any]) -> "FlintPoleResidueSystem":
        """读取含精确 pole、常数矩阵和 residue 矩阵的系统记录。"""

        required = {"request_id", "dimension", "poles_exact", "constant_matrix_exact", "residue_matrices_exact"}
        missing = sorted(required.difference(payload))
        if missing:
            raise ValueError(f"pole/residue payload is missing fields: {missing}")
        cache: dict[str, acb] = {}

        def convert(value: Any) -> acb:
            """缓存重复 exact 标量，减少大矩阵解析开销。"""

            key = str(value)
            if key not in cache:
                cache[key] = exact_inputform_to_acb(value)
            return cache[key]

        def convert_matrix(records: list[list[Any]]) -> acb_mat:
            """把二维 exact 记录转换为 Acb 稠密矩阵。"""

            return acb_mat([[convert(value) for value in row] for row in records])

        pole_expressions = [
            exact_inputform_expression(value) for value in payload["poles_exact"]
        ]
        zero_positions = [
            index for index, value in enumerate(pole_expressions) if sp.simplify(value) == 0
        ]
        if len(zero_positions) != 1:
            raise ValueError(f"{payload['request_id']}: expected exactly one k=0 pole")
        return cls(
            request_id=str(payload["request_id"]),
            dimension=int(payload["dimension"]),
            poles=[convert(value) for value in payload["poles_exact"]],
            constant=convert_matrix(payload["constant_matrix_exact"]),
            residues=[convert_matrix(matrix) for matrix in payload["residue_matrices_exact"]],
            zero_pole_position=zero_positions[0],
        )

    def taylor_matrix_coefficients(self, center: acb, solution_order: int) -> list[acb_mat]:
        """生成递推到 ``Y_solution_order`` 所需的 ``A_0..A_(order-1)``。"""

        if solution_order <= 0:
            raise ValueError("solution order must be positive")
        inverse_offsets = [acb(1) / (center - pole) for pole in self.poles]
        factors = list(inverse_offsets)
        coefficients: list[acb_mat] = []
        for degree in range(solution_order):
            coefficient = acb_mat(self.constant) if degree == 0 else acb_mat(
                self.dimension, self.dimension
            )
            for residue, factor in zip(self.residues, factors):
                coefficient += residue * factor
            coefficients.append(coefficient)
            factors = [-factor * inverse for factor, inverse in zip(factors, inverse_offsets)]
        return coefficients

    def laurent_at_zero(self, order: int) -> tuple[acb_mat, list[acb_mat]]:
        """生成 ``R0/k + Sum_m A_m k^m`` 的 Acb Laurent/Taylor 系数。"""

        if order <= 0:
            raise ValueError("Laurent regular order must be positive")
        residue_zero = acb_mat(self.residues[self.zero_pole_position])
        regular: list[acb_mat] = []
        for degree in range(order):
            coefficient = acb_mat(self.constant) if degree == 0 else acb_mat(
                self.dimension, self.dimension
            )
            for index, (pole, residue) in enumerate(zip(self.poles, self.residues)):
                if index == self.zero_pole_position:
                    continue
                coefficient -= residue / (pole ** (degree + 1))
            regular.append(coefficient)
        return residue_zero, regular


@dataclass(frozen=True)
class RegulatorRationalMatrixTerm:
    """保存一个 ``matrix/(k-pole)^pole_order`` 精确数值项。"""

    pole: acb
    pole_order: int
    matrix: acb_mat


class FlintRegulatorRationalSystem:
    """保存 ``A(k,rho)=Sum_p rho^p A_p(k)`` 的截断有理矩阵系统。

    每个 ``A_p`` 允许常数矩阵和任意阶固定 pole；因此能够表示移动 pole
    ``1/(k+c*rho)`` 在 ``rho=0`` 展开后产生的高阶 ``k`` pole。
    """

    def __init__(
        self,
        *,
        request_id: str,
        dimension: int,
        constants_by_regulator: list[acb_mat],
        terms_by_regulator: list[list[RegulatorRationalMatrixTerm]],
    ) -> None:
        if not constants_by_regulator or len(constants_by_regulator) != len(terms_by_regulator):
            raise ValueError("regulator system requires equally sized nonempty coefficient lists")
        if any(
            matrix.nrows() != dimension or matrix.ncols() != dimension
            for matrix in constants_by_regulator
        ):
            raise ValueError(f"{request_id}: regulator constant matrix dimension mismatch")
        for terms in terms_by_regulator:
            for term in terms:
                if term.pole_order <= 0:
                    raise ValueError(f"{request_id}: pole order must be positive")
                if term.matrix.nrows() != dimension or term.matrix.ncols() != dimension:
                    raise ValueError(f"{request_id}: regulator pole matrix dimension mismatch")
        self.request_id = request_id
        self.dimension = dimension
        self.constants_by_regulator = constants_by_regulator
        self.terms_by_regulator = terms_by_regulator

    @property
    def regulator_order(self) -> int:
        """返回当前截断的最高 regulator 幂次。"""

        return len(self.constants_by_regulator) - 1

    @classmethod
    def from_payload(cls, payload: dict[str, Any]) -> "FlintRegulatorRationalSystem":
        """读取 exact 字符串 payload，并转换为 FLINT Acb 系数矩阵。"""

        required = {
            "request_id", "dimension", "regulator_order", "regulator_coefficients"
        }
        missing = sorted(required.difference(payload))
        if missing:
            raise ValueError(f"regulator payload is missing fields: {missing}")
        dimension = int(payload["dimension"])
        regulator_order = int(payload["regulator_order"])
        records = payload["regulator_coefficients"]
        if len(records) != regulator_order + 1:
            raise ValueError(
                "regulator coefficient coverage does not match regulator_order"
            )
        cache: dict[str, acb] = {}

        def convert(value: Any) -> acb:
            """缓存 exact 标量转换，避免大矩阵重复解析。"""

            key = str(value)
            if key not in cache:
                cache[key] = exact_inputform_to_acb(value)
            return cache[key]

        def convert_matrix(values: list[list[Any]]) -> acb_mat:
            """转换一个二维 exact 矩阵记录。"""

            return acb_mat([[convert(value) for value in row] for row in values])

        constants: list[acb_mat] = []
        terms_by_regulator: list[list[RegulatorRationalMatrixTerm]] = []
        for expected_power, record in enumerate(records):
            if int(record["regulator_power"]) != expected_power:
                raise ValueError(
                    "regulator coefficient records are not contiguous and ordered"
                )
            constants.append(convert_matrix(record["constant_matrix_exact"]))
            terms_by_regulator.append(
                [
                    RegulatorRationalMatrixTerm(
                        pole=convert(term["pole_exact"]),
                        pole_order=int(term["pole_order"]),
                        matrix=convert_matrix(term["matrix_exact"]),
                    )
                    for term in record["rational_terms"]
                ]
            )
        return cls(
            request_id=str(payload["request_id"]),
            dimension=dimension,
            constants_by_regulator=constants,
            terms_by_regulator=terms_by_regulator,
        )

    def taylor_matrix_coefficients(
        self,
        center: acb,
        solution_order: int,
    ) -> list[list[acb_mat]]:
        """生成 ``A_{m,p}``，返回布局为 ``[regulator_power][taylor_degree]``。"""

        if solution_order <= 0:
            raise ValueError("solution order must be positive")
        result: list[list[acb_mat]] = []
        for constant, terms in zip(
            self.constants_by_regulator, self.terms_by_regulator
        ):
            coefficients = [
                acb_mat(constant) if degree == 0 else acb_mat(
                    self.dimension, self.dimension
                )
                for degree in range(solution_order)
            ]
            for term in terms:
                offset = center - term.pole
                if abs(offset).contains(0):
                    raise ZeroDivisionError(
                        f"{self.request_id}: Taylor center overlaps a pole"
                    )
                for degree in range(solution_order):
                    factor = acb(
                        (-1) ** degree
                        * math.comb(term.pole_order + degree - 1, degree)
                    ) / (offset ** (term.pole_order + degree))
                    coefficients[degree] += term.matrix * factor
            result.append(coefficients)
        return result

    def laurent_matrix_coefficients_at_zero(
        self,
        regular_order: int,
    ) -> dict[tuple[int, int], acb_mat]:
        """生成 ``A_{j,p}``，键为 ``(regulator_power, k_power)``。

        零点 pole 保留其实际负幂；其它固定 pole 在 ``k=0`` 展成 Taylor 级数。
        ``regular_order`` 表示每个 regulator 阶需保留到的最高非负 ``k`` 次数。
        """

        if regular_order < 0:
            raise ValueError("k0 regular order must be nonnegative")
        result: dict[tuple[int, int], acb_mat] = {}
        for regulator_power, (constant, terms) in enumerate(
            zip(self.constants_by_regulator, self.terms_by_regulator)
        ):
            result[(regulator_power, 0)] = acb_mat(constant)
            for term in terms:
                if abs(term.pole).contains(0):
                    key = (regulator_power, -term.pole_order)
                    result[key] = result.get(
                        key, acb_mat(self.dimension, self.dimension)
                    ) + term.matrix
                    continue
                offset = -term.pole
                for degree in range(regular_order + 1):
                    factor = acb(
                        (-1) ** degree
                        * math.comb(term.pole_order + degree - 1, degree)
                    ) / (offset ** (term.pole_order + degree))
                    key = (regulator_power, degree)
                    result[key] = result.get(
                        key, acb_mat(self.dimension, self.dimension)
                    ) + term.matrix * factor
        return result


def vector_taylor_coefficients(
    matrix_coefficients: list[acb_mat],
    initial_vector: acb_mat,
) -> list[acb_mat]:
    """按 ``Y'=A Y`` 递推一个当前解向量，不构造 fundamental matrix。"""

    if initial_vector.ncols() != 1:
        raise ValueError("initial value must be a column vector")
    coefficients = [acb_mat(initial_vector)]
    for degree in range(len(matrix_coefficients)):
        total = acb_mat(initial_vector.nrows(), 1)
        for matrix_degree in range(degree + 1):
            total += matrix_coefficients[matrix_degree] * coefficients[degree - matrix_degree]
        coefficients.append(total / acb(degree + 1))
    return coefficients


def evaluate_vector_series(coefficients: list[acb_mat], delta: acb) -> acb_mat:
    """用 Horner 法计算列向量 Taylor 级数。"""

    if not coefficients:
        raise ValueError("Taylor coefficient list must not be empty")
    value = acb_mat(coefficients[0].nrows(), 1)
    for coefficient in reversed(coefficients):
        value = value * delta + coefficient
    return value


def transport_one_step(
    system: FlintPoleResidueSystem,
    initial_vector: acb_mat,
    start: acb,
    target: acb,
    order: int,
) -> tuple[acb_mat, float]:
    """用指定阶数完成一段普通点 Taylor 输运并返回墙钟时间。"""

    start_clock = time.perf_counter()
    matrix_coefficients = system.taylor_matrix_coefficients(start, order)
    vector_coefficients = vector_taylor_coefficients(matrix_coefficients, initial_vector)
    result = evaluate_vector_series(vector_coefficients, target - start)
    return result, time.perf_counter() - start_clock


def transport_path(
    system: FlintPoleResidueSystem,
    initial_vector: acb_mat,
    path: list[acb],
    order: int,
) -> tuple[list[acb_mat], list[dict[str, Any]], float]:
    """沿给定普通点路径逐段输运，返回全部快照和逐段耗时。"""

    if len(path) < 2:
        raise ValueError("transport path needs at least two points")
    vector = acb_mat(initial_vector)
    snapshots = [acb_mat(vector)]
    reports: list[dict[str, Any]] = []
    total_clock = time.perf_counter()
    for index, (start, target) in enumerate(zip(path[:-1], path[1:]), start=1):
        vector, elapsed = transport_one_step(system, vector, start, target, order)
        # 这里执行任意精度点算术；累计截断误差由独立阶数链估计，不把 Acb 外包球跨段传播。
        vector = acb_midpoint_matrix(vector)
        snapshots.append(acb_mat(vector))
        reports.append(
            {
                "segment_index": index,
                "start": acb_record(start),
                "target": acb_record(target),
                "order": order,
                "elapsed_seconds": elapsed,
            }
        )
    return snapshots, reports, time.perf_counter() - total_clock


def transport_path_refined(
    system: FlintPoleResidueSystem,
    primary_initial: acb_mat,
    reference_initial: acb_mat,
    path: list[acb],
    *,
    primary_order: int,
    reference_order: int,
) -> tuple[list[acb_mat], list[acb_mat], list[dict[str, Any]], float]:
    """独立推进主阶和参考阶分支，记录完整累计 refinement 误差。"""

    if not 0 < primary_order < reference_order:
        raise ValueError("transport primary/reference orders are invalid")
    primary = acb_mat(primary_initial)
    reference = acb_mat(reference_initial)
    primary_snapshots = [acb_mat(primary)]
    reference_snapshots = [acb_mat(reference)]
    reports: list[dict[str, Any]] = []
    total_clock = time.perf_counter()
    for index, (start, target) in enumerate(zip(path[:-1], path[1:]), start=1):
        segment_clock = time.perf_counter()
        primary, primary_seconds = transport_one_step(
            system, primary, start, target, primary_order
        )
        reference, reference_seconds = transport_one_step(
            system, reference, start, target, reference_order
        )
        # 两条链分别重取中点，保持其独立性并消除区间包裹效应。
        primary = acb_midpoint_matrix(primary)
        reference = acb_midpoint_matrix(reference)
        try:
            relative = relative_difference_inf(primary, reference)
        except ZeroDivisionError as error:
            denominator = vector_norm_inf(reference)
            raise ArithmeticError(
                "transport refinement lost a nonzero reference norm at "
                f"segment {index}: denominator={denominator}, "
                f"primary_accuracy_digits={minimum_vector_accuracy_digits(primary)}, "
                f"reference_accuracy_digits={minimum_vector_accuracy_digits(reference)}"
            ) from error
        primary_snapshots.append(acb_mat(primary))
        reference_snapshots.append(acb_mat(reference))
        reports.append(
            {
                "segment_index": index,
                "start": acb_record(start),
                "target": acb_record(target),
                "primary_order": primary_order,
                "reference_order": reference_order,
                "refinement_relative_delta_inf": arb_record(relative),
                "refinement_relative_delta_midpoint": arb_midpoint_float(relative),
                "primary_seconds": primary_seconds,
                "reference_seconds": reference_seconds,
                "elapsed_seconds": time.perf_counter() - segment_clock,
            }
        )
    return (
        primary_snapshots,
        reference_snapshots,
        reports,
        time.perf_counter() - total_clock,
    )


def build_positive_real_fractional_path(
    poles: list[acb],
    first_point: acb,
    *,
    segment_count: int,
    step_fraction: fmpq,
) -> tuple[list[acb], list[FractionalPathSegment]]:
    """每段沿正实轴前进当前最近 pole 距离的固定比例。"""

    if segment_count <= 0:
        raise ValueError("segment count must be positive")
    fraction = arb(step_fraction)
    if not 0 < arb_midpoint_float(fraction) < 1:
        raise ValueError("step fraction must lie strictly between zero and one")
    if first_point.real.contains(0) or not first_point.imag.contains(0):
        raise ValueError("first point must be positive and real")
    points = [acb(first_point)]
    segments: list[FractionalPathSegment] = []
    for index in range(1, segment_count + 1):
        start = points[-1]
        nearest_pole = min(poles, key=lambda pole: arb_midpoint_float(abs(start - pole)))
        radius = abs(start - nearest_pole)
        step = radius * fraction
        target = start - acb(step)
        segments.append(
            FractionalPathSegment(
                index=index,
                start=start,
                target=target,
                nearest_pole=nearest_pole,
                radius=radius,
                step=step,
                step_over_radius=step / radius,
            )
        )
        points.append(target)
    return points, segments


def _exact_matrix_to_acb(records: list[list[Any]]) -> acb_mat:
    """把 exact 二维记录转换为 Acb 稠密矩阵。"""

    cache: dict[str, acb] = {}

    def convert(value: Any) -> acb:
        key = str(value)
        if key not in cache:
            cache[key] = exact_inputform_to_acb(value)
        return cache[key]

    return acb_mat([[convert(value) for value in row] for row in records])


def _exact_vector_to_acb(records: list[Any]) -> acb_mat:
    """把 exact 一维记录转换为 Acb 列向量。"""

    return column_vector([exact_inputform_to_acb(value) for value in records])


def _validate_k0_sample_indices(
    sample_points: list[acb],
    fit_index_1based: int,
    stability_index_1based: int,
    validation_indices_1based: list[int],
) -> tuple[int, int, list[int]]:
    """统一检查 k0 匹配、稳定性和验证点索引。"""

    fit_index = fit_index_1based - 1
    stability_index = stability_index_1based - 1
    validation = sorted({index - 1 for index in validation_indices_1based})
    all_indices = [fit_index, stability_index, *validation]
    if any(index < 0 or index >= len(sample_points) for index in all_indices):
        raise ValueError("k0 matching or validation sample index is out of range")
    if fit_index in validation or stability_index in validation:
        raise ValueError("k0 matching/stability sample overlaps validation set")
    return fit_index, stability_index, validation


def _local_single_root_matrix(
    point: acb,
    root: acb,
    coefficient_by_log: list[list[acb_mat]],
) -> acb_mat:
    """计算单根 Jordan 路线的局部基本矩阵。"""

    dimension = coefficient_by_log[0][0].nrows()
    logarithm = point.log()
    value = acb_mat(dimension, dimension)
    for log_degree, series in enumerate(coefficient_by_log):
        polynomial = acb_mat(dimension, dimension)
        for coefficient in reversed(series):
            polynomial = polynomial * point + coefficient
        value += polynomial * (logarithm ** log_degree)
    return value * (point**root)


def _solve_single_root_jordan_k0(
    system: FlintPoleResidueSystem,
    manifest: dict[str, Any],
    sample_points: list[acb],
    sample_vectors: list[acb_mat],
    *,
    series_order: int,
    fit_index_1based: int,
    stability_index_1based: int,
    validation_indices_1based: list[int],
) -> tuple[acb_mat, dict[str, Any], list[K0LeadingLogCoefficient]]:
    """按 exact nilpotent gate 用 Acb 递推单根 Jordan 局部基本解。"""

    clock = time.perf_counter()
    residue, regular = system.laurent_at_zero(series_order)
    dimension = system.dimension
    identity = identity_matrix(dimension)
    root_expression = exact_inputform_expression(manifest["root_exact"])
    root = exact_inputform_to_acb(manifest["root_exact"])
    maximum_log_degree = int(manifest["maximum_log_degree"])
    nilpotent = _exact_matrix_to_acb(manifest["nilpotent_exact"])
    coefficient_by_log: list[list[acb_mat]] = []
    nilpotent_power = acb_mat(identity)
    for log_degree in range(maximum_log_degree + 1):
        if log_degree > 0:
            nilpotent_power = nilpotent_power * nilpotent
        coefficient_by_log.append(
            [nilpotent_power / acb(math.factorial(log_degree))]
        )
    for degree in range(1, series_order + 1):
        operator_inverse = acb_mat(dimension, dimension)
        nilpotent_power = acb_mat(identity)
        for nilpotent_degree in range(maximum_log_degree + 1):
            operator_inverse += nilpotent_power / acb(
                degree ** (nilpotent_degree + 1)
            )
            nilpotent_power = nilpotent_power * nilpotent
        degree_coefficients = [
            acb_mat(dimension, dimension) for _ in range(maximum_log_degree + 1)
        ]
        for log_degree in range(maximum_log_degree, -1, -1):
            right = acb_mat(dimension, dimension)
            for regular_degree in range(degree):
                right += regular[regular_degree] * coefficient_by_log[log_degree][
                    degree - 1 - regular_degree
                ]
            if log_degree < maximum_log_degree:
                right -= degree_coefficients[log_degree + 1] * acb(log_degree + 1)
            degree_coefficients[log_degree] = operator_inverse * right
        for log_degree, coefficient in enumerate(degree_coefficients):
            coefficient_by_log[log_degree].append(coefficient)
    fit_index, stability_index, validation_indices = _validate_k0_sample_indices(
        sample_points,
        fit_index_1based,
        stability_index_1based,
        validation_indices_1based,
    )
    fit_matrix = _local_single_root_matrix(
        sample_points[fit_index], root, coefficient_by_log
    )
    constants = fit_matrix.solve(sample_vectors[fit_index])
    stability_constants = _local_single_root_matrix(
        sample_points[stability_index], root, coefficient_by_log
    ).solve(sample_vectors[stability_index])
    if sp.simplify(root_expression) == 0:
        endpoint = coefficient_by_log[0][0] * constants
        stability_endpoint = coefficient_by_log[0][0] * stability_constants
    else:
        endpoint = acb_mat(dimension, 1)
        stability_endpoint = acb_mat(dimension, 1)
    validation = []
    for index in validation_indices:
        reconstructed = _local_single_root_matrix(
            sample_points[index], root, coefficient_by_log
        ) * constants
        error = relative_difference_inf(reconstructed, sample_vectors[index])
        validation.append(
            {
                "sample_index_1based": index + 1,
                "k": acb_record(sample_points[index]),
                "relative_error_inf": arb_record(error),
                "relative_error_midpoint": arb_midpoint_float(error),
            }
        )
    # 只有绝对幂为零的 log 项会阻碍 k -> 0 极限；正幂 log 项随 k 一同消失。
    leading_log_coefficients = []
    leading_logs = []
    for degree in range(series_order + 1):
        absolute_power = sp.simplify(root_expression + degree)
        if absolute_power != 0:
            continue
        for log_degree in range(1, maximum_log_degree + 1):
            coefficient = coefficient_by_log[log_degree][degree] * constants
            norm = vector_norm_inf(coefficient)
            leading_log_coefficients.append(
                K0LeadingLogCoefficient(
                    absolute_power_exact=str(absolute_power),
                    log_degree=log_degree,
                    coefficient_vector=coefficient,
                )
            )
            leading_logs.append(
                {
                    "absolute_power_exact": str(absolute_power),
                    "log_degree": log_degree,
                    "coefficient_norm_inf": arb_record(norm),
                    "coefficient_norm_midpoint": arb_midpoint_float(norm),
                }
            )
    stability = relative_difference_inf(stability_endpoint, endpoint)
    return endpoint, {
        "route": "single_root_jordan_exact_manifest_acb",
        "series_order": series_order,
        "root_exact": str(root_expression),
        "maximum_log_degree": maximum_log_degree,
        "matching_sample_index_1based": fit_index + 1,
        "stability_sample_index_1based": stability_index + 1,
        "finite_part_cross_match_relative_delta_inf": arb_record(stability),
        "finite_part_cross_match_relative_delta_midpoint": arb_midpoint_float(stability),
        "actual_log_power_norms": leading_logs,
        "validation": validation,
        "validation_max_relative_error_midpoint": max(
            record["relative_error_midpoint"] for record in validation
        ),
        "endpoint_minimum_accuracy_digits": minimum_vector_accuracy_digits(endpoint),
        "elapsed_seconds": time.perf_counter() - clock,
    }, leading_log_coefficients


def _solve_projected_degree(
    projectors: dict[sp.Expr, acb_mat],
    absolute_power: sp.Expr,
    right_by_log: list[acb_mat],
    *,
    solution_index: int,
    resonance_gates: dict[str, bool],
) -> list[acb_mat]:
    """按 exact resonance gate 解一个幂次的 Acb power-log 系数。"""

    dimension = right_by_log[0].nrows()
    existing_log_degree = len(right_by_log) - 1
    if absolute_power not in projectors:
        inverse = acb_mat(dimension, dimension)
        for root, projector in projectors.items():
            inverse += projector / exact_inputform_to_acb(absolute_power - root)
        coefficients = [
            acb_mat(dimension, 1) for _ in range(existing_log_degree + 1)
        ]
        for log_degree in range(existing_log_degree, -1, -1):
            corrected = acb_mat(right_by_log[log_degree])
            if log_degree < existing_log_degree:
                corrected -= coefficients[log_degree + 1] * acb(log_degree + 1)
            coefficients[log_degree] = inverse * corrected
        return coefficients
    resonant_projector = projectors[absolute_power]
    reduced_inverse = acb_mat(dimension, dimension)
    for root, projector in projectors.items():
        if root != absolute_power:
            reduced_inverse += projector / exact_inputform_to_acb(absolute_power - root)
    coefficients = [
        acb_mat(dimension, 1) for _ in range(existing_log_degree + 2)
    ]
    for log_degree in range(existing_log_degree, -1, -1):
        corrected = acb_mat(right_by_log[log_degree])
        corrected -= coefficients[log_degree + 1] * acb(log_degree + 1)
        gate_key = f"{solution_index}:{absolute_power}:{log_degree}"
        if gate_key not in resonance_gates:
            raise ValueError(
                f"the exact resonance manifest is missing the gate encoded as "
                f"'{gate_key}' (solution index, absolute power, log degree); "
                f"regenerate the manifest so every resonance gate is recorded"
            )
        if bool(resonance_gates[gate_key]):
            defect = resonant_projector * corrected
            coefficients[log_degree + 1] += defect / acb(log_degree + 1)
            corrected -= defect
        coefficients[log_degree] = reduced_inverse * corrected
    while len(coefficients) > 1 and all(
        abs(coefficients[-1][row, 0]).contains(0)
        for row in range(dimension)
    ):
        coefficients.pop()
    return coefficients


def _local_diagonalizable_matrix(
    point: acb,
    roots: list[acb],
    series_by_solution: list[list[list[acb_mat]]],
) -> acb_mat:
    """计算可对角化根路线的局部基本矩阵。"""

    dimension = len(series_by_solution)
    logarithm = point.log()
    columns: list[acb_mat] = []
    for root, series in zip(roots, series_by_solution):
        value = acb_mat(dimension, 1)
        for degree_coefficients in reversed(series):
            log_polynomial = acb_mat(dimension, 1)
            for coefficient in reversed(degree_coefficients):
                log_polynomial = log_polynomial * logarithm + coefficient
            value = value * point + log_polynomial
        columns.append(value * (point**root))
    return acb_mat(
        [
            [columns[column][row, 0] for column in range(dimension)]
            for row in range(dimension)
        ]
    )


def _solve_diagonalizable_k0(
    system: FlintPoleResidueSystem,
    manifest: dict[str, Any],
    sample_points: list[acb],
    sample_vectors: list[acb_mat],
    *,
    series_order: int,
    fit_index_1based: int,
    stability_index_1based: int,
    validation_indices_1based: list[int],
) -> tuple[acb_mat, dict[str, Any], list[K0LeadingLogCoefficient]]:
    """按 exact projector/resonance gate 用 Acb 递推可对角化局部基。"""

    clock = time.perf_counter()
    _, regular = system.laurent_at_zero(series_order)
    dimension = system.dimension
    roots_exact = [exact_inputform_expression(value) for value in manifest["roots_exact"]]
    projectors = {
        root: _exact_matrix_to_acb(records)
        for root, records in zip(roots_exact, manifest["projectors_exact"])
    }
    solution_roots_exact = [
        exact_inputform_expression(value) for value in manifest["solution_roots_exact"]
    ]
    solution_roots = [exact_inputform_to_acb(value) for value in solution_roots_exact]
    initial_vectors = [
        _exact_vector_to_acb(records) for records in manifest["initial_vectors_exact"]
    ]
    resonance_gates = {
        str(key): bool(value) for key, value in manifest["resonance_gates"].items()
    }
    series_by_solution: list[list[list[acb_mat]]] = []
    log_records = []
    for solution_index, (root_exact, initial) in enumerate(
        zip(solution_roots_exact, initial_vectors), start=1
    ):
        series: list[list[acb_mat]] = [[initial]]
        for degree in range(1, series_order + 1):
            previous_log_degree = max(len(item) for item in series) - 1
            right_by_log = [
                acb_mat(dimension, 1) for _ in range(previous_log_degree + 1)
            ]
            for regular_degree in range(degree):
                earlier = series[degree - 1 - regular_degree]
                for log_degree, coefficient in enumerate(earlier):
                    right_by_log[log_degree] += regular[regular_degree] * coefficient
            coefficients = _solve_projected_degree(
                projectors,
                root_exact + degree,
                right_by_log,
                solution_index=solution_index,
                resonance_gates=resonance_gates,
            )
            if len(coefficients) - 1 > previous_log_degree:
                log_records.append(
                    {
                        "solution_index": solution_index,
                        "root_exact": str(root_exact),
                        "series_degree": degree,
                        "absolute_power_exact": str(root_exact + degree),
                        "new_maximum_log_degree": len(coefficients) - 1,
                    }
                )
            series.append(coefficients)
        series_by_solution.append(series)
    fit_index, stability_index, validation_indices = _validate_k0_sample_indices(
        sample_points,
        fit_index_1based,
        stability_index_1based,
        validation_indices_1based,
    )
    fit_matrix = _local_diagonalizable_matrix(
        sample_points[fit_index], solution_roots, series_by_solution
    )
    constants = fit_matrix.solve(sample_vectors[fit_index])
    stability_constants = _local_diagonalizable_matrix(
        sample_points[stability_index], solution_roots, series_by_solution
    ).solve(sample_vectors[stability_index])
    endpoint = acb_mat(dimension, 1)
    stability_endpoint = acb_mat(dimension, 1)
    for root_exact, initial, index in zip(
        solution_roots_exact, initial_vectors, range(dimension)
    ):
        if sp.simplify(root_exact) == 0:
            endpoint += initial * constants[index, 0]
            stability_endpoint += initial * stability_constants[index, 0]
    grouped_leading_logs: dict[tuple[str, int], acb_mat] = {}
    for root_exact, series, index in zip(
        solution_roots_exact, series_by_solution, range(dimension)
    ):
        for degree, coefficients in enumerate(series):
            absolute_power = sp.simplify(root_exact + degree)
            if absolute_power != 0:
                continue
            for log_degree, coefficient in enumerate(coefficients[1:], start=1):
                key = (str(absolute_power), log_degree)
                if key not in grouped_leading_logs:
                    grouped_leading_logs[key] = acb_mat(dimension, 1)
                grouped_leading_logs[key] += coefficient * constants[index, 0]
    leading_log_coefficients = [
        K0LeadingLogCoefficient(power, log_degree, coefficient)
        for (power, log_degree), coefficient in sorted(grouped_leading_logs.items())
    ]
    leading_log_norms = [
        {
            "absolute_power_exact": record.absolute_power_exact,
            "log_degree": record.log_degree,
            "coefficient_norm_inf": arb_record(vector_norm_inf(record.coefficient_vector)),
            "coefficient_norm_midpoint": arb_midpoint_float(
                vector_norm_inf(record.coefficient_vector)
            ),
        }
        for record in leading_log_coefficients
    ]
    validation = []
    for index in validation_indices:
        reconstructed = _local_diagonalizable_matrix(
            sample_points[index], solution_roots, series_by_solution
        ) * constants
        error = relative_difference_inf(reconstructed, sample_vectors[index])
        validation.append(
            {
                "sample_index_1based": index + 1,
                "k": acb_record(sample_points[index]),
                "relative_error_inf": arb_record(error),
                "relative_error_midpoint": arb_midpoint_float(error),
            }
        )
    stability = relative_difference_inf(stability_endpoint, endpoint)
    return endpoint, {
        "route": "diagonalizable_real_roots_exact_manifest_acb",
        "series_order": series_order,
        "roots_exact": [str(root) for root in roots_exact],
        "log_terms": log_records,
        "actual_log_power_norms": leading_log_norms,
        "matching_sample_index_1based": fit_index + 1,
        "stability_sample_index_1based": stability_index + 1,
        "finite_part_cross_match_relative_delta_inf": arb_record(stability),
        "finite_part_cross_match_relative_delta_midpoint": arb_midpoint_float(stability),
        "validation": validation,
        "validation_max_relative_error_midpoint": max(
            record["relative_error_midpoint"] for record in validation
        ),
        "endpoint_minimum_accuracy_digits": minimum_vector_accuracy_digits(endpoint),
        "elapsed_seconds": time.perf_counter() - clock,
    }, leading_log_coefficients


def solve_k0_finite_part(
    system: FlintPoleResidueSystem,
    manifest: dict[str, Any],
    sample_points: list[acb],
    sample_vectors: list[acb_mat],
    *,
    series_order: int,
    fit_index_analytic_leading: int,
    fit_index_leading_log: int,
    stability_index_analytic_leading: int,
    stability_index_leading_log: int,
    validation_indices_1based: list[int],
) -> tuple[acb_mat, dict[str, Any], list[K0LeadingLogCoefficient]]:
    """提取 ``k=0`` finite part，并返回实际 ``k^0 log(k)^q`` 审计向量。"""

    if manifest.get("status") != "passed" or manifest.get("request_id") != system.request_id:
        raise ValueError(
            f"request {system.request_id}: the supplied k=0 manifest either "
            f"belongs to a different request or did not pass validation; "
            f"regenerate it for this request before extracting the finite part"
        )
    route = manifest.get("route")
    if route == "single_root_jordan_exact_gate":
        return _solve_single_root_jordan_k0(
            system,
            manifest,
            sample_points,
            sample_vectors,
            series_order=series_order,
            fit_index_1based=fit_index_leading_log,
            stability_index_1based=stability_index_leading_log,
            validation_indices_1based=validation_indices_1based,
        )
    if route == "diagonalizable_real_roots_exact_gate":
        return _solve_diagonalizable_k0(
            system,
            manifest,
            sample_points,
            sample_vectors,
            series_order=series_order,
            fit_index_1based=fit_index_analytic_leading,
            stability_index_1based=stability_index_analytic_leading,
            validation_indices_1based=validation_indices_1based,
        )
    raise ValueError(
        f"request {system.request_id}: the k=0 manifest declares route '{route}', "
        f"which this solver does not recognize; regenerate the manifest with a "
        f"supported route (a single Jordan root or diagonalizable real roots)"
    )
