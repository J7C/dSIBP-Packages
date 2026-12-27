#!/usr/bin/env python3
"""用 python-flint/Acb 求解 pole/residue 形式的 Step3 NDEs。

输入系统必须已经写成
``Y'(k)=(C+Sum_p R_p/(k-p))Y(k)``，并完成物理参数与 convention 数值代入；
模块提供 exact InputForm 到 Acb 的转换、带半径的序列化记录、正实轴目标点路径
与普通点 Taylor 输运。数值矩阵只使用 FLINT AcbMat；SymPy 仅解析 exact
InputForm，不参与数值矩阵运算。

公开接口：``FlintPoleResidueSystem.from_payload`` 读取系统，
``build_positive_real_path_through_targets`` 生成正实轴目标点路径，
``transport_path`` 完成指定阶数的逐段输运。
"""

from __future__ import annotations

import math
import re
import time
from dataclasses import dataclass
from typing import Any

import sympy as sp
from flint import acb, acb_mat, arb, fmpq

from .systems import _pole_coefficient_stream
from .transport import evaluate_vector_series
from .core import (
    acb_midpoint_matrix,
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

    def _pole_offsets(self, center: acb) -> list[acb]:
        offsets = [pole - center for pole in self.poles]
        if any(offset.contains(0) for offset in offsets):
            raise ZeroDivisionError(f"{self.request_id}: Taylor center overlaps a pole")
        return offsets

    def solution_taylor_coefficients(
        self, center: acb, order: int, initial_vector: acb_mat
    ) -> list[acb_mat]:
        """在普通中心递推单列或多列解；每个留数只保存上一阶辅助态。"""

        if order <= 0:
            raise ValueError("solution order must be positive")
        width = initial_vector.ncols()
        if initial_vector.nrows() != self.dimension or width < 1:
            raise ValueError(f"{self.request_id}: initial vector dimension mismatch")
        stream = _pole_coefficient_stream(
            initial_vector, self._pole_offsets(center), self.residues, (self.constant,)
        )
        return [next(stream) for _ in range(order + 1)]

    def taylor_matrix_coefficients(self, center: acb, solution_order: int) -> list[acb_mat]:
        """生成递推到 ``Y_solution_order`` 所需的 ``A_0..A_(order-1)``。"""

        if solution_order <= 0:
            raise ValueError("solution order must be positive")
        inverse_offsets = [-acb(1) / offset for offset in self._pole_offsets(center)]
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


def transport_one_step(
    system: FlintPoleResidueSystem,
    initial_vector: acb_mat,
    start: acb,
    target: acb,
    order: int,
) -> tuple[acb_mat, float]:
    """用指定阶数完成一段普通点 Taylor 输运并返回墙钟时间。"""

    start_clock = time.perf_counter()
    if initial_vector.ncols() != 1:
        raise ValueError("initial value must be a column vector")
    if any((target - pole).contains(0) for pole in system.poles):
        raise ZeroDivisionError(f"{system.request_id}: ordinary target overlaps a pole")
    vector_coefficients = system.solution_taylor_coefficients(start, order, initial_vector)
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
def build_positive_real_path_through_targets(
    poles: list[acb],
    first_point: acb,
    targets: list[acb],
    *,
    step_fraction: fmpq,
) -> tuple[list[acb], list[FractionalPathSegment], list[int]]:
    """按最近 pole 半径限步，并依次精确命中所有正实轴目标点。"""

    fraction = arb(step_fraction)
    if not 0 < arb_midpoint_float(fraction) < 1:
        raise ValueError("step fraction must lie strictly between zero and one")
    points = [acb(first_point)]
    segments: list[FractionalPathSegment] = []
    target_positions: list[int] = []
    for target in targets:
        if arb_midpoint_float(target.real) >= arb_midpoint_float(points[-1].real):
            raise ValueError("required positive-real targets must decrease strictly")
        while arb_midpoint_float(points[-1].real - target.real) > 0:
            start = points[-1]
            nearest_pole = min(
                poles,
                key=lambda pole: arb_midpoint_float(abs(start - pole)),
            )
            radius = abs(start - nearest_pole)
            maximum_step = radius * fraction
            remaining = start.real - target.real
            if arb_midpoint_float(maximum_step) >= arb_midpoint_float(remaining):
                next_point = acb(target)
                step = abs(next_point - start)
            else:
                step = maximum_step
                next_point = start - acb(step)
            segment = FractionalPathSegment(
                index=len(segments) + 1,
                start=start,
                target=next_point,
                nearest_pole=nearest_pole,
                radius=radius,
                step=step,
                step_over_radius=step / radius,
            )
            segments.append(segment)
            points.append(next_point)
        target_positions.append(len(points) - 1)
    return points, segments, target_positions
