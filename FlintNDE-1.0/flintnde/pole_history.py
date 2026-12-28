"""在普通点由已约分的 Q(i) 有理矩阵直接递推单列或多列 Taylor 解。

每行同分母项先合并为 B(x)Y，再逐因子解 D(x)U=B(x)Y。辅助态只保留
因子次数所需的历史；输出仍是全部解系数，供段内求值和前缀比较使用。
本模块不做奇点分类或局部延拓，矩阵采样接口沿用 AnalyticMatrixSystem。
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field
from functools import cached_property
from typing import TYPE_CHECKING

from flint import acb, acb_mat, acb_poly, ctx

from . import projection
from .exact_gaussian import GaussianPolynomial
from .systems import AnalyticMatrixSystem

if TYPE_CHECKING:
    from .singularities import RationalFunction


# 将重因子拆成连续除法，避免直接展开高次分母导致球半径快速增长。
def _denominator_chain(denominator: GaussianPolynomial) -> tuple[GaussianPolynomial, ...]:
    """分解首一分母并精确回乘；不能在 Q(i) 分裂的因子直接保留，不近似取根。"""

    chain = []
    product = GaussianPolynomial.from_coefficients([1])
    for factor, count in denominator.squarefree_factors():
        factors = [factor]
        if factor.degree > 1:
            try:
                roots = factor.gaussian_rational_roots()
            except ValueError:
                pass
            else:
                factors = [GaussianPolynomial.from_coefficients([-root, 1]) for root, _ in roots]
        for part in factors * count:
            product *= part
            chain.append(part)
    if not (product - denominator).is_zero:
        raise ArithmeticError("exact denominator reconstruction failed")
    return tuple(chain)


# 每段在当前工作精度下重新平移，绝不跨中心或跨精度复用 Acb 系数。
def _shift(polynomial: GaussianPolynomial, center: acb) -> list[acb]:
    """按升幂返回 p(center+s) 的球系数，保留所有非精确零项。"""

    source = acb_poly([value.to_acb() for value in polynomial.coefficients()])
    return list(source(acb_poly([center, 1])))


class _Division:
    """一个因子的多列除法状态；历史从最新阶到最早阶排列。"""

    def __init__(self, factor: GaussianPolynomial, center: acb) -> None:
        """仅当局部分母常数项可认证非零时才允许递推。"""

        constant, *tail = _shift(factor, center)
        if constant.contains(0) or not constant.is_finite():
            raise ValueError("Taylor center overlaps a pole or denominator is unresolved")
        self.inverse = acb(1) / constant
        self.tail = tail
        self.history: deque[list[acb]] = deque(maxlen=len(self.tail))

    def advance(self, source: list[acb]) -> list[acb]:
        """解出本阶 U_n=(source_n-Σ D_k U_{n-k})/D_0，不改写上游历史。"""

        result = source.copy()
        for weight, previous in zip(self.tail, self.history):
            for index, value in enumerate(previous):
                result[index] -= weight * value
        for index in range(len(result)):
            result[index] *= self.inverse
        self.history.appendleft(result)
        return result


@dataclass(frozen=True, kw_only=True)
class PoleHistorySystem(AnalyticMatrixSystem):
    """有理系统的普通点视图，保留原 evaluator、奇点距离和矩阵 Taylor 接口。"""

    entries: tuple[tuple[RationalFunction, ...], ...] = field(repr=False)

    @cached_property
    def _groups(self):
        """按行和精确分母分组，只缓存与中心、工作精度无关的多项式。"""

        chains = {}
        keys = {}
        groups = []
        for row_index, row in enumerate(self.entries):
            numerators = {}
            for column, entry in enumerate(row):
                numerator, denominator = entry.exact_polynomials()
                if numerator.is_zero:
                    continue
                key = denominator._group_key(keys)
                if key not in chains:
                    chains[key] = _denominator_chain(denominator)
                numerators.setdefault(key, []).append((column, numerator))
            for key, terms in numerators.items():
                groups.append((row_index, terms, chains[key]))
        return groups

    @cached_property
    def _parts(self):
        """小矩阵或不足半密度时，直接沿用逐行分母链。"""
        if self.dimension < 8 or 2 * sum(len(t) for _, t, _ in self._groups) < self.dimension**2:
            return None
        try:
            return projection.split_groups(self._groups)
        except (ArithmeticError, ValueError):
            return None

    def _plan(self):
        """按调用精度缓存投影，包括该精度下拒绝压缩的结果。"""
        if not self._parts:
            return None
        cached = getattr(self, '_compiled', None)
        if cached is None or cached[0] != ctx.prec:
            # 代数根及留数只编译一次；保护位不改变输入球或调用方精度。
            with ctx.extraprec(128):
                plan = projection.compile_projection(*self._parts, self.dimension)
            cached = ctx.prec, plan
            object.__setattr__(self, '_compiled', cached)
        return cached[1]

    @cached_property
    def max_numerator_degree(self):
        return max((p.degree for _, terms, _ in self._groups for _, p in terms), default=0)

    def solution_taylor_coefficients(
        self, center: acb, order: int, initial_vector: acb_mat, *,
        use_projection: bool = True, diagnostics: dict | None = None,
    ) -> list[acb_mat]:
        """给定普通中心及初值矩阵，返回 Y_0..Y_order；拒绝奇点及形状不符的初值。"""

        if order <= 0:
            raise ValueError("Taylor order must be positive")
        width = initial_vector.ncols()
        if initial_vector.nrows() != self.dimension or width < 1:
            raise ValueError(f"{self.name}: initial vector dimension mismatch")
        if any((center - pole).contains(0) for pole in self.singularities):
            raise ValueError(f"{self.name}: Taylor center overlaps a pole")

        plan = self._plan() if use_projection else None
        if plan is not None:
            with ctx.extraprec(64):
                result = projection.projected_coefficients(plan, center, order, initial_vector)
            if result is not None:
                if diagnostics is not None:
                    diagnostics["recurrence"] = "projected"
                    diagnostics["projection_cost_ratio"] = plan.cost_ratio
                return result
            if diagnostics is not None:
                diagnostics["projection_fallback"] = "projection unavailable at this center"
        if diagnostics is not None:
            diagnostics["recurrence"] = "original_denominators"

        # 每行的不同分母分别维护状态，避免对互素分母通分造成次数和稠密度膨胀。
        groups = []
        depth = 1
        for row, numerators, chain in self._groups:
            terms = []
            for column, numerator in numerators:
                for lag, weight in enumerate(_shift(numerator, center)):
                    if not weight.is_zero():
                        terms.append((lag, column, weight))
                        depth = max(depth, lag + 1)
            groups.append((row, terms, [_Division(part, center) for part in chain]))

        solution = [acb_mat(initial_vector)]
        history = deque(maxlen=depth)
        for degree in range(order):
            history.appendleft(solution[-1].entries() if width == 1 else solution[-1].tolist())
            total = [[acb(0) for _ in range(width)] for _ in range(self.dimension)]
            for row, terms, divisions in groups:
                # 单列只省去列循环，保留逐项累加顺序和各分母的除法状态。
                if width == 1:
                    scalar = acb(0)
                    for lag, column, weight in terms:
                        if lag <= degree:
                            scalar += weight * history[lag][column]
                    source = [scalar]
                else:
                    source = [acb(0) for _ in range(width)]
                    for lag, column, weight in terms:
                        if lag <= degree:
                            for index, value in enumerate(history[lag][column]):
                                source[index] += weight * value
                for division in divisions:
                    source = division.advance(source)
                for index, value in enumerate(source):
                    total[row][index] += value
            solution.append(acb_mat(total) / acb(degree + 1))
        return solution
