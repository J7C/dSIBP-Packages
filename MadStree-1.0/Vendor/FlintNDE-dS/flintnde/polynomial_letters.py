"""保留完整留数/source 的多项式 dlog 系统与有限宽度辅助状态。"""
from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from math import comb
from operator import add, sub
from flint import acb, acb_mat
from .exact_gaussian import GaussianMatrix, gaussian_rational


def shift_polynomial(coefficients, center):
    """平移标量多项式；精确中心保留 Q(i)，普通数值中心使用 Acb。"""
    return tuple(sum((coefficients[k] * center ** (k-j) * comb(k, j)
                      for k in range(j, len(coefficients))), center * 0)
                 for j in range(len(coefficients)))


def _row_projection(residue):
    """按 Q(i) 整行分组，返回代表行 V 与带符号行号 U；零行不占辅助态。"""
    indices, basis, lift = {}, [], []
    for re, im in zip(residue.real.table(), residue.imag.table()):
        row = tuple((j, x, y) for j, (x, y) in enumerate(zip(re, im)) if x or y)
        if not row:
            lift.append(0)
            continue
        if row not in indices:
            basis.append([acb(x, y) for x, y in zip(re, im)])
            indices[row] = len(basis)
            indices[tuple((j, -x, -y) for j, x, y in row)] = -len(basis)
        lift.append(indices[row])
    # 只有明显缩窄才抵得过逐项还原；不按数值阈值裁秩或找线性组合。
    if not basis or 2 * len(basis) > residue.nrows:
        return residue.to_acb(), None
    return acb_mat(basis), tuple(lift)


class LetterHistory:
    """逐阶保存至多 deg(p) 组 log 系数，辅助态不增加积分常数。"""
    def __init__(self, terms, dimension, columns, exact=False, lifts=()):
        self.lifts = lifts
        self.dimension = dimension
        self.columns = columns
        self.terms = terms
        self.zero = (lambda: GaussianMatrix.zero(dimension, columns)) if exact else (lambda: acb_mat(dimension, columns))
        self.history = [deque(maxlen=len(p)-1) for p, _ in terms]
        self.log_count = 1

    def push(self, coefficients):
        self.log_count = max(self.log_count, len(coefficients))
        for (p, residue), history in zip(self.terms, self.history):
            current = []
            for ell in range(self.log_count):
                # 在 V 的行空间内推进；缺失的 log 项也必须按该字母自身的宽度补零。
                if ell < len(coefficients):
                    value = residue * coefficients[ell]
                else:
                    value = acb_mat(residue.nrows(), self.columns) if self.lifts else self.zero()
                for j in range(1, len(history)+1):
                    if self.lifts and p[j].is_zero():
                        continue
                    if ell < len(history[-j]):
                        value -= history[-j][ell] * p[j]
                current.append(value / p[0])
            history.append(current)

    def right(self):
        if self.lifts:
            return self._sparse_right()
        result = [self.zero() for _ in range(self.log_count)]
        for (p, _), history in zip(self.terms, self.history):
            for j in range(1, len(history)+1):
                for ell, value in enumerate(history[-j]):
                    result[ell] += value * (j * p[j])
        return result

    def _sparse_right(self):
        # 仅更新有贡献的行，保留逐字母、逐幂的加法次序。
        n = self.dimension
        zero = [acb(0)] * self.columns
        result = [[zero] * n for _ in range(self.log_count)]
        for (p, _), history, lift in zip(self.terms, self.history, self.lifts):
            rows = lift or range(1, n + 1)
            for j in range(1, len(history) + 1):
                if p[j].is_zero():
                    continue
                for ell, value in enumerate(history[-j]):
                    terms = (value * (j * p[j])).table()
                    target = result[ell]
                    for i, index in enumerate(rows):
                        if index:
                            target[i] = list(map(add if index > 0 else sub, target[i], terms[abs(index) - 1]))
        return [acb_mat(rows) for rows in result]


@dataclass(frozen=True)
class PolynomialLetterSystem:
    """A(x)=sum R p'/p；奇点清单继续由原有理系统负责认证。"""
    recurrence_method = 'polynomial_letter_recurrence'
    terms: tuple
    dimension: int
    poles: tuple = ()
    name: str = 'polynomial-letter-system'

    @property
    def singularities(self):
        return self.poles

    def nearest_singularity_distance(self, point):
        return min((abs(point-p) for p in self.poles), key=lambda x: float(x.mid()))

    def evaluate(self, point):
        result = acb_mat(self.dimension, self.dimension)
        for polynomial, residue in self.terms:
            p = [v.to_acb() for v in polynomial]
            value, derivative = p[-1], acb(0)
            for coefficient in reversed(p[:-1]):
                derivative = derivative * point + value
                value = value * point + coefficient
            if value.is_zero() and point.is_exact():
                singular, local = self.local_exact((point.real.fmpq(), point.imag.fmpq()))
                if not singular.is_zero:
                    raise ValueError('connection is singular at evaluation point')
                return sum((r.to_acb()*(p[1]/p[0]).to_acb() for p,r in local),
                           acb_mat(self.dimension,self.dimension))
            result += residue.to_acb() * (derivative/value)
        return result

    def local_exact(self, center):
        center = gaussian_rational(center)
        residue = GaussianMatrix.zero(self.dimension, self.dimension)
        terms = []
        for polynomial, matrix in self.terms:
            shifted = shift_polynomial(polynomial, center)
            power = 0
            while shifted[power].is_zero:
                power += 1
            residue += matrix * power
            if len(shifted)-power > 1:
                terms.append((shifted[power:], matrix))
        return residue, tuple(terms)

    def regular_singular_system_at(self, point, order, allow_ordinary=False):
        from .frobenius import RegularSingularSystem
        residue, terms = self.local_exact(point)
        if residue.is_zero and not allow_ordinary:
            raise ValueError('polynomial connection is ordinary at requested singular point')
        return RegularSingularSystem(residue.to_records(), (), name=f'{self.name}-at-{point}', polynomial_letters=terms)

    def solution_taylor_coefficients(self, center, order, initial_vector):
        if order <= 0 or initial_vector.nrows() != self.dimension:
            raise ValueError('invalid polynomial-letter Taylor order or vector dimension')
        terms = []
        cancelled = GaussianMatrix.zero(self.dimension, self.dimension)
        for polynomial, residue in self.terms:
            p = shift_polynomial(tuple(v.to_acb() for v in polynomial), center)
            power = 0
            while p[power].is_zero():
                power += 1
            if power:
                cancelled += residue * power
            p = p[power:]
            if p[0].contains(0):
                raise ValueError('ordinary center intersects a letter zero')
            if len(p) > 1:
                terms.append((p, residue.to_acb()))
        if not cancelled.is_zero:
            raise ValueError('ordinary center has a nonzero connection residue')
        states = LetterHistory(terms, self.dimension, initial_vector.ncols())
        coefficients = [acb_mat(initial_vector)]
        for n in range(order):
            states.push([coefficients[-1]])
            coefficients.append(states.right()[0] / (n+1))
        return coefficients


def recurrence_history(system, columns, exact=False):
    """空返回值保留一般有理输入原求解器，letter 输入直接构造辅助态。"""
    factory = getattr(system, 'history_factory', None)
    if factory is not None:
        return factory(columns, exact)
    terms = getattr(system, 'polynomial_letters', ())
    if not terms:
        return None
    if exact:
        return LetterHistory(terms, system.dimension, columns, exact=True)

    # 先比较精确行，再转 Acb；部分字母不压缩时也要保留其映射位置。
    compress = system.dimension >= 8 and columns > 1
    numeric, lifts = [], []
    for polynomial, residue in terms:
        matrix, lift = _row_projection(residue) if compress else (residue.to_acb(), None)
        numeric.append((tuple(v.to_acb() for v in polynomial), matrix))
        lifts.append(lift)
    return LetterHistory(tuple(numeric), system.dimension, columns, lifts=tuple(lifts) if any(lifts) else ())
