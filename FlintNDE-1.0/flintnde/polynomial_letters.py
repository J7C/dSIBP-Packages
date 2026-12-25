"""保留精确留数的多项式 dlog 系统与有限宽度辅助状态。"""
from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from math import comb
from flint import acb, acb_mat
from .exact_gaussian import GaussianMatrix


def shift_polynomial(coefficients, center):
    """平移标量多项式；精确中心保留 Q(i)，普通数值中心使用 Acb。"""
    return tuple(sum((coefficients[k] * center ** (k-j) * comb(k, j)
                      for k in range(j, len(coefficients))), center * 0)
                 for j in range(len(coefficients)))


class LetterHistory:
    """逐阶保存至多 deg(p) 组 log 系数，辅助态不增加积分常数。"""
    def __init__(self, terms, dimension, columns, exact=False):
        self.terms = terms
        self.zero = (lambda: GaussianMatrix.zero(dimension, columns)) if exact else (lambda: acb_mat(dimension, columns))
        self.history = [deque(maxlen=len(p)-1) for p, _ in terms]
        self.log_count = 1

    def push(self, coefficients):
        self.log_count = max(self.log_count, len(coefficients))
        for (p, residue), history in zip(self.terms, self.history):
            current = []
            for ell in range(self.log_count):
                value = residue * coefficients[ell] if ell < len(coefficients) else self.zero()
                for j in range(1, len(history)+1):
                    if ell < len(history[-j]):
                        value -= history[-j][ell] * p[j]
                current.append(value / p[0])
            history.append(current)

    def right(self):
        result = [self.zero() for _ in range(self.log_count)]
        for (p, _), history in zip(self.terms, self.history):
            for j in range(1, len(history)+1):
                for ell, value in enumerate(history[-j]):
                    result[ell] += value * (j * p[j])
        return result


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
        return min((abs(point-p) for p in self.poles), key=lambda x: x.lower())

    def solution_taylor_coefficients(self, center, order, initial_vector):
        """局部平移后，按各分母次数保留辅助态。"""
        if order <= 0 or initial_vector.nrows() != self.dimension or initial_vector.ncols() < 1:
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
    terms = getattr(system, 'polynomial_letters', ())
    if not terms:
        return None
    if not exact:
        terms = tuple((tuple(v.to_acb() for v in p), r.to_acb()) for p, r in terms)
    return LetterHistory(terms, system.dimension, columns, exact)
