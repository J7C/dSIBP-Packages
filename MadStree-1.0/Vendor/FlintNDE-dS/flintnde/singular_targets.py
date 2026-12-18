"""用户点命中有限奇点时的局部解判定与可序列化输出。"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Any

from flint import acb, acb_mat, arb

from .core import precision_scaled_tolerance, retained_serialization_digits, vector_norm_inf
from .exact_gaussian import GaussianRational, gaussian_rational
from .frobenius import build_exact_power_log_series
from .fuchsian import attempt_fuchsian_reduction
from .local_solutions import LocalSolutionBasis, build_local_solution_basis
from .singularities import RationalMatrixSystem


@dataclass(frozen=True)
class MatchedSeries:
    """保留合并前每列的指标根、匹配常数及首阶和极限相关的原基贡献。"""

    root: GaussianRational | acb
    constant: acb
    coefficients: dict[tuple[int, int], acb_mat]


@dataclass(frozen=True)
class SingularTargetResult:
    """保存奇点目标的分量值、分类和局部诊断。"""

    values: tuple[acb | str, ...]
    component_classifications: tuple[str, ...]
    classification: str
    report: dict[str, Any]
    terms: _Terms = field(repr=False, compare=False)
    match_log: acb = field(repr=False, compare=False)
    match_norm: arb = field(repr=False, compare=False)
    tolerance: arb = field(repr=False, compare=False)
    series: tuple[MatchedSeries, ...] = field(default=(), repr=False, compare=False)

    def resolve_cancellations(self, reference: SingularTargetResult) -> tuple[SingularTargetResult, SingularTargetResult]:
        """仅对同一匹配点、同一分支的两阶发散项作数值判零，不改变输运向量。"""
        scale = reference.match_norm
        if (reference.report["localBasisOrder"] <= self.report["localBasisOrder"]
                or self.report["target"] != reference.report["target"]
                or not self.match_log.overlaps(reference.match_log)
                or not scale.is_finite() or not scale > 0):
            return self, reference
        threshold = self.tolerance ** (arb(9) / 10)
        zeros = []
        for key, column in self.terms.items():
            power, degree = key
            if power.real >= 0 and not degree:
                continue
            weight = abs((power.to_acb() * self.match_log).exp() * self.match_log ** degree)
            if not weight.is_finite() or not weight > 0:
                continue
            other = reference.terms.get(key)
            if other is None:
                continue
            for row in range(column.nrows()):
                a, b = abs(column[row, 0]), abs(other[row, 0])
                if not (a.is_finite() and b.is_finite() and a > 0 and 10 * b <= a):
                    continue
                contribution = a * weight / scale
                if contribution <= threshold:
                    zeros.append((key, row, contribution.upper().str(10), (b / a).upper().str(10)))
        if not zeros:
            return self, reference

        def filtered(result):
            terms = {key: acb_mat(column) for key, column in result.terms.items()}
            evidence = []
            for key, row, contribution, ratio in zeros:
                if key in terms:
                    terms[key][row, 0] = 0
                evidence.append([row, str(key[0]), key[1], contribution, ratio])
            report = {**result.report, "refinementZeroTerms": evidence,
                      "relativeContributionThreshold": threshold.str(10)}
            filtered_result = _classify(terms, len(result.values), result.tolerance, result.match_log,
                                        result.match_norm, report)
            return replace(filtered_result, series=result.series)

        return filtered(self), filtered(reference)

    def checked_against(self, reference: SingularTargetResult) -> SingularTargetResult:
        """两阶之差已覆盖发散项本身时，不能由截断残差断言发散。"""
        unstable = set()
        for key in self.terms.keys() | reference.terms.keys():
            if key[0].is_zero and key[1] == 0:
                continue
            for row, value in enumerate(self.values):
                if value not in ("Infinity", "Oscillatory"):
                    continue
                a = self.terms[key][row, 0] if key in self.terms else acb(0)
                b = reference.terms[key][row, 0] if key in reference.terms else acb(0)
                if a.contains(0) and b.contains(0):
                    continue
                if not abs(a - b) < abs(b):
                    unstable.add(row)
        if not unstable:
            return self
        classes = tuple("indeterminate" if i in unstable else c
                        for i, c in enumerate(self.component_classifications))
        values = tuple("Indeterminate" if i in unstable else v for i, v in enumerate(self.values))
        report = {**self.report, "classification": "indeterminate",
                  "componentClassifications": list(classes), "unstableCoefficientRows": sorted(unstable)}
        return replace(self, values=values, component_classifications=classes,
                       classification="indeterminate", report=report)


@dataclass(frozen=True)
class SingularTargetMatchPlan:
    """保存末端奇点的普通匹配点和局部收敛域证据。"""

    match_point: acb
    inserted: bool
    convergence_radius: arb | None
    report: dict[str, Any]


def plan_singular_target_match(
    system: RationalMatrixSystem,
    initial_point: Any,
    target_point: Any,
    *,
    radius_fraction: Any = "1/4",
) -> SingularTargetMatchPlan:
    """按目标奇点的局部收敛圆选择末端求值的普通匹配点。

    若当前普通点已落在保守半径内则直接复用；否则沿当前点到目标奇点的来向，
    在目标奇点收敛圆的 ``radius_fraction`` 处插入隐藏普通点。函数只规划点，
    不执行输运；调用方必须先把主链和参考链分别输运到同一个匹配点。
    """

    fraction = arb(radius_fraction)
    if not arb(0) < fraction < arb(1):
        raise ValueError("radius_fraction must lie strictly between zero and one")
    pole = target_point.to_acb() if hasattr(target_point, "to_acb") else acb(target_point)
    start = initial_point.to_acb() if hasattr(initial_point, "to_acb") else acb(initial_point)
    start_distance = abs(start - pole)
    if start_distance.contains(0):
        raise ValueError("initial_point must be ordinary and distinct from target_point")
    inventory = system.singularity_inventory()
    matching_records = [
        record
        for record in inventory.finite
        if record.location is not None and abs(record.location - pole).contains(0)
    ]
    if len(matching_records) != 1:
        raise ValueError("target_point must match exactly one finite system singularity")
    other_distances = [
        abs(record.location - pole)
        for record in inventory.finite
        if record.location is not None and not abs(record.location - pole).contains(0)
    ]
    convergence_radius = min(other_distances) if other_distances else None
    allowed_distance = (
        None if convergence_radius is None else convergence_radius * fraction
    )
    inserted = allowed_distance is not None and not start_distance < allowed_distance
    if inserted:
        direction = (start - pole) / start_distance
        match_point = acb(pole + direction * acb(allowed_distance))
    else:
        match_point = acb(start)
    match_distance = abs(match_point - pole)
    if convergence_radius is not None and not match_distance < convergence_radius:
        raise RuntimeError("planned singular-target match point lies outside its convergence disk")
    return SingularTargetMatchPlan(
        match_point,
        inserted,
        convergence_radius,
        {
            "target": pole.str(retained_serialization_digits()),
            "sourcePoint": start.str(retained_serialization_digits()),
            "matchPoint": match_point.str(retained_serialization_digits()),
            "matchPointInserted": inserted,
            "convergenceRadius": (
                None if convergence_radius is None else convergence_radius.str(retained_serialization_digits())
            ),
            "matchDistance": match_distance.str(retained_serialization_digits()),
            "radiusFraction": fraction.str(retained_serialization_digits()),
            "planningBasis": "target singularity nearest-other-singularity distance",
        },
    )


_Terms = dict[tuple[GaussianRational, int], acb_mat]


def _matched_terms(system: RationalMatrixSystem, basis: LocalSolutionBasis,
                   constants: acb_mat, order: int) -> tuple[_Terms, tuple[MatchedSeries, ...]]:
    """极限只用实部非正项；另存各列首阶，避免正幂分支从匹配记录中消失。"""
    if basis.method not in ("regular_singular_power_log", "fuchsian_reduced_power_log"):
        raise ValueError("singular limit requires a power-log basis in the original variables")
    center = gaussian_rational(basis.manifest["center_exact"])
    if basis.method == "regular_singular_power_log":
        gauges = {0: None}
    else:
        reduction = attempt_fuchsian_reduction(system, center)
        system = reduction.transformed_system
        gauges = reduction.transformation.laurent_coefficients_exact()
    manifest = basis.manifest["frobenius"]
    minimum = min(gaussian_rational(r).real for r in manifest["roots_exact"]) + min(gauges)
    required = max(0, int((-minimum).floor()))
    if required > order:
        raise ValueError(f"singular limit requires at least order {required} in the original basis")
    depth = max(1, required)
    local = system.regular_singular_system_at(center, depth, allow_ordinary=True)
    series = build_exact_power_log_series(local, manifest, depth)
    terms: _Terms = {}
    columns = []
    for col, (root, degrees) in enumerate(zip(series.roots, series.coefficients, strict=True)):
        entries = {}
        columns.append(MatchedSeries(root, constants[col, 0], entries))
        for n, logs in enumerate(degrees):
            for shift, matrix in gauges.items():
                power = root + n + shift
                if power.real > 0 and (n or matrix is not None):
                    continue
                for k, vector in enumerate(logs):
                    coefficient = vector if matrix is None else matrix * vector
                    if coefficient.is_zero:
                        continue
                    contribution = coefficient.to_acb() * constants[col, 0]
                    index = n + shift, k
                    entries[index] = entries[index] + contribution if index in entries else contribution
                    if power.real <= 0:
                        key = power, k
                        if key not in terms:
                            terms[key] = acb_mat(system.dimension, 1)
                        terms[key] += contribution
    return terms, tuple(columns)


def jump_limit_terms(exponents: list[acb], series: list[list[acb_mat]],
                     constants: acb_mat, gate: arb) -> tuple[_Terms, tuple[MatchedSeries, ...]]:
    """数值折跃只接受无 log 的已分离谱；临界幂不能按近似相等合并。"""
    terms: _Terms = {}
    columns = []
    for col, (root, coefficients) in enumerate(zip(exponents, series, strict=True)):
        entries = {}
        columns.append(MatchedSeries(root, constants[col, 0], entries))
        if not root.real + len(coefficients) > 0:
            raise ValueError("insufficient singularity-jump order for the limit")
        for n, coefficient in enumerate(coefficients):
            shifted = root + n
            if not shifted.real.is_zero() and not abs(shifted.real) > gate:
                raise ValueError("uncertain real part of a singular exponent; use the exact route")
            if n == 0 or not shifted.real > 0:
                entries[n, 0] = coefficient * constants[col, 0]
            if shifted.real > 0:
                break
            if not shifted.imag.is_zero() and not abs(shifted.imag) > gate:
                raise ValueError("uncertain imaginary part of a singular exponent; use the exact route")
            key = GaussianRational(shifted.real.mid().fmpq(), shifted.imag.mid().fmpq()), 0
            if key not in terms:
                terms[key] = acb_mat(constants.nrows(), 1)
            terms[key] += entries[n, 0]
    return terms, tuple(columns)


def singular_value_difference(primary, reference) -> arb | None:
    """非有限值没有相对误差；区间重叠时取逐分量上界而不是按中点排序。"""
    difference = arb(0)
    for left, right in zip(primary, reference, strict=True):
        if isinstance(left, str) or isinstance(right, str):
            return None
        if not left.is_finite() or not right.is_finite():
            return None
        delta = abs(left - right) / arb(1).max(abs(right))
        difference = difference.max(delta.upper())
    return difference


def classify_singular_terms(
    terms: _Terms,
    vectors: list[acb_mat],
    *,
    target_point: Any,
    match_log: acb,
    match_vector: acb_mat,
    local_basis_method: str,
    local_basis_order: int,
    sample_exponents: tuple[int, ...],
    target_relative_error: Any,
    sample_scale: arb | None = None,
    convergence_radius: arb | None = None,
) -> SingularTargetResult:
    """在合并同幂同 log 项后逐分量取极限；样本只用于诊断。"""

    if not vectors:
        raise ValueError("singular target classification needs at least one sample vector")
    dimension = vectors[0].nrows()
    if any(vector.nrows() != dimension or vector.ncols() != 1 for vector in vectors):
        raise ValueError("singular target sample vectors must share one column-vector shape")
    tolerance = arb(target_relative_error)
    if not tolerance.is_finite() or not tolerance > 0:
        raise ValueError("target_relative_error must be finite and positive")
    report = {
        "target": str(target_point),
        "limitMethod": "matched_power_log_coefficients",
        "sampleExponents": list(sample_exponents),
        "sampleScale": None if sample_scale is None else sample_scale.str(retained_serialization_digits()),
        "convergenceRadius": None if convergence_radius is None else convergence_radius.str(retained_serialization_digits()),
        "sampleMagnitudes": [[float(abs(v[i, 0]).mid()) for v in vectors] for i in range(dimension)],
        "localBasisMethod": local_basis_method,
        "localBasisOrder": local_basis_order,
        "targetRelativeError": str(target_relative_error),
    }
    return _classify(terms, dimension, tolerance, match_log, vector_norm_inf(match_vector), report)


def _classify(terms, dimension, tolerance, match_log, match_norm, report):
    """相消前后按剩余全部项重新分类，保留同一行的其它发散项。"""
    component_classes: list[str] = []
    values: list[acb | str] = []
    numerical_zeros = []
    constant = terms.get((GaussianRational(), 0), acb_mat(dimension, 1))
    priority = ("removable_singularity", "oscillatory", "log_divergent_singularity",
                "true_pole", "indeterminate")
    for row in range(dimension):
        limit = constant[row, 0]
        rank = 0 if limit.is_finite() else 4
        for (power, log_degree), column in terms.items():
            if power.is_zero and not log_degree:
                continue
            value = column[row, 0]
            if value.is_zero():
                continue
            if not value.is_finite():
                rank = 4
            elif value.contains(0):
                # 含零小球是数值相消证据，不是符号恒等式；宽球不得认证。
                if abs(value).upper() < tolerance * arb(1).max(abs(limit)):
                    numerical_zeros.append([row, str(power), log_degree, abs(value).upper().str(8)])
                else:
                    rank = 4
            elif power.real < 0:
                rank = max(rank, 3)
            elif log_degree:
                rank = max(rank, 2)
            else:
                rank = max(rank, 1)
        component_classes.append(priority[rank])
        values.append((limit, "Oscillatory", "Infinity", "Infinity", "Indeterminate")[rank])
    overall = max(component_classes, key=priority.index)
    return SingularTargetResult(
        tuple(values), tuple(component_classes), overall,
        {**report, "classification": overall, "componentClassifications": component_classes,
         "numericalZeroTerms": numerical_zeros, "finiteLimit": all(not isinstance(v, str) for v in values)},
        terms, match_log, match_norm, tolerance,
    )


def evaluate_singular_target(
    system: RationalMatrixSystem,
    initial_point: Any,
    initial_vector: acb_mat,
    target_point: Any,
    *,
    order: int = 48,
    target_relative_error: Any = None,
    sample_exponents: tuple[int, ...] = (8, 12, 16, 20, 24),
) -> SingularTargetResult:
    """在 exact 有限奇点处沿局部幂对数解求值，不把 pole 当普通数值点。

    同一局部支上的普通点确定匹配常数；有限分量取零次无 log 项，采样不参与判定。
    """

    if initial_vector.ncols() != 1 or initial_vector.nrows() != system.dimension:
        raise ValueError("initial_vector dimension does not match the system")
    if target_relative_error is None:
        target_relative_error = precision_scaled_tolerance(25)
    pole = target_point.to_acb() if hasattr(target_point, "to_acb") else acb(target_point)
    start = initial_point.to_acb() if hasattr(initial_point, "to_acb") else acb(initial_point)
    if abs(start - pole).contains(0):
        raise ValueError("initial_point must be ordinary and distinct from target_point")
    inventory = system.singularity_inventory()
    other_distances = [
        abs(record.location - pole)
        for record in inventory.finite
        if record.location is not None and not abs(record.location - pole).contains(0)
    ]
    convergence_radius = min(other_distances) if other_distances else None
    start_distance = abs(start - pole)
    if convergence_radius is not None and not start_distance < convergence_radius:
        raise ValueError(
            "initial_point lies outside the singular local convergence disk; "
            "transport to an ordinary match point inside the disk first"
        )
    basis = build_local_solution_basis(system, target_point, order)
    constants = basis.evaluate(start - pole).solve(initial_vector)
    direction = (start - pole) / abs(start - pole)
    sample_scale = start_distance / arb(2)
    if convergence_radius is not None:
        sample_scale = min(sample_scale, convergence_radius / arb(4))
    samples = [
        direction * acb(sample_scale) * acb(10) ** (-exponent)
        for exponent in sample_exponents
    ]
    vectors = [basis.evaluate(local) * constants for local in samples]
    terms, columns = _matched_terms(system, basis, constants, order)
    result = classify_singular_terms(
        terms,
        vectors,
        target_point=target_point,
        match_log=(start - pole).log(),
        match_vector=initial_vector,
        local_basis_method=basis.method,
        local_basis_order=order,
        sample_exponents=sample_exponents,
        target_relative_error=target_relative_error,
        sample_scale=sample_scale,
        convergence_radius=convergence_radius,
    )
    return replace(result, series=columns)
