# 普通点有理连接：按已证因子隔离极点，压缩矩阵作用；所有回乘残差随辅助态传播。
from collections import deque
from math import comb, isfinite
from typing import NamedTuple

from flint import acb, acb_mat, acb_poly, arb, arb_mat, ctx

from .exact_gaussian import GaussianPolynomial

_BOUND_BITS = 80


class _Projection(NamedTuple):
    """同精度各段共享因子和原矩阵；各段的辅助态和误差历史必须独立。"""

    left: acb_mat
    right: acb_mat
    spans: list[tuple[acb | None, int, tuple[int, ...]]]
    keys: tuple[tuple[acb | None, int], ...]
    raw: acb_mat
    magnitudes: arb_mat
    cost_ratio: float | None


# 已知整除时用实多项式除法；余项非零时不能把共轭因子当成原因子。
def _quotient(p, q):
    if p.degree < q.degree:
        return None
    if not q.imag:
        a, r = divmod(p.real, q.real)
        b, s = divmod(p.imag, q.real)
    else:
        norm = q.real**2 + q.imag**2
        a, r = divmod(p.real * q.real + p.imag * q.imag, norm)
        b, s = divmod(p.imag * q.real - p.real * q.imag, norm)
    return None if r or s else GaussianPolynomial(a, b)


# 先剥离已证因子；只对剩余非实部分的范数分解一次，各原分母分别回乘验算。
def _split(denominator, known):
    gp = GaussianPolynomial
    remaining = denominator
    factors = []
    for part in known.values():
        while remaining.degree >= part.degree:
            quotient = _quotient(remaining, part)
            if quotient is None:
                break
            factors.append(part)
            remaining = quotient
    if remaining.degree:
        common = remaining.real.gcd(remaining.imag)
        for f, count in common.factor()[1]:
            part = gp.from_real_poly(f).monic()
            if part.degree == 2:
                try:
                    pieces = [gp.from_coefficients([-z, 1]) for z in part._linear_roots()]
                except ValueError:
                    pieces = [part]
            else:
                pieces = [part]
            factors.extend(pieces * count)
        rest = gp(remaining.real // common, remaining.imag // common)
        if rest.degree:
            for f, count in (rest.real**2 + rest.imag**2).factor()[1]:
                part = gp(rest.real % f, rest.imag % f).gcd(gp.from_real_poly(f))
                if 2 * part.degree != f.degree():
                    raise ArithmeticError('incomplete Gaussian factorization')
                factors.extend([part] * count)
    counts = {}
    for part in factors:
        key = part.records()
        known.setdefault(key, part)
        counts[key] = counts.get(key, 0) + 1
    product = gp.from_coefficients([1])
    for part in factors:
        product *= part
    if product != denominator:
        raise ArithmeticError('exact denominator reconstruction failed')
    return [(known[key], power) for key, power in counts.items()]


# 只为稠密候选展开原分母链，不改变原路径的因子顺序。
def split_groups(groups):
    known, factors, records = {}, {}, []
    for i, terms, chain in groups:
        key = id(chain)
        if key not in factors:
            den = GaussianPolynomial.from_coefficients([1])
            for part in chain:
                den *= part
            factors[key] = den, _split(den, known)
        records.append((i, terms, key))
    return records, factors


# 双精度只提名交叉子矩阵，不据此判零或认定精确秩。
def _pivots(matrix, limit):
    rows = [[complex(x) for x in row] for row in matrix.tolist()]
    selected, columns = [], []
    for k in range(limit + 1):
        size, i = max((max(map(abs, row)), i) for i, row in enumerate(rows))
        if not isfinite(size):
            return None
        if not k:
            threshold = size * 1e-12
        if size <= threshold:
            return (selected, columns) if k else None
        if k == limit:
            return None
        j = max(range(len(rows[i])), key=lambda j: abs(rows[i][j]))
        selected.append(i)
        columns.append(j)
        basis = [v / rows[i][j] for v in rows[i]]
        for m, row in enumerate(rows):
            w = row[j]
            if w:
                rows[m] = [x - w * y for x, y in zip(row, basis)]


# 每行残差的复模上界乘一个独立单位方盒行，逐元包含 R-LB；不依赖秩猜测正确。
def _factor(blocks, n):
    rows = [row for _, mat in blocks for row in mat.tolist()]
    full = acb_mat(rows)
    pivots = _pivots(full, n // 3)
    if not pivots:
        return None
    chosen, columns = pivots
    cross = acb_mat([[rows[i][j] for j in columns] for i in chosen])
    try:
        right = cross.solve(acb_mat([rows[i] for i in chosen]))
    except ZeroDivisionError:
        return None
    # 可选任意点因子；误差盒必须以原始留数球减去实际使用的点因子乘积。
    right = right.mid()
    left = acb_mat([[row[j] for j in columns] for row in rows]).mid()
    residual = full - left * right
    if not all(z.is_finite() for z in residual.entries()):
        return None
    if any(not z.is_zero() for z in residual.entries()):
        bounds = [max(abs(z).upper() for z in row) for row in residual.tolist()]
        if max(bounds) > max(abs(z) for z in full.entries()) * arb(2)**(-ctx.prec // 2):
            return None
        unit = arb(0, 1)
        right = acb_mat(right.tolist() + [[acb(unit, unit)] * n])
        left = acb_mat([row + [v] for row, v in zip(left.tolist(), bounds)])
    data = left.tolist()
    return right, [(power, acb_mat(data[i * n:(i + 1) * n])) for i, (power, _) in enumerate(blocks)]


# 同极点只在联合状态更便宜时共享右因子；未压缩块直接取 Y，不额外乘单位阵。
def _channels(pole, blocks, n):
    singles = []
    for power, mat in blocks:
        item = _factor([(power, mat)], n)
        singles.append(item or (None, [(power, mat)]))
    def cost(item):
        b, outputs = item
        width = n if b is None else b.nrows()
        return width * (n * (len(outputs) + int(b is not None)) + outputs[-1][0])
    if pole is not None and len(blocks) > 1:
        joint = _factor(blocks, n)
        if joint and cost(joint) < sum(map(cost, singles)):
            singles = [joint]
    return [(pole, b, out) for b, out in singles]


# 逐个精确平方自由块隔离全部根；跨分母相同根须由精确因子标识，不按近似距离合并。
def _roots(factor):
    if factor.degree == 1:
        return [(-factor.coefficient(0)).to_acb()]
    poly = acb_poly([q.to_acb() for q in factor.coefficients()])
    roots = poly.roots(tol=arb(2)**(32 - ctx.prec), maxprec=2 * ctx.prec)
    if len(roots) != factor.degree or any(not z.is_finite() or not poly(z).contains(0) for z in roots):
        raise ValueError('unresolved roots')
    return roots


# D(p+t)=t^m H(t)，求 1/H 的前 m 项；每个分母只算一次。
def _weights(den, pole, count):
    local = den(acb_poly([pole, 1]))
    if local[count].contains(0) or not all(local[k].contains(0) for k in range(count)):
        raise ValueError('unresolved pole multiplicity')
    inv = [acb(1) / local[count]]
    for i in range(1, count):
        inv.append(-inv[0] * sum(local[count + j] * inv[i - j] for j in range(1, i + 1)))
    return inv


# 用精确共轭分母计算多项式商；真分式部分的 Laurent 系数直接从分子 Taylor jet 求出。
def _blocks(groups, factors, n):
    roots = {}
    matrices = {}
    polynomial = {}
    parts = {}
    for i, terms, key in groups:
        if key not in parts:
            denominator, powers = factors[key]
            den = acb_poly([q.to_acb() for q in denominator.coefficients()])
            slots = []
            for factor, count in powers:
                name = factor.records()
                if name not in roots:
                    roots[name] = _roots(factor)
                for k, p in enumerate(roots[name]):
                    table = matrices.setdefault((name, k), {})
                    for j in range(1, count + 1):
                        if j not in table:
                            table[j] = acb_mat(n, n)
                    slots.append((p, _weights(den, p, count), table))
            a, b = denominator.real, denominator.imag
            parts[key] = slots, a, b, a * a + b * b, denominator.degree
        slots, a, b, norm, d = parts[key]
        for j, num in terms:
            if num.degree >= d:
                re = (num.real * a + num.imag * b) // norm
                im = (num.imag * a - num.real * b) // norm
                for power in range(max(re.degree(), im.degree()) + 1):
                    if power not in polynomial:
                        polynomial[power] = acb_mat(n, n)
                    polynomial[power][i, j] = acb(re[power], im[power])
            if not slots:
                continue
            source = acb_poly(num.real) + acb_poly(num.imag) * acb(0, 1)
            for p, inv, table in slots:
                m = len(inv)
                if m == 1:
                    table[1][i, j] = source(p) * inv[0]
                else:
                    local = source(acb_poly([p, 1]))
                    for k in range(m):
                        table[m - k][i, j] = sum(local[k - l] * inv[l] for l in range(k + 1))
    yield None, polynomial
    for (name, k), table in matrices.items():
        yield roots[name][k], table


# 避免近碰撞和远极点多项式相消；计划只对应当前精度，不含任何中心相关状态。
# 低秩与原链的乘法次数比只作诊断，是否使用投影由调用方的 use_projection 决定。
def compile_projection(groups, factors, n):
    channels = []
    original_blocks = []
    poles = []
    try:
        for pole, table in _blocks(groups, factors, n):
            if pole is not None:
                if any(
                    not (pole - q).abs_lower() > (1 + pole.abs_upper() + q.abs_upper()) * arb(2)**-32
                    for q in poles
                ):
                    return None
                if not pole.abs_upper() <= 2**20:
                    return None
                poles.append(pole)
            blocks = [
                (k, m) for k, m in sorted(table.items()) if any(not z.is_zero() for z in m.entries())
            ]
            if blocks:
                original_blocks.extend((pole, k, m) for k, m in blocks)
                channels.extend(_channels(pole, blocks, n))
    except (ValueError, ZeroDivisionError, OverflowError):
        return None
    if not any(b is not None for _, b, _ in channels):
        return None
    right = acb_mat([row for _, b, _ in channels if b is not None for row in b.tolist()])
    left = acb_mat([
        row for _, _, out in channels for _, block in out for row in block.transpose().tolist()
    ]).transpose()
    original = sum(
        sum(num.degree + 1 for _, num in terms) + sum(f.degree * m for f, m in factors[key][1])
        for _, terms, key in groups
    )
    cost_ratio = n * (right.nrows() + left.ncols()) / original if original else None
    spans = [(p, 0 if b is None else b.nrows(), tuple(k for k, _ in out)) for p, b, out in channels]
    # 误差传播只需要外包；保留未分解的原矩阵，先消去不同极点间的相消再取模。
    with ctx.workprec(_BOUND_BITS):
        raw = acb_mat([m.entries() for _, _, m in original_blocks]) * acb(1)
        magnitudes = arb_mat(raw.nrows(), raw.ncols(), [z.abs_upper() for z in raw.entries()])
    keys = tuple((pole, power) for pole, power, _ in original_blocks)
    return _Projection(left, right, spans, keys, raw, magnitudes, cost_ratio)


# |A_j| <= C binom(j-2+m-1,m-1) rho^(j-2) (j>=2)，前两阶直接合并取模。
def _majorant(plan, center, n):
    keys, raw, magnitudes = plan.keys, plan.raw, plan.magnitudes
    distances = [center - p for p, _ in keys if p is not None]
    if any(d.contains(0) or not d.is_finite() for d in distances):
        return None
    rho = max(((1 / d).abs_upper() for d in distances), default=arb(1))
    depth = max((k for p, k in keys if p is not None), default=1)
    w0, w1, tail = [], [], []
    for p, k in keys:
        if p is None:
            w0.append(center**k)
            w1.append(k * center**(k - 1) if k else acb(0))
            tail.append(sum(
                comb(k, j) * center.abs_upper()**(k - j) / rho**(j - 2)
                for j in range(2, k + 1)
            ))
        else:
            inv = acb(1) / (center - p)
            w0.append(inv**k)
            w1.append(-k * inv**(k + 1))
            tail.append(comb(k + 1, 2) * inv.abs_upper()**(k + 2))
    moments = acb_mat([w0, w1]) * raw
    a, b = [arb_mat(n, n, [z.abs_upper() for z in row]) for row in moments.tolist()]
    c = arb_mat(n, n, (arb_mat([tail]) * magnitudes).entries())
    return a, b, c, rho, depth


# 只反馈试解 P；局部球包含 [AP]_j/(j+1)-P_{j+1}，另由 E'=AE+AP-P' 包住所有累积偏差。
def projected_coefficients(plan, center, order, initial):
    left, right, spans = plan.left, plan.right, plan.spans
    n = initial.nrows()
    with ctx.workprec(_BOUND_BITS):
        bounds = _majorant(plan, center, n)
        if bounds is None:
            return None
        a, b, c, rho, depth = bounds
        error = arb_mat(n, initial.ncols(), [z.rad() for z in initial.entries()])
        lag = arb_mat(n, initial.ncols())
        memory = [lag] * depth
    width = initial.ncols()
    actions = []
    offset = 0
    for pole, rank, powers in spans:
        stop = offset + rank * width
        power = powers[-1]
        if pole is None:
            weights = [comb(power, j) * center**(power - j) for j in range(power + 1)]
            actions.append((offset, stop, None, weights, deque(maxlen=power + 1)))
        else:
            delta = center - pole
            if delta.contains(0) or not delta.is_finite():
                return None
            states = [[acb(0)] * ((rank or initial.nrows()) * width) for _ in range(power)]
            actions.append((offset, stop, acb(1) / delta, set(powers), states))
        offset = stop
    solution = [acb_mat(initial)]
    trial = initial.mid()
    for degree in range(order):
        raw = (right * trial).entries()
        direct = trial.entries()
        values = []
        for start, stop, inverse, weights, history in actions:
            current = raw[start:stop] if start != stop else direct
            if inverse is None:
                history.appendleft(current)
                values.extend(
                    sum(x * w for x, w in zip(column, weights)) for column in zip(*history)
                )
            else:
                for j, previous in enumerate(history):
                    current = [(x - y) * inverse for x, y in zip(current, previous)]
                    history[j] = current
                    if j + 1 in weights:
                        values.extend(current)
        local = (left * acb_mat(left.ncols(), width, values)) / (degree + 1)
        trial = local.mid()
        with ctx.workprec(_BOUND_BITS):
            defect = arb_mat(n, width, [z.rad() for z in local.entries()])
            propagated = (a * error + b * lag + c * memory[-1]) / (degree + 1)
            source = lag
            for j in range(depth):
                source = memory[j] = source + memory[j] * rho
            lag, error = error, defect + propagated
            radii = [v.upper() for v in error.entries()]
        if any(not r.is_finite() for r in radii):
            return None
        solution.append(acb_mat(n, width, [acb(arb(z.real, r), arb(z.imag, r))
                                         for z, r in zip(trial.entries(), radii, strict=True)]))
    return solution
