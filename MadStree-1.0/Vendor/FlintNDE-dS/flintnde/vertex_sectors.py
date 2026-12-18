"""dS 关联函数 dlog DE 的顶点专用递推（massive 与 massless 顶点通用）；矩阵已包含 quotient 与完整 source。

实现思路：SectorHistory 与普通段递推都改为"准备阶段 + 逐阶作用"，同一
sector 的 component 先局部累加再按行区间写回，避免稠密单位嵌入矩阵乘法；
仿射线路段单独由 MassiveAffineSystem 承担，极点/留数与 letter 系统一致。
"""
from __future__ import annotations
import os
from collections import deque
from dataclasses import dataclass, replace
from math import comb
from flint import acb, acb_mat, fmpq_mat
from .exact_gaussian import GaussianMatrix, gaussian_rational
from .polynomial_letters import PolynomialLetterSystem, shift_polynomial
from .systems import PartialFractionSystem
from .tensor_dlog import TensorDLogSystem, TensorSector


def _b4_blocks_enabled(columns: int) -> bool:
    """B4 支撑压缩递推的按列门控；单列时派发开销吃掉列压缩收益。

    实现思路：多列（边界批 Frobenius 基矩阵）走 sector 分块递推；FH_VERTEX_B4=0
    显式关闭，蓝图支撑数据缺失时自动回退原稠密路径。
    """
    return os.environ.get('FH_VERTEX_B4', '1') == '1' and columns >= 2


def _stack_enabled() -> bool:
    """仿射本征递推垂直堆叠版的门控；FH_VERTEX_STACK=0 显式关闭回稠密路径。"""
    return os.environ.get('FH_VERTEX_STACK', '1') == '1'


def _gaussian_matrix_from_lists(rows):
    """把 tensor_dlog 的逐行 GaussianRational 列表转成 GaussianMatrix。"""
    return GaussianMatrix(
        fmpq_mat([[entry.real for entry in row] for row in rows]),
        fmpq_mat([[entry.imag for entry in row] for row in rows]),
    )


@dataclass(frozen=True)
class VertexEigenBlueprint:
    """顶点普通段本征基递推的静态数据（与中心无关，逐请求构建一次）。

    U 的逐槽 2x2 基与商映射来自 wire 标签（massiveT/masslessH/identity），
    全程只用整数高斯矩阵与有理逆；公共 1/sqrt(2) 因子在 V·V^{-1} 与共轭中
    整体抵消，V 与真实 U 只差逐 sector 常数缩放，坐标一致使用时递推不变。
    b'=V_s b V_blk^{-1} 一次性变换到全局分块本征基，避免每分量重复 U 作用。
    """

    global_v: acb_mat
    global_v_inverse: acb_mat
    transformed_source: dict
    diagonal: dict
    sector_layout: tuple = ()
    source_pieces: dict | None = None
    inverse_blocks: tuple = ()


def _sector_support_pieces(exact, transformed, layout):
    """按 sector 边界把 b' 切成支撑块；非零列在精确算术下逐列核验。

    实现思路：V_G^{-1} 块对角使 b'=F·B·V_G^{-1} 的非零列只会整 sector 出现；
    此处不依赖该论证，直接在精确高斯矩阵上找非零列并要求与 sector 边界对齐，
    不对齐返回 None（调用方回退稠密路径），对齐则按 sector 物化 acb 支撑块。
    """
    size, dimension = exact.nrows, exact.ncols
    nonzero = [any(not exact.scalar(i, j).is_zero for i in range(size))
               for j in range(dimension)]
    pieces = []
    for block_index, (offset, block_size) in enumerate(layout):
        columns = nonzero[offset:offset + block_size]
        if not any(columns):
            continue
        if not all(columns):
            return None
        piece = acb_mat(size, block_size)
        for i in range(size):
            for j in range(block_size):
                piece[i, j] = transformed[i, offset + j]
        pieces.append((block_index, offset, block_size, piece))
    return tuple(pieces)


def _acb_block(matrix, offset, size):
    """复制 acb 方阵的行/列同步对角块（供逐 sector 回变换）。"""
    block = acb_mat(size, size)
    for i in range(size):
        for j in range(size):
            block[i, j] = matrix[offset + i, offset + j]
    return block


def _split_into_blocks(matrix, layout):
    """把全局矩阵按 sector 布局切成行块列表（table 行直接切，无元素派发）。"""
    rows = matrix.table()
    return [acb_mat(rows[offset:offset + size]) for offset, size in layout]


def vertex_eigen_blueprint(records):
    """按 vertex 元数据构建本征蓝图；缺字段返回 None，证书失败抛 ValueError。

    实现思路：TensorDLogSystem 复用 tensor_dlog 的逐槽链条与按列物化；逐
    sector 检查 V·V^{-1}=I，逐 component 精确证书 V K V^{-1}=diag(d)（镜像
    WL 侧 msTensorM0CertificateQ 口径），全部通过后才转 acb。
    """
    sectors = []
    for record in records['sectors']:
        tensor = record.get('tensor')
        if tensor is None or any('eigenDiagonal' not in item
                                 for item in record['components']):
            return None
        sectors.append(TensorSector(
            sector_key=record['key'],
            dimension=record['dimension'],
            offset=record['offset'] + 1,
            raw_count=tensor['rawCount'],
            slot_bases=tuple(tensor['slotBases']),
            raw_to_master_column=tuple(tensor['rawToMasterColumn']),
            master_representative_raw=tuple(tensor['masterRepresentativeRaw']),
        ))
    dimension = records['dimension']
    tensor_system = TensorDLogSystem(tuple(sectors), dimension)
    identity_cache = {}
    transformed = {}
    exact_sources = {}
    diagonal = {}
    for record in records['sectors']:
        key, size = record['key'], record['dimension']
        forward = _gaussian_matrix_from_lists(tensor_system.sector_u(key))
        backward = _gaussian_matrix_from_lists(tensor_system.sector_u_inverse(key))
        if (forward * backward - GaussianMatrix.identity(size)).is_zero is False:
            raise ValueError(f'vertex eigen round-trip certificate failed: {key}')
        identity_cache[key] = (forward, backward)
    ordered = sorted(records['sectors'], key=lambda record: record['offset'])
    global_exact = GaussianMatrix.zero(dimension, dimension)
    global_inverse_exact = GaussianMatrix.zero(dimension, dimension)
    for record in ordered:
        key, size, offset = record['key'], record['dimension'], record['offset']
        forward, backward = identity_cache[key]
        for row in range(size):
            for column in range(size):
                value = forward.scalar(row, column)
                inverse_value = backward.scalar(row, column)
                if not value.is_zero:
                    global_exact.real[offset + row, offset + column] = value.real
                    global_exact.imag[offset + row, offset + column] = value.imag
                if not inverse_value.is_zero:
                    global_inverse_exact.real[offset + row, offset + column] = inverse_value.real
                    global_inverse_exact.imag[offset + row, offset + column] = inverse_value.imag
    for record in records['sectors']:
        key, size = record['key'], record['dimension']
        forward, backward = identity_cache[key]
        for position, item in enumerate(record['components']):
            expected = tuple(gaussian_rational(value) for value in item['eigenDiagonal'])
            if len(expected) != size:
                raise ValueError(f'vertex eigen diagonal length mismatch: {key}#{position}')
            conjugated = forward * GaussianMatrix.from_records(item['pauli']) * backward
            for row in range(size):
                for column in range(size):
                    entry = conjugated.scalar(row, column)
                    if row == column:
                        if (entry - expected[row]).is_zero is False:
                            raise ValueError(
                                f'vertex eigen diagonal certificate failed: {key}#{position}')
                    elif entry.is_zero is False:
                        raise ValueError(
                            f'vertex eigen off-diagonal residue: {key}#{position}')
            source = GaussianMatrix.from_records(item['sourceMatrix'])
            exact = forward * source * global_inverse_exact
            transformed[(key, position)] = exact.to_acb()
            exact_sources[(key, position)] = exact
            diagonal[(key, position)] = tuple(value.to_acb() for value in expected)
    layout = tuple((record['offset'], record['dimension']) for record in ordered)
    source_pieces = {}
    for (key, position), exact in exact_sources.items():
        pieces = _sector_support_pieces(exact, transformed[(key, position)], layout)
        if pieces is None:
            source_pieces = None
            break
        source_pieces[(key, position)] = pieces
    global_inverse_acb = global_inverse_exact.to_acb()
    inverse_blocks = tuple(
        (offset, size, _acb_block(global_inverse_acb, offset, size))
        for offset, size in layout)
    return VertexEigenBlueprint(
        global_v=global_exact.to_acb(),
        global_v_inverse=global_inverse_acb,
        transformed_source=transformed,
        diagonal=diagonal,
        sector_layout=layout,
        source_pieces=source_pieces,
        inverse_blocks=inverse_blocks,
    )


def embed_rows(matrix, offset, total):
    return GaussianMatrix.from_records([
        [matrix.scalar(i-offset, j) if offset <= i < offset+matrix.nrows else 0
         for j in range(matrix.ncols)] for i in range(total)])


def _diagonal(values):
    """把逐行对角元列表物化成 acb_mat 对角矩阵（零元跳过写回）。"""
    size = len(values)
    matrix = acb_mat(size, size)
    for index, value in enumerate(values):
        if not value.is_zero():
            matrix[index, index] = value
    return matrix


class SectorHistory:
    """辅助态按 sector 分组保存；source 作用保留原生矩阵批量乘。

    实现思路：right() 中同一 sector 的贡献先局部求和再整块写行；solve_shifted
    的对角留数与跨界切片只准备一次并跨阶复用，逐元素高斯有理转 Acb 移出递推。
    """
    def __init__(self, system, columns, exact=False):
        self.system, self.columns, self.exact = system, columns, exact
        self.zero = lambda n: GaussianMatrix.zero(n, columns) if exact else acb_mat(n, columns)
        self.sector_groups = []
        for sector in system.sectors:
            entries = []
            for rank, polynomial, pauli, source in sector['components']:
                p = polynomial if exact else tuple(x.to_acb() for x in polynomial)
                k = pauli if exact else pauli.to_acb()
                b = source if exact else source.to_acb()
                entries.append((rank, p, k, b, deque(maxlen=max(rank, len(p)-1))))
            embedding = sector['embedding'] if exact else None
            self.sector_groups.append((sector['offset'], sector['dimension'], entries, embedding))
        self.log_count = 1
        self.residue = system.full_residue() if exact else system.full_residue().to_acb()
        self._numeric = None

    def push(self, coefficients):
        self.log_count = max(self.log_count, len(coefficients))
        for _offset, _size, entries, _embedding in self.sector_groups:
            for rank, p, k, b, history in entries:
                size = k.nrows if self.exact else k.nrows()
                current = []
                for ell in range(self.log_count):
                    value = b * coefficients[ell] if ell < len(coefficients) else self.zero(size)
                    for j in range(1, min(len(p)-1, len(history))+1):
                        if ell < len(history[-j]):
                            value -= history[-j][ell] * p[j]
                    if len(history) >= rank and ell < len(history[-rank]):
                        value += k * history[-rank][ell]
                    current.append(value / p[0])
                history.append(current)

    def _sector_contribution(self, entries, ell, size):
        """单个 sector 内全部 component 的 log 权重和；entries 为空时返回 None。"""
        accumulated = None
        for rank, p, k, _b, history in entries:
            value = self.zero(size)
            for j in range(1, min(len(p)-1, len(history))+1):
                if ell < len(history[-j]):
                    value -= history[-j][ell] * (j*p[j])
            if len(history) >= rank and ell < len(history[-rank]):
                value += (k * history[-rank][ell]) * rank
            accumulated = value if accumulated is None else accumulated + value
        return accumulated

    def right(self):
        """数值模式按行区间整块写回；精确模式保留单位嵌入矩阵乘。"""
        dimension = self.system.dimension
        result = []
        for ell in range(self.log_count):
            if self.exact:
                total = self.zero(dimension)
                for offset, size, entries, embedding in self.sector_groups:
                    accumulated = self._sector_contribution(entries, ell, size)
                    if accumulated is None:
                        continue
                    total += embedding * accumulated
                result.append(total)
            else:
                rows = [None] * dimension
                for offset, size, entries, _embedding in self.sector_groups:
                    accumulated = self._sector_contribution(entries, ell, size)
                    block = self.zero(size) if accumulated is None else accumulated
                    for index, row in enumerate(block.table()):
                        rows[offset+index] = row
                result.append(acb_mat(rows))
        return result

    def _numeric_preparation(self):
        """把全对角留数与各 sector 的跨界 source 切片一次性转成 Acb 形式。"""
        slices = tuple(acb_mat([[self.residue[i, j] if not offset <= j < offset+size else 0
                                for j in range(self.system.dimension)]
                               for i in range(offset, offset+size)])
                       for offset, size, _entries, _embedding in self.sector_groups)
        diagonal = tuple(value.to_acb() for value in self.system.residue_diagonal)
        self._numeric = (diagonal, slices)

    def solve_shifted(self, right, roots, degree):
        """对角化后的移位求解；sector 顺序即依赖拓扑序，跨界项只读已填行。"""
        diagonal = self.system.residue_diagonal
        if not diagonal:
            return None
        if any(root+degree == value for root in roots for value in diagonal):
            return None
        if self._numeric is None:
            self._numeric_preparation()
        diagonal_acb, slices = self._numeric
        shifts = tuple((root+degree).to_acb() for root in roots)
        solution = acb_mat(self.system.dimension, self.columns)
        for (offset, size, _entries, _embedding), off_slice in zip(self.sector_groups, slices):
            source = off_slice * solution
            for row in range(size):
                index = offset + row
                base = diagonal_acb[index]
                for column in range(len(roots)):
                    solution[index, column] = (right[index, column] + source[row, column]) / (shifts[column] - base)
        return solution


@dataclass(frozen=True)
class VertexSectorSystem(PolynomialLetterSystem):
    recurrence_method = 'vertex_sector_recurrence'
    sectors: tuple = ()
    residue_diagonal: tuple = ()
    eigen: VertexEigenBlueprint | None = None

    @classmethod
    def from_records(cls, generic, records, eigen=None):
        total = records['dimension']
        sectors = []
        for record in records['sectors']:
            size, offset = record['dimension'], record['offset']
            components = tuple((item['rank'], tuple(map(gaussian_rational,item['polynomial'])),
                                GaussianMatrix.from_records(item['pauli']),
                                GaussianMatrix.from_records(item['sourceMatrix'])) for item in record['components'])
            sectors.append({'key': record['key'], 'offset': offset, 'dimension': size,
                            'embedding': embed_rows(GaussianMatrix.identity(size),offset,total),
                            'components': components})
        dependencies = {}
        for sector in sectors:
            dependencies[sector['key']] = {other['key'] for other in sectors if other is not sector and any(
                not source.scalar(i,j).is_zero
                for _,_,_,source in sector['components'] for i in range(sector['dimension'])
                for j in range(other['offset'],other['offset']+other['dimension']))}
        ordered = []
        while len(ordered) < len(sectors):
            ready = [s for s in sectors if s not in ordered and dependencies[s['key']] <= {s['key'] for s in ordered}]
            if not ready:
                raise ValueError('vertex source graph is not acyclic')
            ordered.extend(ready)
        system = cls(generic.terms, total, generic.poles, generic.name, tuple(ordered))
        residue = system.full_residue()
        expected, _ = generic.local_exact(0)
        if not (residue-expected).is_zero:
            raise ValueError('vertex sector residue differs from complete dlog residue')
        for sector in ordered:
            start, size = sector['offset'], sector['dimension']
            if any(not residue.scalar(i,j).is_zero for i in range(start,start+size)
                   for j in range(start,start+size) if i != j):
                raise ValueError('vertex shifted block is not diagonal after quotient')
        return replace(system, residue_diagonal=tuple(residue.scalar(i,i) for i in range(total)),
                       eigen=eigen)

    def full_residue(self):
        result = GaussianMatrix.zero(self.dimension,self.dimension)
        for sector in self.sectors:
            for rank, _, _, source in sector['components']:
                result += (sector['embedding']*source)*rank
        return result

    def regular_singular_system_at(self, point, order, allow_ordinary=False):
        local = super().regular_singular_system_at(point,order,allow_ordinary)
        if not gaussian_rational(point).is_zero:
            return local
        return replace(local, history_factory=lambda columns, exact: SectorHistory(self,columns,exact))

    def evaluate(self, point):
        result = acb_mat(self.dimension,self.dimension)
        for sector in self.sectors:
            size = sector['dimension']
            identity = GaussianMatrix.identity(size).to_acb()
            for rank,p,k,b in sector['components']:
                value = sum((v.to_acb()*point**j for j,v in enumerate(p)),acb(0))
                numerator = sum(((rank-j)*v.to_acb()*point**j for j,v in enumerate(p)),acb(0))
                result += sector['embedding'].to_acb()*((identity*value-k.to_acb()*point**rank).solve(b.to_acb()))*(numerator/point)
        return result

    def solution_taylor_coefficients(self, center, order, initial_vector):
        """共享 xJ' 的 ranked 普通段递推（论文 eq:ranked-ordinary-aux/c）。

        实现思路：直接平移 H(z)=P(z)I−K z^r，不再折叠 (x_c+z) 因子，辅助态
        保留 max(deg P, r)+1 项，c 递推补 −n·c_n 项并按 x_c(n+1) 整体缩放；
        不变括号 h_0 的逆每个中心只求一次，各 sector 局部累加后整块写行。
        """
        if self.eigen is not None:
            if _b4_blocks_enabled(initial_vector.ncols()) and self.eigen.source_pieces is not None:
                return self._solution_taylor_coefficients_eigen_blocks(center, order, initial_vector)
            return self._solution_taylor_coefficients_eigen(center, order, initial_vector)
        if order <= 0 or initial_vector.nrows() != self.dimension:
            raise ValueError('invalid vertex-sector Taylor order or vector dimension')
        columns = initial_vector.ncols()
        dimension = self.dimension
        prepared_sectors = []
        for sector in self.sectors:
            offset, size = sector['offset'], sector['dimension']
            identity = GaussianMatrix.identity(size).to_acb()
            entries = []
            for rank, p, k, b in sector['components']:
                degree = max(rank, len(p)-1)
                scalar_p = tuple(p[j].to_acb() if j < len(p) else acb(0) for j in range(degree+1))
                shifted_p = shift_polynomial(scalar_p, center)
                k_acb, has_k = k.to_acb(), not k.is_zero
                h_head, h_tail = None, []
                for j in range(degree+1):
                    hj = identity*shifted_p[j] if not shifted_p[j].is_zero() else None
                    if has_k and j <= rank:
                        k_term = k_acb * (comb(rank, j) * center ** (rank-j))
                        hj = -k_term if hj is None else hj - k_term
                    if j == 0:
                        h_head = hj
                    elif hj is not None:
                        h_tail.append((j, hj))
                q_terms = tuple((j, v) for j, v in enumerate(
                    shift_polynomial(tuple((rank-j)*v for j, v in enumerate(scalar_p)), center))
                    if not v.is_zero())
                entries.append((h_head.inv(), tuple(h_tail), q_terms, b.to_acb(), deque(maxlen=degree+1)))
            prepared_sectors.append((offset, size, entries))
        coefficients = [acb_mat(initial_vector)]
        for n in range(order):
            rows = [None] * dimension
            for offset, size, entries in prepared_sectors:
                accumulated = acb_mat(size, columns)
                for inverse, h_tail, q_terms, b, history in entries:
                    rhs = b * coefficients[-1]
                    for j, hj in h_tail:
                        if j <= len(history):
                            rhs -= hj * history[-j]
                    w = inverse * rhs
                    history.append(w)
                    for j, qj in q_terms:
                        if j < len(history):
                            accumulated += history[-1-j] * qj
                for index, row in enumerate(accumulated.table()):
                    rows[offset+index] = row
            right = acb_mat(rows)
            coefficients.append((right - coefficients[-1]*n) / ((n+1)*center))
        return coefficients

    def _solution_taylor_coefficients_eigen(self, center, order, initial_vector):
        """ranked 普通段的分块本征基递推；括号 h_j 全部退化为对角元。

        实现思路：辅助态与右端在 V 本征坐标中推进（b' 已由蓝图一次性变换到
        全局分块本征基），h_j = shifted_p[j] - comb(rank,j)c^{rank-j} d 逐元为
        标量，h_0 的逆是对角元直接相除（含零球时按 0 除语义失败，与 inv()
        一致）；逐阶每分量只剩 b'·c̃ 一次稠密乘，物理系数用 global_v_inverse
        回原基，transport 层无需改动。
        """
        if order <= 0 or initial_vector.nrows() != self.dimension:
            raise ValueError('invalid vertex-sector Taylor order or vector dimension')
        columns = initial_vector.ncols()
        dimension = self.dimension
        eigen = self.eigen
        prepared_sectors = []
        for sector in self.sectors:
            offset, size, key = sector['offset'], sector['dimension'], sector['key']
            entries = []
            for position, (rank, p, k, b) in enumerate(sector['components']):
                component_diagonal = eigen.diagonal[(key, position)]
                degree = max(rank, len(p)-1)
                scalar_p = tuple(p[j].to_acb() if j < len(p) else acb(0) for j in range(degree+1))
                shifted_p = shift_polynomial(scalar_p, center)
                has_k = not k.is_zero
                head_values = ()
                tail_values = []
                for j in range(degree+1):
                    factor = (comb(rank, j) * center ** (rank-j)) if (has_k and j <= rank) else acb(0)
                    values = tuple(shifted_p[j] - factor*d for d in component_diagonal)
                    if j == 0:
                        head_values = values
                    elif not all(v.is_zero() for v in values):
                        tail_values.append((j, values))
                # python-flint 0.9 标量除零只产生 nan 球；显式抛出以镜像 inv() 的奇异失败。
                if any(value.contains(acb(0)) for value in head_values):
                    raise ZeroDivisionError('vertex eigen bracket head is singular')
                inverse = _diagonal(tuple(acb(1)/value for value in head_values))
                h_tail = tuple((j, _diagonal(values)) for j, values in tail_values)
                q_terms = tuple((j, v) for j, v in enumerate(
                    shift_polynomial(tuple((rank-j)*v for j, v in enumerate(scalar_p)), center))
                    if not v.is_zero())
                entries.append((inverse, h_tail, q_terms,
                                eigen.transformed_source[(key, position)], deque(maxlen=degree+1)))
            prepared_sectors.append((offset, size, entries))
        current_eigen = eigen.global_v * acb_mat(initial_vector)
        coefficients = [acb_mat(initial_vector)]
        for n in range(order):
            rows = [None] * dimension
            for offset, size, entries in prepared_sectors:
                accumulated = acb_mat(size, columns)
                for inverse, h_tail, q_terms, b_prime, history in entries:
                    rhs = b_prime * current_eigen
                    for j, hj in h_tail:
                        if j <= len(history):
                            rhs -= hj * history[-j]
                    w = inverse * rhs
                    history.append(w)
                    for j, qj in q_terms:
                        if j < len(history):
                            accumulated += history[-1-j] * qj
                for index, row in enumerate(accumulated.table()):
                    rows[offset+index] = row
            right = acb_mat(rows)
            current_eigen = (right - current_eigen*n) / ((n+1)*center)
            coefficients.append(eigen.global_v_inverse * current_eigen)
        return coefficients

    def _solution_taylor_coefficients_eigen_blocks(self, center, order, initial_vector):
        """ranked 普通段分块本征递推的 B4 支撑压缩版（多列向量用）。

        实现思路：current 全程按 sector 行块维护，b' 的作用改为支撑 sector 的
        预切块乘对应行块（零列已在蓝图精确核验丢弃，被删项是精确零球，与稠密
        路径只差求和重结合的舍入地板）；回变换用逐 sector 的 G_s^{-1} 块
        （块外恒为零），拼行后仍返回全局物理系数，接口不变。
        """
        if order <= 0 or initial_vector.nrows() != self.dimension:
            raise ValueError('invalid vertex-sector Taylor order or vector dimension')
        columns = initial_vector.ncols()
        eigen = self.eigen
        layout = eigen.sector_layout
        slot_of_offset = {offset: slot for slot, (offset, _size) in enumerate(layout)}
        prepared_sectors = []
        for sector in self.sectors:
            offset, size, key = sector['offset'], sector['dimension'], sector['key']
            entries = []
            for position, (rank, p, k, b) in enumerate(sector['components']):
                component_diagonal = eigen.diagonal[(key, position)]
                degree = max(rank, len(p)-1)
                scalar_p = tuple(p[j].to_acb() if j < len(p) else acb(0) for j in range(degree+1))
                shifted_p = shift_polynomial(scalar_p, center)
                has_k = not k.is_zero
                head_values = ()
                tail_values = []
                for j in range(degree+1):
                    factor = (comb(rank, j) * center ** (rank-j)) if (has_k and j <= rank) else acb(0)
                    values = tuple(shifted_p[j] - factor*d for d in component_diagonal)
                    if j == 0:
                        head_values = values
                    elif not all(v.is_zero() for v in values):
                        tail_values.append((j, values))
                # python-flint 0.9 标量除零只产生 nan 球；显式抛出以镜像 inv() 的奇异失败。
                if any(value.contains(acb(0)) for value in head_values):
                    raise ZeroDivisionError('vertex eigen bracket head is singular')
                inverse = _diagonal(tuple(acb(1)/value for value in head_values))
                h_tail = tuple((j, _diagonal(values)) for j, values in tail_values)
                q_terms = tuple((j, v) for j, v in enumerate(
                    shift_polynomial(tuple((rank-j)*v for j, v in enumerate(scalar_p)), center))
                    if not v.is_zero())
                entries.append((inverse, h_tail, q_terms,
                                eigen.source_pieces[(key, position)], deque(maxlen=degree+1)))
            prepared_sectors.append((slot_of_offset[offset], size, entries))
        current_blocks = _split_into_blocks(
            eigen.global_v * acb_mat(initial_vector), layout)
        inverse_blocks = eigen.inverse_blocks
        coefficients = [acb_mat(initial_vector)]
        for n in range(order):
            right_blocks = [None] * len(layout)
            for slot, size, entries in prepared_sectors:
                accumulated = acb_mat(size, columns)
                for inverse, h_tail, q_terms, pieces, history in entries:
                    rhs = None
                    for block_index, _start, _length, piece in pieces:
                        term = piece * current_blocks[block_index]
                        rhs = term if rhs is None else rhs + term
                    if rhs is None:
                        rhs = acb_mat(size, columns)
                    for j, hj in h_tail:
                        if j <= len(history):
                            rhs -= hj * history[-j]
                    w = inverse * rhs
                    history.append(w)
                    for j, qj in q_terms:
                        if j < len(history):
                            accumulated += history[-1-j] * qj
                previous = right_blocks[slot]
                right_blocks[slot] = accumulated if previous is None else previous + accumulated
            rows = []
            for slot, (offset, size) in enumerate(layout):
                current = right_blocks[slot]
                block = current_blocks[slot]
                block = (current - block*n) / ((n+1)*center)
                current_blocks[slot] = block
                rows.extend((inverse_blocks[slot][2] * block).table())
            coefficients.append(acb_mat(rows))
        return coefficients


@dataclass(frozen=True)
class VertexAffineSystem(PartialFractionSystem):
    """仿射能线路段的逐 component 递推（论文 eq:affine-vertex-w/c）。

    实现思路：极点/留数与 letter 系统保持一致（路径规划与认证不变），仅把
    普通段递推换成顶点形式：w_n = p1·T·c_n − p1²·ŵ_{n−1}，
    ŵ_n = (ĝ/p1)·w_n，(n+1)c_{n+1} = −(M·c_n − Σ p1²·ŵ_{v,n−1})；
    零斜率 component 不进入辅助态；逐阶每分量只做一次作用，同 sector 分量的
    update 先局部求和再整块写行，无全局 M 逐阶乘法。
    """
    recurrence_method = 'vertex_affine_recurrence'
    affine_terms: tuple = ()
    eigen: VertexEigenBlueprint | None = None

    @classmethod
    def from_letter_system(cls, generic, records, eigen=None):
        """从 letter 系统与含 affineP0/affineP1 的 records 构造；缺字段即拒绝。

        逐 component 附带 (sectorKey, position)，供本征分支查蓝图的 b'/d；
        position 在 p1 过滤前编号，与蓝图的 component 顺序一致。
        """
        terms = []
        for record in records['sectors']:
            offset, size, key = record['offset'], record['dimension'], record['key']
            for position, item in enumerate(record['components']):
                if 'affineP0' not in item or 'affineP1' not in item:
                    raise ValueError('affine records must carry affineP0/affineP1 per component')
                p1 = gaussian_rational(item['affineP1'])
                if p1.is_zero:
                    continue
                terms.append((offset, size, gaussian_rational(item['affineP0']), p1,
                              GaussianMatrix.from_records(item['pauli']),
                              GaussianMatrix.from_records(item['sourceMatrix']),
                              key, position))
        return cls(constant=generic.constant, residues=generic.residues, poles=generic.poles,
                   polynomial_coefficients=generic.polynomial_coefficients,
                   name=f'{generic.name}-affine', affine_terms=tuple(terms), eigen=eigen)

    def affine_evaluate(self, point):
        """按顶点形式直接求值；供探针与 letter 极点形式对表。

        顶点方程给出 J' = -Σ p1·W，故字母矩阵带整体负号。
        """
        result = acb_mat(self.dimension, self.dimension)
        for offset, size, p0, p1, k, b, _key, _position in self.affine_terms:
            identity = GaussianMatrix.identity(size).to_acb()
            bracket = identity*(p0.to_acb() + p1.to_acb()*point) - k.to_acb()
            block = bracket.solve(b.to_acb()) * p1.to_acb()
            for i in range(size):
                for j in range(self.dimension):
                    result[offset+i, j] -= block[i, j]
        return result

    def solution_taylor_coefficients(self, center, order, initial_vector):
        if self.eigen is not None:
            if _b4_blocks_enabled(initial_vector.ncols()) and self.eigen.source_pieces is not None:
                return self._solution_taylor_coefficients_eigen_blocks(center, order, initial_vector)
            if _stack_enabled() and self.affine_terms:
                return self._solution_taylor_coefficients_eigen_stack(center, order, initial_vector)
            return self._solution_taylor_coefficients_eigen(center, order, initial_vector)
        if order <= 0 or initial_vector.nrows() != self.dimension:
            raise ValueError('invalid vertex-affine Taylor order or vector dimension')
        columns, dimension = initial_vector.ncols(), self.dimension
        prepared = []
        for offset, size, p0, p1, k, b, _key, _position in self.affine_terms:
            identity = GaussianMatrix.identity(size).to_acb()
            inverse = (identity*(p0.to_acb() + p1.to_acb()*center) - k.to_acb()).inv()
            prepared.append((offset, size, (inverse * b.to_acb()) * p1.to_acb(),
                             p1.to_acb()*p1.to_acb(), inverse * (1/p1.to_acb())))
        states = [acb_mat(size, columns) for _offset, size, *_rest in prepared]
        coefficients = [acb_mat(initial_vector)]
        for n in range(order):
            current = coefficients[-1]
            blocks = {}
            for index, (offset, size, action, p1_squared, scaled_inverse) in enumerate(prepared):
                update = action*current - states[index]*p1_squared
                states[index] = scaled_inverse * update
                key = (offset, size)
                previous = blocks.get(key)
                blocks[key] = update if previous is None else previous + update
            rows = [[acb(0)]*columns for _ in range(dimension)]
            for (offset, size), block in blocks.items():
                for i, row in enumerate(block.table()):
                    rows[offset+i] = row
            # (n+1)c_{n+1} = -Σ p1·w_n：整体符号来自顶点方程 J' = -Σ p1·W。
            coefficients.append(acb_mat(rows) / (-(n+1)))
        return coefficients

    def _solution_taylor_coefficients_eigen(self, center, order, initial_vector):
        """仿射能线路段的本征基递推；括号退化为标量 p0+p1·x−d。

        实现思路：action = diag(p1/bracket)·b' 与 scaled_inverse =
        diag((1/p1)/bracket) 按中心一次性准备（bracket 含零球时 0 除语义
        失败，与 inv() 一致），逐阶每分量只剩一次稠密乘与一次对角作用；
        c̃ 全程在本征坐标推进，每阶用 global_v_inverse 回物理基。
        """
        if order <= 0 or initial_vector.nrows() != self.dimension:
            raise ValueError('invalid vertex-affine Taylor order or vector dimension')
        columns, dimension = initial_vector.ncols(), self.dimension
        eigen = self.eigen
        prepared = []
        for offset, size, p0, p1, k, b, key, position in self.affine_terms:
            if (key, position) not in eigen.transformed_source:
                raise ValueError(f'affine eigen term missing from blueprint: {key}#{position}')
            component_diagonal = eigen.diagonal[(key, position)]
            p0_acb, p1_acb = p0.to_acb(), p1.to_acb()
            action_scale = []
            inverse_scale = []
            for index in range(size):
                value = p0_acb + p1_acb*center - component_diagonal[index]
                if value.contains(acb(0)):
                    raise ZeroDivisionError('vertex eigen affine bracket is singular')
                action_scale.append(p1_acb / value)
                inverse_scale.append((1/p1_acb) / value)
            b_prime = eigen.transformed_source[(key, position)]
            prepared.append((offset, size, _diagonal(action_scale) * b_prime,
                             p1_acb*p1_acb, _diagonal(inverse_scale)))
        states = [acb_mat(size, columns) for _offset, size, *_rest in prepared]
        current_eigen = eigen.global_v * acb_mat(initial_vector)
        coefficients = [acb_mat(initial_vector)]
        for n in range(order):
            blocks = {}
            for index, (offset, size, action, p1_squared, scaled_inverse) in enumerate(prepared):
                update = action*current_eigen - states[index]*p1_squared
                states[index] = scaled_inverse * update
                key = (offset, size)
                previous = blocks.get(key)
                blocks[key] = update if previous is None else previous + update
            rows = [[acb(0)]*columns for _ in range(dimension)]
            for (offset, size), block in blocks.items():
                for i, row in enumerate(block.table()):
                    rows[offset+i] = row
            # (n+1)c_{n+1} = -Σ p1·w_n：整体符号来自顶点方程 J' = -Σ p1·W。
            current_eigen = acb_mat(rows) / (-(n+1))
            coefficients.append(eigen.global_v_inverse * current_eigen)
        return coefficients

    def _solution_taylor_coefficients_eigen_stack(self, center, order, initial_vector):
        """仿射能线段本征递推的垂直堆叠版（生产链单列主路径）。

        实现思路：各 component 的 action 垂直堆叠成 T×dim（T=Σsize），
        p1² 吸收进对角缩放表后逐元素更新辅助态（Ŝ[i,j] = (p1²·d_i)·U[i,j]，
        T×T 对角整表乘的零元是纯开销），同 sector 多 component 由 dim×T 的
        0/1 行段选择矩阵求和回维（dot 顺序与逐块累加一致）；每阶只剩少量
        整表 C 调用，消除逐 term 分支与 rows/table 组装；堆叠乘与逐块乘
        只差零项消除与乘序重排的舍入地板，对表走 compare.py 双门禁（<1e-30）。
        """
        if order <= 0 or initial_vector.nrows() != self.dimension:
            raise ValueError('invalid vertex-affine Taylor order or vector dimension')
        columns, dimension = initial_vector.ncols(), self.dimension
        eigen = self.eigen
        terms = self.affine_terms
        total = sum(size for _offset, size, *_rest in terms)
        action_rows = []
        state_scale = []
        for offset, size, p0, p1, k, b, key, position in terms:
            if (key, position) not in eigen.transformed_source:
                raise ValueError(f'affine eigen term missing from blueprint: {key}#{position}')
            component_diagonal = eigen.diagonal[(key, position)]
            p0_acb, p1_acb = p0.to_acb(), p1.to_acb()
            p1_squared = p1_acb*p1_acb
            action_scale = []
            inverse_scale = []
            for index in range(size):
                value = p0_acb + p1_acb*center - component_diagonal[index]
                if value.contains(acb(0)):
                    raise ZeroDivisionError('vertex eigen affine bracket is singular')
                action_scale.append(p1_acb / value)
                inverse_scale.append((1/p1_acb) / value)
            b_prime = eigen.transformed_source[(key, position)]
            action_rows.extend((_diagonal(action_scale) * b_prime).table())
            state_scale.extend(scale*p1_squared for scale in inverse_scale)
        action = acb_mat(action_rows)
        spans = sorted((offset, offset+size) for offset, size, *_rest in terms)
        covered = (total == dimension and spans[0][0] == 0
                   and all(spans[index][1] == spans[index+1][0]
                           for index in range(len(spans)-1)))
        if covered:
            selector = None
        else:
            selector_rows = [[acb(0)]*total for _ in range(dimension)]
            base = 0
            for offset, size, *_rest in terms:
                for local in range(size):
                    selector_rows[offset+local][base+local] = acb(1)
                base += size
            selector = acb_mat(selector_rows)
        state = acb_mat(total, columns)
        current_eigen = eigen.global_v * acb_mat(initial_vector)
        coefficients = [acb_mat(initial_vector)]
        for n in range(order):
            # (n+1)c_{n+1} = -Σ p1·w_n：整体符号来自顶点方程 J' = -Σ p1·W；
            # state 已吸收 p1²，update 同时充当右端与新辅助态的源。
            update = action*current_eigen - state
            for row in range(total):
                scale = state_scale[row]
                for column in range(columns):
                    state[row, column] = update[row, column]*scale
            gathered = update if selector is None else selector * update
            current_eigen = gathered / (-(n+1))
            coefficients.append(eigen.global_v_inverse * current_eigen)
        return coefficients

    def _solution_taylor_coefficients_eigen_blocks(self, center, order, initial_vector):
        """仿射能线路段本征递推的 B4 支撑压缩版（多列向量用）。

        实现思路：与 _solution_taylor_coefficients_eigen 相同的标量括号，
        但 c̃ 按 sector 行块推进；diag(p1/bracket) 在蓝图预切块上一次预乘
        （预乘量从 size×dim 缩到 size×支撑宽），零列已精确核验丢弃，被删项
        是精确零球，与稠密路径只差求和重结合的舍入地板；回变换逐 sector 用
        G_s^{-1}。
        """
        if order <= 0 or initial_vector.nrows() != self.dimension:
            raise ValueError('invalid vertex-affine Taylor order or vector dimension')
        columns = initial_vector.ncols()
        eigen = self.eigen
        layout = eigen.sector_layout
        slot_of_offset = {offset: slot for slot, (offset, _size) in enumerate(layout)}
        prepared = []
        for offset, size, p0, p1, k, b, key, position in self.affine_terms:
            if (key, position) not in eigen.transformed_source:
                raise ValueError(f'affine eigen term missing from blueprint: {key}#{position}')
            component_diagonal = eigen.diagonal[(key, position)]
            p0_acb, p1_acb = p0.to_acb(), p1.to_acb()
            action_scale = []
            inverse_scale = []
            for index in range(size):
                value = p0_acb + p1_acb*center - component_diagonal[index]
                if value.contains(acb(0)):
                    raise ZeroDivisionError('vertex eigen affine bracket is singular')
                action_scale.append(p1_acb / value)
                inverse_scale.append((1/p1_acb) / value)
            scale = _diagonal(action_scale)
            pieces = tuple(
                (block_index, scale * piece)
                for block_index, _start, _length, piece
                in eigen.source_pieces[(key, position)])
            prepared.append((slot_of_offset[offset], size, pieces,
                             p1_acb*p1_acb, _diagonal(inverse_scale)))
        states = [acb_mat(size, columns) for _slot, size, *_rest in prepared]
        current_blocks = _split_into_blocks(
            eigen.global_v * acb_mat(initial_vector), layout)
        inverse_blocks = eigen.inverse_blocks
        coefficients = [acb_mat(initial_vector)]
        for n in range(order):
            right_blocks = [None] * len(layout)
            for index, (slot, size, pieces, p1_squared, scaled_inverse) in enumerate(prepared):
                total = None
                for block_index, piece in pieces:
                    term = piece * current_blocks[block_index]
                    total = term if total is None else total + term
                if total is None:
                    total = acb_mat(size, columns)
                update = total - states[index]*p1_squared
                states[index] = scaled_inverse * update
                previous = right_blocks[slot]
                right_blocks[slot] = update if previous is None else previous + update
            rows = []
            for slot, (_offset, block_size) in enumerate(layout):
                right = right_blocks[slot]
                # (n+1)c_{n+1} = -Σ p1·w_n：整体符号来自顶点方程 J' = -Σ p1·W；
                # 无 affine 分量的 sector 保持零块，与稠密路径的零行一致。
                block = (right if right is not None else acb_mat(block_size, columns)) / (-(n+1))
                current_blocks[slot] = block
                rows.extend((inverse_blocks[slot][2] * block).table())
            coefficients.append(acb_mat(rows))
        return coefficients
