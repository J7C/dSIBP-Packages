"""将精确 sector/source 留数编译为整块直积算子，并输运完整的多列解。"""

from __future__ import annotations

import os

from collections.abc import Sequence
from dataclasses import dataclass

from flint import acb, acb_mat

from .exact_gaussian import GaussianRational


_ZERO = GaussianRational(0)
Layout = tuple[tuple[int, ...], ...]
Entries = dict[tuple[int, int], GaussianRational]


def _remove_bit(index: int, bit: int) -> int:
    return (index & ((1 << bit) - 1)) | ((index >> (bit + 1)) << bit)


def _identity_layout(
    entries: Entries, row_offset: int, row_count: int,
    column_offset: int, column_count: int,
) -> tuple[Layout, Layout, Entries]:
    """逐次证明配对 bit 为单位因子，返回 active 行列与 spectator 布局。"""

    row_bases = list(range(row_count))
    column_bases = list(range(column_count))
    row_bits = list(range(row_count.bit_length() - 1))
    column_bits = list(range(column_count.bit_length() - 1))
    spectators: list[tuple[int, int]] = []
    binary = row_count & (row_count - 1) == 0 and column_count & (column_count - 1) == 0
    while binary and row_bits and column_bits:
        pair = None
        for row_bit in range(len(row_bits)):
            for column_bit in range(len(column_bits)):
                if all(
                    ((row >> row_bit) & 1) == ((column >> column_bit) & 1)
                    and entries.get((row ^ (1 << row_bit), column ^ (1 << column_bit))) == value
                    for (row, column), value in entries.items()
                ):
                    pair = row_bit, column_bit
                    break
            if pair is not None:
                break
        if pair is None:
            break
        row_bit, column_bit = pair
        spectators.append((row_bits.pop(row_bit), column_bits.pop(column_bit)))
        entries = {
            (_remove_bit(row, row_bit), _remove_bit(column, column_bit)): value
            for (row, column), value in entries.items()
            if not (row & (1 << row_bit))
        }
        row_bases = [base for index, base in enumerate(row_bases) if not (index & (1 << row_bit))]
        column_bases = [base for index, base in enumerate(column_bases) if not (index & (1 << column_bit))]

    active_rows = sorted({row for row, _column in entries})
    active_columns = sorted({column for _row, column in entries})
    row_index = {row: index for index, row in enumerate(active_rows)}
    column_index = {column: index for index, column in enumerate(active_columns)}
    row_shifts = tuple(
        sum(((spectator >> bit) & 1) << pair[0] for bit, pair in enumerate(spectators))
        for spectator in range(1 << len(spectators))
    )
    column_shifts = tuple(
        sum(((spectator >> bit) & 1) << pair[1] for bit, pair in enumerate(spectators))
        for spectator in range(1 << len(spectators))
    )
    rows = tuple(tuple(row_offset + row_bases[row] + shift for shift in row_shifts) for row in active_rows)
    columns = tuple(tuple(column_offset + column_bases[column] + shift for shift in column_shifts) for column in active_columns)
    reduced = {(row_index[row], column_index[column]): value for (row, column), value in entries.items()}
    return rows, columns, reduced


@dataclass(frozen=True)
class ActiveBlock:
    """矩阵仅保存 active 下标；布局的第二轴为不混合的 spectator。"""

    rows: Layout
    columns: Layout
    matrix: acb_mat


@dataclass(frozen=True)
class _ProjectedBlock(ActiveBlock):
    """保留原块供显式接口和单极点使用；因子仅用于普通段共享槽。"""

    signs: tuple[int, ...]


def _project(block: ActiveBlock, entries: dict[tuple[int, tuple[int, ...]], GaussianRational]) -> ActiveBlock:
    """只接受逐元精确等于首行或其负值的满支撑块，避免归一化和因子内相消。"""
    m, n = len(block.rows), len(block.columns)
    if m + n >= len(entries) or len(entries) != m * n:
        return block
    first = block.columns[0]
    signs = [1]
    for i in range(1, m):
        sign = 1 if entries[i, first] == entries[0, first] else -1
        if any(entries[i, col] != (entries[0, col] if sign == 1 else -entries[0, col])
               for col in block.columns):
            return block
        signs.append(sign)
    return _ProjectedBlock(block.rows, block.columns, block.matrix, tuple(signs))


def _batch(actions):
    """同一行组按极点叠 V、横拼 U；复用已有输入槽，不拆分旁观轴与多列。"""
    if len(actions) < 2:
        return None
    slot = actions[0][1][0][0]
    blocks = []
    poles = []
    for pole, sources in actions:
        if len(sources) != 1:
            return None
        source, block = sources[0]
        if source != slot or not isinstance(block, _ProjectedBlock):
            return None
        blocks.append(block)
        poles.append(pole)
    # 对角缩放也用 Acb 矩阵；限制合批宽度，避免引入大的稠密平方项。
    if len(poles) > 8:
        return None
    left = acb_mat([list(row) for row in zip(*(b.signs for b in blocks))])
    right = acb_mat([[b.matrix[0, j] for j in range(len(b.columns))] for b in blocks])
    return slot, left, right, tuple(poles)


@dataclass(frozen=True)
class BlockResidue:
    dimension: int
    blocks: tuple[ActiveBlock, ...]

    def nrows(self) -> int:
        return self.dimension

    def ncols(self) -> int:
        return self.dimension

    def to_dense(self) -> acb_mat:
        """仅供显式矩阵接口和奇点处理重建，不进入普通段递推。"""

        dense = acb_mat(self.dimension, self.dimension)
        for block in self.blocks:
            for row, destinations in enumerate(block.rows):
                for column, sources in enumerate(block.columns):
                    value = block.matrix[row, column]
                    for destination, source in zip(destinations, sources):
                        dense[destination, source] += value
        return dense


def compile_block_residue(
    dimension: int, partition: tuple[tuple[int, int], ...], terms: Sequence[Entries],
) -> BlockResidue:
    """在实际 master 分区内编译精确贡献，保留矩形 source 及重叠支撑。"""

    owners = [0] * dimension
    for sector, (offset, count) in enumerate(partition):
        owners[offset:offset + count] = [sector] * count
    merged: dict[Layout, dict[tuple[int, tuple[int, ...]], GaussianRational]] = {}
    for term in terms:
        sector_entries: dict[tuple[int, int], Entries] = {}
        for (row, column), value in term.items():
            if value.is_zero:
                continue
            row_sector, column_sector = owners[row], owners[column]
            row_offset, _ = partition[row_sector]
            column_offset, _ = partition[column_sector]
            sector_entries.setdefault((row_sector, column_sector), {})[
                row - row_offset, column - column_offset
            ] = value
        for (row_sector, column_sector), entries in sector_entries.items():
            rows, columns, reduced = _identity_layout(
                entries, *partition[row_sector], *partition[column_sector]
            )
            bucket = merged.setdefault(rows, {})
            for (row, column), value in reduced.items():
                position = row, columns[column]
                bucket[position] = bucket.get(position, _ZERO) + value
    blocks = []
    for rows, entries in merged.items():
        entries = {position: value for position, value in entries.items() if not value.is_zero}
        if not entries:
            continue
        columns = tuple(sorted({column for _row, column in entries}))
        column_index = {column: index for index, column in enumerate(columns)}
        matrix = acb_mat(len(rows), len(columns))
        for (row, column), value in entries.items():
            matrix[row, column_index[column]] = value.to_acb()
        blocks.append(_project(ActiveBlock(rows, columns, matrix), entries))
    return BlockResidue(dimension, tuple(blocks))


class BlockResidues(Sequence):
    """普通段读取编译块；显式 residues 索引按需返回完整 Acb 矩阵。"""

    def __init__(self, operators: Sequence[BlockResidue]):
        self.operators = tuple(operators)
        dimension = self.operators[0].dimension if self.operators else 0
        full_layout = tuple((i,) for i in range(dimension))
        slots = {full_layout: 0}
        grouped: dict[Layout, dict[int, list[tuple[int, ActiveBlock]]]] = {}
        for pole, operator in enumerate(self.operators):
            for block in operator.blocks:
                slot = slots.setdefault(block.columns, len(slots))
                grouped.setdefault(block.rows, {}).setdefault(pole, []).append((slot, block))
        self.ordered_rows = tuple(row for rows in grouped for row in rows) == full_layout
        row_plans: list[list[tuple[int, int, int]]] = [[] for _ in range(dimension)]
        for group_index, rows in enumerate(grouped):
            for row, destinations in enumerate(rows):
                for spectator, destination in enumerate(destinations):
                    row_plans[destination].append((group_index, row, spectator))
        self.row_plans = tuple(tuple(plan) for plan in row_plans)
        self._sum_vectors: dict[int, acb_mat] = {}
        # 仅复用已有输入槽，避免为恢复上阶状态另行打包输出行。
        groups = []
        self._batches = {}
        for rows, by_pole in grouped.items():
            direct = len(by_pole) == 1 and all(
                len(self.row_plans[i]) == 1 for row in rows for i in row)
            output_slot = slots.get(rows) if direct else None
            batch = _batch(tuple(by_pole.items()))
            if batch is not None:
                self._batches[len(groups)] = batch
            groups.append((output_slot, tuple(
                (pole, [(slot, block.matrix) for slot, block in sources])
                for pole, sources in by_pole.items()
            )))
        self.pole_groups = tuple(groups)
        self.pack_layouts = tuple((layout, all(len(row) == 1 for row in layout))
                                  for layout in tuple(slots)[1:])

    def __len__(self) -> int:
        return len(self.operators)

    def __getitem__(self, index):
        if isinstance(index, slice):
            return tuple(operator.to_dense() for operator in self.operators[index])
        return self.operators[index].to_dense()

    def solution_coefficients(
        self, initial: acb_mat, order: int, offsets: Sequence[acb],
        polynomial: Sequence[acb_mat],
    ) -> list[acb_mat]:
        """按输出状态递推，整块共享打包并在累计完成后写回完整解。"""

        dimension, rhs_count = initial.nrows(), initial.ncols()
        zero = acb_mat(dimension, dimension)
        polynomial_terms = tuple(
            (degree, matrix) for degree, matrix in enumerate(polynomial)
            if not (matrix == zero)
        )
        fast_rows = os.environ.get("FH_BLOCK_ASSEMBLY", "1") == "1"
        solution = [acb_mat(initial)]
        states = [[None] * len(actions) for _, actions in self.pole_groups]
        # 仅 dlog：中心变化时重建 D，所有阶次共享；跨中心只复用 U、V 和布局。
        batches = {}
        if not polynomial_terms and order > 0 and self._batches:
            inverses = {}
            for index, (slot, left, right, poles) in self._batches.items():
                scale = acb_mat(len(poles), len(poles))
                for i, pole in enumerate(poles):
                    if pole not in inverses:
                        inverses[pole] = acb(1) / offsets[pole]
                    scale[i, i] = inverses[pole]
                batches[index] = slot, left, right, scale
        flat_inputs = ()
        if rhs_count == 1 and fast_rows and not self.ordered_rows:
            flat_inputs = tuple((len(layout), len(layout[0]), tuple(i for row in layout for i in row))
                                for layout, _ in self.pack_layouts)
        for degree in range(order):
            current = solution[-1]
            packed = [current]
            if flat_inputs:
                values = current.entries()
                for m, n, indices in flat_inputs:
                    packed.append(acb_mat(m, n, [values[i] for i in indices]))
            elif self.pack_layouts:
                table = current.table()
                for layout, single in self.pack_layouts:
                    if single:
                        packed.append(acb_mat([table[i] for i, in layout]))
                    else:
                        packed.append(acb_mat([[entry for i in row for entry in table[i]]
                                               for row in layout]))
            divisor = acb(degree + 1)
            group_tables = []
            for group_index, (output_slot, actions) in enumerate(self.pole_groups):
                if group_index in batches:
                    # Z_n = D (Z_{n-1} - V Y_n)，U Z_n 在原行组内求和。
                    slot, left, right, scale = batches[group_index]
                    rhs = right * packed[slot]
                    previous = states[group_index][0]
                    state = scale * (-rhs if previous is None else previous - rhs)
                    states[group_index][0] = state
                    accumulated = left * state
                    group_tables.append(
                        accumulated.table() if fast_rows else (accumulated / divisor).table()
                    )
                    continue
                # 有多项式贡献时 n Y_n 不再等于单极点状态。
                if polynomial_terms:
                    output_slot = None
                accumulated = None
                for j, (pole, sources) in enumerate(actions):
                    slot, matrix = sources[0]
                    rhs = matrix * packed[slot]
                    for slot, matrix in sources[1:]:
                        rhs += matrix * packed[slot]
                    # 单一括号行的上阶右端就是 n Y_n，无需额外保存。
                    previous = states[group_index][j]
                    if output_slot is not None and degree:
                        previous = packed[output_slot] * degree
                    state = (-rhs if previous is None else previous - rhs) / offsets[pole]
                    if output_slot is None:
                        states[group_index][j] = state
                    accumulated = state if accumulated is None else accumulated + state
                group_tables.append(
                    accumulated.table() if fast_rows else (accumulated / divisor).table()
                )
            total = (self._assemble_rows(group_tables, rhs_count, fast_rows)
                     if group_tables else acb_mat(dimension, rhs_count))
            for power, matrix in polynomial_terms:
                if power > degree:
                    break
                term = matrix * solution[degree - power]
                total += term if fast_rows else term / divisor
            solution.append(total / divisor if fast_rows else total)
        return solution

    def _assemble_rows(self, group_tables, rhs_count, fast_rows):
        """按物理行序还原旁观指标并汇总重叠行；对照路线已在块内除阶数。"""
        if fast_rows and self.ordered_rows:
            return acb_mat([row for block in group_tables for row in block])
        if fast_rows and rhs_count == 1:
            # 单列时旁观下标就是列号，重叠行仍按原顺序逐项相加。
            values = []
            for plan in self.row_plans:
                if not plan:
                    values.append(acb(0))
                    continue
                group, row, spectator = plan[0]
                value = group_tables[group][row][spectator]
                for group, row, spectator in plan[1:]:
                    value += group_tables[group][row][spectator]
                values.append(value)
            return acb_mat(len(values), 1, values)
        if fast_rows:
            next_rows = []
            for plan in self.row_plans:
                if not plan:
                    # 留数未覆盖的行在此补零，多项式另计。
                    next_rows.append([acb(0)] * rhs_count)
                    continue
                group_index, row, spectator = plan[0]
                total = group_tables[group_index][row][
                    spectator * rhs_count:(spectator + 1) * rhs_count
                ]
                for group_index, row, spectator in plan[1:]:
                    contribution = group_tables[group_index][row][
                        spectator * rhs_count:(spectator + 1) * rhs_count
                    ]
                    total = [left + right for left, right in zip(total, contribution)]
                next_rows.append(total)
            return acb_mat(next_rows)
        next_rows = []
        for plan in self.row_plans:
            if not plan:
                # 留数未覆盖的行在此补零，多项式另计。
                next_rows.append([acb(0)] * rhs_count)
                continue
            if len(plan) == 1:
                group_index, row, spectator = plan[0]
                next_rows.append(group_tables[group_index][row][
                    spectator * rhs_count:(spectator + 1) * rhs_count
                ])
                continue
            stack = acb_mat([
                group_tables[group_index][row][
                    spectator * rhs_count:(spectator + 1) * rhs_count
                ]
                for group_index, row, spectator in plan
            ])
            ones = self._sum_vectors.get(len(plan))
            if ones is None:
                ones = acb_mat([[acb(1)] * len(plan)])
                self._sum_vectors[len(plan)] = ones
            next_rows.append((ones * stack).table()[0])
        return acb_mat(next_rows)
