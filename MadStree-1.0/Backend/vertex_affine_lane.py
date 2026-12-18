"""顶点车道仿射普通段安装器：从 letter 系统构造 VertexAffineSystem 并探针对表。

实现思路：包装 adapter._letters_to_system，records 缺 affine 字段或探针
对表失败时回退原 letter 系统；探针容差与 _boundary_letters_match 同口径。
"""
import json
from pathlib import Path


def install(adapter, metadata_path, eigen=None):
    """在 adapter 上安装仿射段包装；返回车道计数字典供调用方报告。

    eigen 非空时仿射段走本征基递推；蓝图缺项时回退普通仿射并打印标记。
    """

    metadata = json.loads(Path(metadata_path).read_text(encoding='utf-8'))
    original = adapter._letters_to_system
    lanes = {'segments': 0, 'affine': 0, 'fallbacks': 0, 'eigen': 0}

    def probe_match(affine, generic):
        """在段参数 0.2/0.5/0.8 处比对顶点形式与极点形式的矩阵球。"""
        from flint import acb, arb, ctx

        tolerance = arb(10) ** (-(ctx.prec // 6))
        compared = 0
        for fraction in ('0.2', '0.5', '0.8'):
            probe = acb(fraction)
            if float(generic.nearest_singularity_distance(probe)) < 0.05:
                continue
            fast = affine.affine_evaluate(probe)
            reference = generic.evaluate(probe)
            matched = True
            for row in range(generic.dimension):
                for column in range(generic.dimension):
                    difference = abs(fast[row, column] - reference[row, column])
                    scale = abs(reference[row, column]) + arb(1)
                    if not difference < tolerance * scale:
                        matched = False
                        break
                if not matched:
                    break
            if not matched:
                return False
            compared += 1
        return compared >= 2

    def specialized(letters, dimension, tensor_system, name):
        from flintnde.vertex_sectors import VertexAffineSystem

        generic = original(letters, dimension, tensor_system, name)
        lanes['segments'] += 1
        try:
            affine = VertexAffineSystem.from_letter_system(generic, metadata, eigen=eigen)
        except ValueError:
            if eigen is None:
                lanes['fallbacks'] += 1
                return generic
            # 蓝图缺项只影响本征车道：退回普通仿射而不是整段退回 letter 系统。
            print(f'FH_VERTEX_EIGEN_AFFINE_FALLBACK {name}', flush=True)
            try:
                affine = VertexAffineSystem.from_letter_system(generic, metadata)
            except ValueError:
                lanes['fallbacks'] += 1
                return generic
        if eigen is not None:
            lanes['eigen'] += 1
        if probe_match(affine, generic):
            lanes['affine'] += 1
            return affine
        lanes['fallbacks'] += 1
        print(f'FH_AFFINE_FALLBACK {name}', flush=True)
        return generic

    adapter._letters_to_system = specialized
    return lanes
