"""测试专用顶点车道入口：按 case 读取导出的 quotient/source 矩阵并复用正式协议。

dS 关联函数 dlog DE 的顶点专用递推入口；元数据由 first_point 的 vertex 车道
经 vertex_records.wl 导出为 results_test/{case}_vertex.json，case 取 FH_CASE。
"""
from pathlib import Path
import json
import os
import sys

TASK_ROOT = Path(__file__).resolve().parents[2]
VENDOR = TASK_ROOT / 'build/Vendor/FlintNDE-dS'
CASE = os.environ['FH_CASE']
METADATA = TASK_ROOT / f'results_test/{CASE}_vertex.json'
sys.path.insert(0, str(VENDOR))
import flintnde_transport as adapter
from flintnde.vertex_sectors import VertexSectorSystem
import vertex_affine_lane

metadata = json.loads(METADATA.read_text(encoding='utf-8'))
original_builder = adapter._boundary_letters_to_system
original_run = adapter._run

# 张量免逆本征车道缺省启用（顶点专用路线为缺省路线）；FH_VERTEX_EIGEN=0 显式
# 关闭用于 A/B，证书失败回退到标准顶点递推（fail-open 到已验证路线，打印标记）。
eigen_blueprint = None
if os.environ.get('FH_VERTEX_EIGEN', '1') == '1':
    from flintnde.vertex_sectors import vertex_eigen_blueprint
    try:
        eigen_blueprint = vertex_eigen_blueprint(metadata)
    except ValueError as error:
        print(f'FH_VERTEX_EIGEN_FALLBACK {error}', flush=True)
    if eigen_blueprint is None:
        print('FH_VERTEX_EIGEN_FALLBACK metadata lacks tensor/eigenDiagonal', flush=True)


def specialized(*args, **kwargs):
    return VertexSectorSystem.from_records(original_builder(*args, **kwargs), metadata,
                                           eigen=eigen_blueprint)


def run(request):
    if request['masterDigest'] != metadata['masterDigest']:
        raise ValueError('vertex test metadata does not match the requested master order')
    return original_run(request)


adapter._boundary_letters_to_system = specialized
adapter._run = run
affine_lanes = vertex_affine_lane.install(adapter, METADATA, eigen=eigen_blueprint)
if __name__ == '__main__':
    raise SystemExit(adapter.main())
