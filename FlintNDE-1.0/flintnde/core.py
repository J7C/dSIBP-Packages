"""FlintNDE 的 FLINT 数值、精度和矩阵公共接口。

本模块集中管理工作精度、列向量构造、中点重启和范数比较。高层输运与局部级数
模块只通过这些接口处理数值约定，避免各自隐式降到 binary64。
"""

from __future__ import annotations

import math
import re
from fractions import Fraction
from typing import Any

from flint import acb, acb_mat, arb, ctx, fmpq


DEFAULT_WORKING_PRECISION_DIGITS = 200

# 最近一次 configure_working_precision 请求的十进制位数；保留序列化与容差缩放都从这里取值。
_working_decimal_digits = DEFAULT_WORKING_PRECISION_DIGITS


def require_exact_keys(
    record: Any,
    expected_keys: set[str] | frozenset[str],
    field_name: str,
) -> dict[str, Any]:
    """要求 JSON 对象严格采用当前 schema，不接受缺字段或额外字段。"""

    if not isinstance(record, dict):
        raise ValueError(f"{field_name} must be an object")
    observed = set(record)
    missing = sorted(expected_keys - observed)
    unexpected = sorted(observed - expected_keys)
    if missing or unexpected:
        details = []
        if missing:
            details.append(f"it is missing the required fields {missing}")
        if unexpected:
            details.append(f"it contains the unrecognized fields {unexpected}")
        raise ValueError(
            f"The {field_name} record does not match the current schema, because "
            + " and ".join(details)
            + "; supply exactly the required fields of the current schema."
        )
    return record


def configure_working_precision(
    decimal_digits: int = DEFAULT_WORKING_PRECISION_DIGITS,
    guard_bits: int = 32,
) -> int:
    """设置 Acb 工作精度并返回实际二进制位数；缺省使用 200 位十进制精度。"""

    if decimal_digits <= 0 or guard_bits < 0:
        raise ValueError("decimal_digits must be positive and guard_bits nonnegative")
    global _working_decimal_digits
    _working_decimal_digits = decimal_digits
    ctx.prec = math.ceil(decimal_digits * math.log2(10)) + guard_bits
    return ctx.prec


def current_working_digits() -> int:
    """返回最近一次 configure_working_precision 设定的十进制工作位数。"""

    return _working_decimal_digits


def retained_serialization_digits() -> int:
    """保留数值序列化位数：跟随工作精度，与 bridge 序列化共用同一规则。"""

    return max(20, _working_decimal_digits)


def restore_working_precision_state(decimal_digits: int, precision_bits: int) -> None:
    """在 worker 进程恢复主进程设定的工作位数与二进制精度。

    spawn 出的 worker 只继承缺省模块状态；若只恢复 ``ctx.prec`` 而不恢复
    十进制位数，序列化位数会退回缺省值，与主进程配置脱钩。
    """

    global _working_decimal_digits
    if decimal_digits <= 0 or precision_bits <= 0:
        raise ValueError("decimal_digits and precision_bits must be positive")
    _working_decimal_digits = decimal_digits
    ctx.prec = precision_bits


def precision_scaled_tolerance(default_exponent: int) -> float:
    """按当前工作位数线性缩放容差，指数随 ``digits/200`` 同比放大。

    缺省 200 位工作精度时返回 ``10**(-default_exponent)``，与历史固定容差一致；
    用户提高精度请求后容差同步收紧，固定容差不得在高位数下失效。
    """

    return 10.0 ** (
        -default_exponent * _working_decimal_digits / DEFAULT_WORKING_PRECISION_DIGITS
    )


# 导入 FlintNDE 时建立确定的 200 位缺省；公开配置函数仍允许用户显式覆盖。
configure_working_precision()


def arb_ball_to_json(value: arb, decimal_digits: int) -> dict[str, Any]:
    """把 Arb 球写成保证覆盖原区间的十进制中点、半径和指数。"""

    if decimal_digits <= 0:
        raise ValueError("decimal_digits must be positive")
    midpoint, radius, exponent = value.mid_rad_10exp(decimal_digits)
    return {
        "midpoint": str(midpoint),
        "radius": str(radius),
        "exponent": int(exponent),
    }


def arb_ball_from_json(record: Any, field_name: str) -> arb:
    """从中点--半径记录恢复 Arb 球，并拒绝含混或负半径输入。"""

    require_exact_keys(record, {"midpoint", "radius", "exponent"}, field_name)
    try:
        midpoint = int(record["midpoint"])
        radius = int(record["radius"])
        exponent = int(record["exponent"])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(
            f"{field_name} must contain integer midpoint, radius and exponent"
        ) from error
    if radius < 0:
        raise ValueError(f"{field_name} radius must be nonnegative")
    return arb(f"[{midpoint}e{exponent} +/- {radius}e{exponent}]")


def exact_rational(value: Any) -> fmpq:
    """把整数、分数字符串或十进制字符串精确转换为 FLINT ``fmpq``。

    Python ``float`` 只按其十进制打印值转为有理数；需要保留输入误差时应使用 Acb
    ball，而不应把 float 传给 exact Frobenius gate。
    """

    if isinstance(value, fmpq):
        return value
    text = re.sub(r"`(?:\d+(?:\.\d*)?|\.\d+)?", "", str(value)).replace("*^", "e")
    try:
        rational = Fraction(text)
    except (ValueError, ZeroDivisionError) as error:
        # 把底层原因并入消息本身（如 Python 3.11+ 对 int<->str 转换的
        # 4300 位十进制上限），真因不再只埋在 __cause__ 里。
        raise ValueError(
            f"expected an exact rational scalar, got {value}: {error}"
        ) from error
    return fmpq(rational.numerator, rational.denominator)


def exact_to_acb(value: Any) -> acb:
    """把 exact 有理实数转换为 Acb，不经过 machine number。"""

    return acb(exact_rational(value))


def column_vector(values: list[acb | int | str]) -> acb_mat:
    """由标量列表构造 Acb 列向量。"""

    return acb_mat([[value if isinstance(value, acb) else exact_to_acb(value)] for value in values])


def identity_matrix(dimension: int) -> acb_mat:
    """构造指定维数的 Acb 单位矩阵。"""

    return acb_mat(
        [[acb(1 if row == column else 0) for column in range(dimension)] for row in range(dimension)]
    )


def acb_midpoint_matrix(matrix: acb_mat) -> acb_mat:
    """以当前高精度中点重建矩阵，控制多段输运的区间包裹膨胀。"""

    return acb_mat(
        [
            [acb(matrix[row, column].real.mid(), matrix[row, column].imag.mid()) for column in range(matrix.ncols())]
            for row in range(matrix.nrows())
        ]
    )


def _arb_maximum(values: list[arb]) -> arb:
    """范数取区间最大值，不能按中点丢弃重叠球的上界。"""
    maximum = arb(0)
    for value in values:
        maximum = maximum.max(value)
    return maximum


def vector_norm_inf(vector: acb_mat) -> arb:
    """计算 Acb 列向量的无穷范数。"""

    if vector.ncols() != 1:
        raise ValueError("vector_norm_inf requires a column vector")
    values = [abs(vector[row, 0]) for row in range(vector.nrows())]
    return _arb_maximum(values)


def matrix_norm_inf(matrix: acb_mat) -> arb:
    """计算 Acb 矩阵的最大行和范数。"""

    rows = [
        sum((abs(matrix[row, column]) for column in range(matrix.ncols())), arb(0))
        for row in range(matrix.nrows())
    ]
    return _arb_maximum(rows)


def relative_difference_inf(primary: acb_mat, reference: acb_mat) -> arb:
    """计算同维列向量或矩阵的无穷范数相对差。

    对列向量（``ncols==1``）与 :func:`vector_norm_inf` 行为一致；对多列矩阵
    使用 :func:`matrix_norm_inf` 的最大行和范数，使 batch Frobenius 输运的
    多列 snapshots 也能通过嵌入式截断认证路径。
    """

    if primary.nrows() != reference.nrows() or primary.ncols() != reference.ncols():
        raise ValueError("relative-difference dimensions do not match")
    denominator = matrix_norm_inf(reference)
    if denominator.contains(0):
        raise ZeroDivisionError("reference matrix norm contains zero")
    return matrix_norm_inf(reference - primary) / denominator
