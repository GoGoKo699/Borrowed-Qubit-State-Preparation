"""Deterministic sign selection for the equal-weight prefix in Section 3.2.

All transforms are unnormalized and all arithmetic uses Python integers.
For D inputs of at most L bits, one column takes O(D log(2D)) arithmetic
operations on O(L + log D) bit integers and O(D) temporary integers.
"""

from collections.abc import Sequence
from operator import index


_COLUMNS = 1 << 10


def _vector(values):
    result = [index(x) for x in values]
    if not result or len(result) & (len(result) - 1):
        raise ValueError("the vector length must be a positive power of two")
    return result


def _walsh(values):
    result = values.copy()
    stride = 1
    while stride < len(result):
        for start in range(0, len(result), 2 * stride):
            for j in range(start, start + stride):
                x, y = result[j], result[j + stride]
                result[j], result[j + stride] = x + y, x - y
        stride *= 2
    return result


def _energy_levels(values):
    """At level l, group squared entries by their l most significant index bits."""
    levels = [[x * x for x in values]]
    while len(levels[-1]) > 1:
        row = levels[-1]
        levels.append([row[i] + row[i + 1] for i in range(0, len(row), 2)])
    levels.reverse()
    return levels


def _shift(a, b):
    """Choose t with sum_i a[i]^2 b[i xor t]^2 at most its uniform average."""
    prefix = 0
    left, right = _energy_levels(a), _energy_levels(b)
    for level in range(1, len(left)):
        # The conditional mean is the bucket dot product divided by bucket
        # size. Both candidate prefixes have the same divisor. Ties go to 0.
        x, y = left[level], right[level]
        even = 2 * prefix
        cost0 = sum(value * y[i ^ even] for i, value in enumerate(x))
        cost1 = sum(value * y[i ^ (even + 1)] for i, value in enumerate(x))
        prefix = even + int(cost1 < cost0)
    return prefix


def _balance(values):
    """Return signs s and W(s * values), where W is the unnormalized Walsh matrix."""
    if len(values) == 1:
        return [1], values
    half = len(values) // 2
    left, a = _balance(values[:half])
    right, b = _balance(values[half:])
    t = _shift(a, b)
    # Modulate the right input by a Walsh character to shift its output by t.
    for i in range(half):
        if (i & t).bit_count() % 2:
            right[i] = -right[i]
    plus = [x + b[i ^ t] for i, x in enumerate(a)]
    minus = [x - b[i ^ t] for i, x in enumerate(a)]
    return left + right, plus + minus


def sign_column(residual: Sequence[int]) -> tuple[list[int], list[int], list[int]]:
    """Select one column for a signed integer residual of power-of-two length D.

    Return the two sign diagonals B1, B2 as lists of ±1 and the integer
    numerator D*a of the unit column a = B2 H B1 H |0>, with H normalized.
    The overlap with the residual is at least its Euclidean norm divided
    by sqrt(3). Zero entries of the signed transform receive sign +1.
    """
    second, spectrum = _balance(_vector(residual))
    first = [1 if x >= 0 else -1 for x in spectrum]
    column = [s * x for s, x in zip(second, _walsh(first))]
    return first, second, column


def prefix_signs(norms: Sequence[int], scale: int) -> tuple[bytes, bytes]:
    """Build both prefix sign tables for rounded block norms norms[x] / scale.

    The D numerators are nonnegative integers, D and scale positive powers
    of two. Supply approximations to the block norms of a unit vector.
    Each table has 1024*D bytes. Byte 1024*x + j is 1 for a negative sign
    at prefix x in column j, and 0 for a positive sign. The final residual
    must have norm at most one in the original units. A larger residual
    raises ValueError. The 1024 iterations cost O(1024 D log(2D)) integer
    operations, with bit lengths logarithmic in D and the input magnitudes.
    """
    rounded = _vector(norms)
    if any(x < 0 for x in rounded):
        raise ValueError("block norms must be nonnegative")
    scale = index(scale)
    if scale <= 0 or scale & (scale - 1):
        raise ValueError("scale must be a positive power of two")
    size = len(rounded)
    # In these integer units a unit residual has norm D * scale.
    residual = [size * (_COLUMNS // 2) * x for x in rounded]
    first = bytearray(size * _COLUMNS)
    second = bytearray(size * _COLUMNS)
    for j in range(_COLUMNS):
        b1, b2, numerator = sign_column(residual)
        for x in range(size):
            first[_COLUMNS * x + j] = b1[x] < 0
            second[_COLUMNS * x + j] = b2[x] < 0
            residual[x] -= scale * numerator[x]
    if sum(x * x for x in residual) > (size * scale) ** 2:
        raise ValueError("final prefix residual exceeds the unit norm bound")
    return bytes(first), bytes(second)
