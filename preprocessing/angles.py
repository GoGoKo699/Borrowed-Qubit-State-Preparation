"""Integer angle tables for the complex suffix in Section 3.

Use R_P(theta) = exp(-i theta P / 2). A code j denotes 4*pi*j/2^15.
The period is two turns because the phases between branches matter.
Angles before grid rounding use units of 2^-52 radians. All divisions
that determine a branch use integers, even for very small block norms.
"""

from collections.abc import Iterator, Sequence
from math import isqrt
from operator import index


_SCALE = 1 << 52
_PI = 14148475504056881  # Nearest integer to pi * 2^52.
_GRID = 1 << 15


def _atan(r: int) -> int:
    """Arctangent of r / _SCALE in [0, 1], returned in fixed-point radians."""
    # Reduce to [0, 1/2] via atan(r) = pi/4 - atan((1-r)/(1+r)).
    reflect = 2 * r > _SCALE
    if reflect:
        r = ((_SCALE - r) * _SCALE) // (_SCALE + r)
    power = r
    total = 0
    for j in range(24):
        term = power // (2 * j + 1)
        total += -term if j % 2 else term
        power = (power * r * r) // (_SCALE * _SCALE)
    return _PI // 4 - total if reflect else total


def _atan2(y: int, x: int, *, squared: bool = False) -> int:
    """With squared=True, x and y are squared nonnegative lengths."""
    if x == y == 0:
        return 0
    small, large = sorted((abs(y), abs(x)))
    if squared:
        # floor(sqrt(floor(z))) = floor(sqrt(z)) for nonnegative z.
        ratio = isqrt((small * _SCALE * _SCALE) // large)
    else:
        ratio = (small * _SCALE) // large
    angle = _atan(ratio)
    if abs(y) > abs(x):
        angle = _PI // 2 - angle
    if x < 0:
        angle = _PI - angle
    return -angle if y < 0 else angle


def _code(angle: int) -> int:
    """Round to the nearest grid point modulo 4*pi, ties upward."""
    return ((angle * _GRID + 2 * _PI) // (4 * _PI)) % _GRID


def rotation_layers(
    samples: Sequence[tuple[int, int]], suffix_bits: int, *, paired: bool
) -> Iterator[tuple[str, int, bool, list[int]]]:
    """Yield (axis, target, paired_z, codes) in chronological order.

    Supply 2^n integer real/imaginary pairs with a common dyadic scale.
    Wire 0 is the most significant bit. Each nonzero suffix block is
    normalized implicitly. A zero block uses the all-zero basis vector.
    The paper uses min(n, 10) suffix bits or min(n, 12) with pairing.

    Codes are indexed by all bits preceding the target. With pairing and
    n >= 2, the last six layers instead use the first n-2 bits. Each
    paired_z layer is conjugated by CNOT from the penultimate wire to the
    target. The adjacent mean and difference layers commute. They permit
    the penultimate wire to serve as a returned helper during lookup.
    """
    values = [(index(a), index(b)) for a, b in samples]
    size = len(values)
    if size < 2 or size & (size - 1):
        raise ValueError("the sample length must be a power of two of at least two")
    n = size.bit_length() - 1
    suffix_bits = index(suffix_bits)
    if not 1 <= suffix_bits <= n:
        raise ValueError("the suffix length must be between one and n")

    # Compute subtree weights bottom-up. A rotation on each earlier bit
    # puts the two child norms in its cosine and sine amplitudes.
    weights = [a * a + b * b for a, b in values]
    earlier = []
    for target in reversed(range(n - suffix_bits, n)):
        angles = [2 * _atan2(weights[i + 1], weights[i], squared=True)
                  for i in range(0, len(weights), 2)]
        if target == n - 1:
            final_y = angles
        else:
            earlier.append(("Y", target, False, [_code(t) for t in angles]))
        weights = [weights[i] + weights[i + 1] for i in range(0, len(weights), 2)]
    yield from reversed(earlier)

    # For the last pair of amplitudes a,b, the two Z angles sum to
    # -2 arg(a), and the second minus the first is 2 arg(b).
    phases = [_atan2(b, a) for a, b in values]
    first_z = [-a - b for a, b in zip(phases[::2], phases[1::2])]
    last_z = [b - a for a, b in zip(phases[::2], phases[1::2])]
    for axis, angles in (("Z", first_z), ("Y", final_y), ("Z", last_z)):
        if paired and n >= 2:
            for paired_z, sign in ((False, 1), (True, -1)):
                codes = [_code((a + sign * b) // 2)
                         for a, b in zip(angles[::2], angles[1::2])]
                yield axis, n - 1, paired_z, codes
        else:
            yield axis, n - 1, False, [_code(t) for t in angles]
