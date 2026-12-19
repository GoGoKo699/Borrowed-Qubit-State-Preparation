"""From integer amplitude samples to the chronological program of §3."""

from collections.abc import Iterator, Sequence
from math import isqrt
from operator import index

from .angles import rotation_layers
from .axes import adjoint, axis_word
from .walsh import prefix_signs


def _sign(table, target, helper):
    query = ("XOR", len(table).bit_length() - 1, target, helper, table)
    return (query, ("S", target), ("S", target)) * 2


def _prefix(values, total, scale, p, s):
    """Handle all ten averaging bits. Any remaining two outputs stay idle
    except as the returned target and helper of completed sign operations.
    """
    span = 1 << s
    weights = [sum(a*a + b*b for a, b in values[i:i+span])
               for i in range(0, len(values), span)]
    norms = [isqrt((scale * scale * weight) // total) for weight in weights]
    first, second = prefix_signs(norms, scale)
    target, helper = p + 10, p + 11
    index_h = tuple(("H", j) for j in range(p, target))
    prefix_h = tuple(("H", j) for j in range(p))
    # Each block here is a self-adjoint operator, including the WHOLE
    # sign on an arbitrary target. Reverse the blocks for the adjoint.
    blocks = (index_h, prefix_h, _sign(first, target, helper), prefix_h,
              _sign(second, target, helper), index_h)
    for block in blocks:
        yield from block
    zero_index = (bytes([1]) + bytes(1023)) * (1 << p)
    yield from _sign(zero_index, target, helper)
    for block in reversed(blocks):
        yield from block
    yield from _sign(bytes([0]) + bytes([1]) * (len(first) - 1), target, helper)
    for block in blocks:
        yield from block


def _rotation(axis, target, helper, codes):
    for bit in range(15):
        table = bytes((code >> bit) & 1 for code in codes)
        if not any(table):
            continue
        if all(table):
            toggle = tuple((g, target) for g in "HSSH")
        else:
            toggle = (("XOR", len(table).bit_length() - 1, target, helper, table),)
        word = axis_word(axis, bit)
        yield from toggle
        yield from ((g, target) for g in adjoint(word))
        yield from toggle
        yield from ((g, target) for g in word)


def compile_state(samples: Sequence[tuple[int, int]], *, output_only: bool = False) -> Iterator[tuple]:
    """Yield H, S, T, t (T†), CX and exact XORs. Wire 0 is most significant.

    For 2^n amplitudes supply signed integer pairs in units of 2^(-n-15).
    Each real and imaginary part must be accurate to one unit. The norm
    check is necessary but cannot verify proximity to an unknown target.

    An XOR tuple contains width, target, helper and a byte table addressed
    by wires 0 through width-1. The helper is for the reference expansion.
    The banked layout leaves room for two or more external wires. With
    output_only=True, all gates use only the n outputs.
    """
    values = [(index(a), index(b)) for a, b in samples]
    count = len(values)
    if count < 2 or count & (count - 1):
        raise ValueError("expected 2^n amplitude pairs with n >= 1")
    n = count.bit_length() - 1
    scale = 1 << (n + 15)
    total = sum(a*a + b*b for a, b in values)
    if not (scale - count)**2 <= total <= (scale + count)**2:
        raise ValueError("sample norm incompatible with the input precision")
    s = min(n, 12 if output_only else 10)
    if n > s:
        yield from _prefix(values, total, scale, n - s, s)
    for axis, target, sandwich, codes in rotation_layers(values, s, paired=output_only):
        helper = n
        if output_only:
            helper = n - 1 if target != n - 1 else n - 2
        if sandwich:
            yield "CX", n - 2, n - 1
        yield from _rotation(axis, target, helper, codes)
        if sandwich:
            yield "CX", n - 2, n - 1
