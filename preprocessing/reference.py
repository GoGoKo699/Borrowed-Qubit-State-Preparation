"""Stream a reference Clifford+T circuit for the compiled instruction sequence.

Each marked address uses one multi-controlled X from Section 8.7. With
width p and k marked addresses, a table takes O(k (p+1)^2) gates after
scanning its bytes. This simple expansion is for circuit-level checks.
The resource bounds in the paper use a different lookup implementation.
"""

from collections.abc import Iterable, Iterator
from operator import index


def _x(wire):
    yield "H", wire
    yield "S", wire
    yield "S", wire
    yield "H", wire


def _toffoli(controls, target, helper, inverse):
    # Section 5.1. The eight parities cancel the helper's initial value.
    yield "H", target
    operands = (*controls, target)
    for mask in (reversed(range(8)) if inverse else range(8)):
        wires = [w for j, w in enumerate(operands) if mask & (1 << j)]
        for w in wires:
            yield "CX", w, helper
        dagger = bool(mask.bit_count() % 2) ^ inverse
        yield ("t" if dagger else "T"), helper
        for w in reversed(wires):
            yield "CX", w, helper
    yield "H", target


def _mcx(controls, target, helper, inverse=False):
    if not controls:
        yield from _x(target)
    elif len(controls) == 1:
        yield "CX", controls[0], target
    elif len(controls) == 2:
        yield from _toffoli(controls, target, helper, inverse)
    else:
        split = (len(controls) + 2) // 2
        # Toggle the helper by the first conjunction. The second call
        # controls on the helper and may borrow a wire from the first group.
        a = (controls[:split], helper, target)
        b = ((helper, *controls[split:]), target, controls[0])
        if inverse:
            a, b = b, a
        yield from _mcx(*a)
        yield from _mcx(*b)
        yield from _mcx(*a, inverse=True)
        yield from _mcx(*b, inverse=True)


def _table(width, target, helper, table):
    width, target = index(width), index(target)
    if width < 0 or target < width:
        raise ValueError("XOR needs a nonnegative width and a target outside the address")
    if helper is not None:
        helper = index(helper)
        if helper < width or helper == target:
            raise ValueError("the helper must be distinct from the target and address")
    elif width >= 2:
        raise ValueError("a lookup with at least two address bits needs a helper")
    if not isinstance(table, bytes) or len(table) != 1 << width or any(x > 1 for x in table):
        raise ValueError("XOR needs one binary byte per address")

    controls = tuple(range(width))
    for label, marked in enumerate(table):
        if marked:
            flipped = [w for w in controls if not label & (1 << (width - 1 - w))]
            for w in flipped:
                yield from _x(w)
            yield from _mcx(controls, target, helper)
            for w in reversed(flipped):
                yield from _x(w)


def native_gates(program: Iterable[tuple]) -> Iterator[tuple]:
    """Yield chronological H, S, T, t (inverse T) and CX tuples.

    An instruction ('XOR', p, target, helper, table) uses the first p wires,
    most significant first. The helper may start in any state and returns
    exactly. For p below two it is unused and may be None. Native tuples
    pass through unchanged. Each XOR is its own inverse as an operator.
    """
    for instruction in program:
        name = instruction[0]
        if name == "XOR":
            yield from _table(*instruction[1:])
        elif name in ("H", "S", "T", "t", "CX"):
            yield instruction
        else:
            raise ValueError(f"unknown instruction {name!r}")
