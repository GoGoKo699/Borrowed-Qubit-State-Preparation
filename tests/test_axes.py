"""Integer interval certificates for the actual H, S, T, T† words in §3.4."""

from math import isqrt
import unittest

import numpy as np

from preprocessing.axes import adjoint, axis_word


# (l,h) encloses [l/F,h/F]. Each product rounds its lower end down and
# upper end up. No floating-point operations enter the certificate.
F = 1 << 128
ONE = (F, F)
ZERO = (0, 0)


def neg(a):
    return -a[1], -a[0]


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def half_root(a):
    # sqrt(max(0,a)/2)
    return tuple(isqrt(max(0, x) * F // 2) + i for i, x in enumerate(a))


def shrink(a):
    products = [x * y for x in a for y in half_root(ONE)]
    return min(products) // F, -(-max(products) // F)


def conjugate_x(word):
    x, y, z = ONE, ZERO, ZERO
    for gate in word:
        if gate == "H":
            x, y, z = z, neg(y), x
        elif gate == "S":
            x, y = neg(y), x
        elif gate == "T":
            x, y = shrink(add(x, neg(y))), shrink(add(y, x))
        elif gate == "t":
            x, y = shrink(add(x, y)), shrink(add(y, neg(x)))
        else:
            raise ValueError(gate)
    return x, y, z


def squared_bound(left, right):
    return sum(max(abs(x - y) for x in a for y in b)**2 for a, b in zip(left, right))


class AxisTests(unittest.TestCase):
    def test_integer_certificates(self):
        cosine, sine = neg(ONE), ZERO  # half-angle for bit 14 is pi
        for bit in reversed(range(15)):
            for axis, target in (("Z", (cosine, sine, ZERO)), ("Y", (cosine, ZERO, neg(sine)))):
                word = axis_word(axis, bit)
                self.assertLessEqual(word.count("T") + word.count("t"), 39)
                self.assertLess(squared_bound(conjugate_x(word), target), (F >> 18)**2,
                                (axis, bit))
            cosine, sine = half_root(add(ONE, cosine)), half_root(add(ONE, neg(cosine)))

    def test_full_relative_phase_and_adjoint(self):
        eye = np.eye(2, dtype=complex)
        x = eye[::-1]
        pauli = {"Z": np.diag([1, -1]), "Y": np.array([[0, -1j], [1j, 0]])}
        gates = {"H": (x + pauli["Z"]) / np.sqrt(2), "S": np.diag([1, 1j]),
                 "T": np.diag([1, np.exp(1j*np.pi/4)]), "X": x}
        gates["t"] = gates["T"].conj()
        for axis, p in pauli.items():
            for bit in range(15):
                u = axis_word(axis, bit)
                for flag in (0, 1):
                    matrix = eye
                    for gate in ("X"*flag + adjoint(u) + "X"*flag + u):
                        matrix = gates[gate] @ matrix
                    phi = flag * 2 * np.pi * (1 << bit) / 32768
                    goal = np.cos(phi) * eye - 1j * np.sin(phi) * p
                    self.assertLess(np.linalg.norm(matrix-goal, 2), 2**-18 if flag else 1e-12)
