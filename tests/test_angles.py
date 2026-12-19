"""Checks of integer angle selection and literal complex suffix columns.

The replay uses the exact grid rotations numerically. Approximation by
the Clifford+T axis words is charged separately in the error calculation.
"""

from fractions import Fraction
from itertools import product
from math import atan2, pi, sqrt
from random import Random
import unittest

import numpy as np

from preprocessing.angles import _GRID, _PI, _SCALE, _atan2, _code, rotation_layers


def machin_bounds(d):
    """Rational lower and upper bounds on atan(1/d) by alternating sums."""
    lower = sum(Fraction((-1)**k, (2 * k + 1) * d**(2 * k + 1)) for k in range(24))
    return lower, lower + Fraction(1, 49 * d**49)


def replay(n, suffix_bits, layers):
    """Start each block separately from suffix zero, retaining every phase."""
    state = np.zeros(1 << n, dtype=complex)
    state[::1 << suffix_bits] = 1
    for axis, target, paired_z, codes in layers:
        # Conjugate by the actual permutation on the penultimate control.
        if paired_z:
            pairs = state.reshape(-1, 4)
            pairs[:, [2, 3]] = pairs[:, [3, 2]]
        angles = np.array(codes) * (4 * pi / _GRID)
        half = np.repeat(angles, (1 << target) // len(codes))[:, None] / 2
        view = state.reshape(1 << target, 2, -1)
        a, b = view[:, 0].copy(), view[:, 1].copy()
        if axis == "Y":
            view[:, 0] = np.cos(half) * a - np.sin(half) * b
            view[:, 1] = np.sin(half) * a + np.cos(half) * b
        else:
            view[:, 0] = np.exp(-1j * half) * a
            view[:, 1] = np.exp(1j * half) * b
        if paired_z:
            pairs[:, [2, 3]] = pairs[:, [3, 2]]
    return state.reshape(-1, 1 << suffix_bits)


class AngleTests(unittest.TestCase):
    def test_fixed_point_constants_and_error_budget(self):
        lo5, hi5 = machin_bounds(5)
        lo239, hi239 = machin_bounds(239)
        lo, hi = 16 * lo5 - 4 * hi239, 16 * hi5 - 4 * lo239
        self.assertGreater(lo * _SCALE, _PI - Fraction(1, 2))
        self.assertLess(hi * _SCALE, _PI + Fraction(1, 2))
        self.assertEqual(_GRID, 1 << 15)
        # Taylor truncation on [0, 1/2] costs less than one tick. Each
        # floored power loses at most 1 + 1/4 + ... = 4/3 ticks.
        self.assertLess(Fraction(_SCALE, 49 * 2**49), 1)
        self.assertLess(24 * (1 + Fraction(4, 3)) + 1 + 2 + 3, 64)
        self.assertLess(Fraction(132, _SCALE), Fraction(1, 1 << 44))
        # Allow a coarser pre-grid error of 2^-22 per angle and one
        # 2^-18 axis error per conditional bit in each of 17 layers.
        cost = 17 * (hi / _GRID + Fraction(1, 1 << 23) + Fraction(15, 1 << 18))
        self.assertLess(cost, Fraction(172, 65536))
        self.assertLess(Fraction(455 + 172 + 4, 65536), Fraction(1, 64))

    def test_quadrants_octants_and_small_ratios(self):
        # Exercise either side of ratio 1/2 and near both branch cuts.
        values = [0, 1, 2, 3, 1 << 200, (1 << 199) - 1, (1 << 199) + 1]
        for x, y in product(values, repeat=2):
            norm_angle = _atan2(y, x, squared=True) / _SCALE
            self.assertLess(abs(norm_angle - atan2(sqrt(y), sqrt(x))), 64 / _SCALE)
            for a, b in product((x, -x), (y, -y)):
                angle = _atan2(b, a) / _SCALE
                self.assertLess(abs(angle - atan2(b, a)), 64 / _SCALE)
        for t in (0, _PI, -_PI, 2 * _PI, -2 * _PI, 4 * _PI - 1):
            self.assertEqual(_code(t), _code(t + 4 * _PI))
        self.assertEqual(_code(2 * _PI), 1 << 14)
        self.assertEqual(_code(4 * _PI), 0)

    def check_layers(self, samples, paired):
        n = len(samples).bit_length() - 1
        suffix_bits = min(n, 12 if paired else 10)
        layers = list(rotation_layers(samples, suffix_bits, paired=paired))
        fold = paired and n >= 2
        expected = [("Y", j, False, 1 << j) for j in range(n - suffix_bits, n - 1)]
        for axis in "ZYZ":
            if fold:
                expected.extend((axis, n - 1, z, 1 << (n - 2)) for z in (False, True))
            else:
                expected.append((axis, n - 1, False, 1 << (n - 1)))
        self.assertEqual([(p, t, z, len(c)) for p, t, z, c in layers], expected)
        self.assertTrue(all(isinstance(c, int) and 0 <= c < _GRID
                            for _, _, _, codes in layers for c in codes))
        actual = replay(n, suffix_bits, layers)
        ideal = np.array([complex(a, b) for a, b in samples]).reshape(actual.shape)
        norms = np.linalg.norm(ideal, axis=1)
        ideal[norms > 0] /= norms[norms > 0, None]
        ideal[norms == 0, 0] = 1
        error = np.max(np.linalg.norm(actual - ideal, axis=1))
        self.assertLess(error, len(layers) * (pi / _GRID + 2**-23))

    def test_single_qubit_phases_and_zero_pairs(self):
        entries = [(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1),
                   (-(1 << 200), 1), (-(1 << 200), -1), (1, 1)]
        for a, b in product(entries, repeat=2):
            self.check_layers([a, b], False)
            self.check_layers([a, b], True)
            self.check_layers([a, b, b, a], True)

    def test_random_blocks_with_extreme_scales_and_zero_subtrees(self):
        rng = Random(317)
        for n in (3, 10, 11, 12, 13):
            samples = [(rng.randint(-100, 100) << rng.randrange(180),
                        rng.randint(-100, 100) << rng.randrange(180)) for _ in range(1 << n)]
            samples[:1 << (n - 1)] = [(0, 0)] * (1 << (n - 1))
            samples[-4:] = [(0, -1), (0, 0), (1, 2), (0, 1)]
            for paired in (False, True):
                self.check_layers(samples, paired)

    def test_dense_blocks_and_common_scale_invariance(self):
        rng = Random(541)
        samples = [(rng.randrange(-500, 500), rng.randrange(-500, 500)) for _ in range(8192)]
        scaled = [(a << 700, b << 700) for a, b in samples]
        for paired, width in ((False, 10), (True, 12)):
            self.check_layers(samples, paired)
            self.assertEqual(list(rotation_layers(samples, width, paired=paired)),
                             list(rotation_layers(scaled, width, paired=paired)))

    def test_invalid_shapes_and_noninteger_input(self):
        for n, suffix in [(0, 0), (1, 1), (3, 1), (4, 3), (4, 0)]:
            with self.assertRaises(ValueError):
                list(rotation_layers([(0, 0)] * n, suffix, paired=False))
        with self.assertRaises(TypeError):
            list(rotation_layers([(1.0, 0), (0, 0)], 1, paired=True))


if __name__ == "__main__":
    unittest.main()
