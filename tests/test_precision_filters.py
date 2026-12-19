"""Dyadic componentwise bounds and two-filter state preparation.

The sign recursion is the existing integer implementation. Rotation
angles here are continuous or rounded, with no word synthesis assumed.
"""

from math import isqrt, pi, sqrt
import unittest

import numpy as np

from preprocessing.walsh import _balance, _walsh


def rotation(angles, grid, axis="Y"):
    if grid:
        angles = np.rint(angles / grid) * grid
    c, s = np.cos(angles / 2), np.sin(angles / 2)
    if axis == "Y":
        return np.array([[c, -s], [s, c]]).transpose(2, 0, 1)
    zero = np.zeros_like(c)
    return np.array([[c - 1j*s, zero], [zero, c + 1j*s]]).transpose(2, 0, 1)


def finish_suffix(state, raw, grid):
    """Use the two filter bits and the two untouched bits as the suffix."""
    out = np.kron(state.ravel(), [1, 0, 0, 0]).astype(complex)
    for size in (8, 4, 2):
        left, right = np.linalg.norm(raw.reshape(-1, 2, size), axis=2).T
        gate = rotation(2*np.arctan2(right, left), grid)
        out = gate @ out.reshape(-1, 2, size)
    first, second = np.where(raw == 0, 0, np.angle(raw)).reshape(-1, 2).T
    left, right = abs(raw.reshape(-1, 2)).T
    for axis, angles in (("Z", -first-second), ("Y", 2*np.arctan2(right, left)),
                         ("Z", second-first)):
        # Free the penultimate bit for the lookup. Each rotation is
        # followed by a CNOT from that bit to the final bit.
        even, odd = angles.reshape(-1, 2).T
        out = out.reshape(-1, 2, 2)
        for half in ((even + odd)/2, (even - odd)/2):
            gate = rotation(half, grid, axis)
            out = np.einsum("bij,bkj->bki", gate, out)
            out[:, 1] = out[:, 1, ::-1].copy()
    return out.ravel()


class PrecisionFilterTests(unittest.TestCase):
    def envelope(self, target, bits):
        """Numerators of h and v, with denominators Q and DQ respectively."""
        size, unit = len(target), 1 << bits
        self.assertLessEqual(sum(x*x for x in target), unit**2)
        h, v = [0] * size, [0] * size
        for r in range(bits // 2 + 1):
            scale = 1 << r
            update = [3*t if abs(x)*scale < size*t*(scale+1) else 0
                      for x, t in zip(v, target)]
            if not any(update):
                break
            mass = sum(x*x for x in update)
            if r:
                self.assertLessEqual(25 * 16**r * mass, 81 * unit**2)
            signs, spectrum = _balance(update)
            limit = 20 * unit // scale
            clipped = [max(-limit, min(limit, x)) for x in spectrum]
            ideal = [x + size*s*u for x, s, u in zip(v, signs, update)]
            h = [x + y for x, y in zip(h, clipped)]
            v = _walsh(h)
            loss = sum((x - y)**2 for x, y in zip(v, ideal))
            self.assertEqual(loss, size * sum((x-y)**2 for x, y in zip(spectrum, clipped)))
            self.assertLessEqual(loss * (80*unit)**2, 3 * (size * mass * scale)**2)
            self.assertLessEqual(max(map(abs, h)), 40*unit - limit)
        self.assertTrue(all(abs(x) >= size*t for x, t in zip(v, target)))
        return h, v

    def test_extreme_dyadic_inputs(self):
        for target, bits in [([1], 0), ([0, 1], 0), ([1]*64, 3), ([0]*128, 9),
                             ([0]*127 + [1], 511), ([1 << 200, 1, 0, 11], 201),
                             ([1 << (250-j) for j in range(128)], 251)]:
            with self.subTest(size=len(target), bits=bits):
                self.envelope(target, bits)

    def test_clipping_and_second_round_by_frequency_classes(self):
        # D = Q = 2^40. Use explicit signs satisfying the moment bound
        # to force a clip. Keep only distinct amplitudes and multiplicities.
        root = 1 << 20
        d = root**2
        small, large = 256, d//4 + 256
        mass = large**2 + (d-1)*small**2
        self.assertLessEqual(mass, d**2)
        # All first-round signs positive. Only frequency zero clips.
        peak, rest = 3*(large + (d-1)*small), 3*(large - small)
        self.assertLessEqual(peak**4 + (d-1)*rest**4, 3*d*(9*mass)**2)
        limit = 20*d
        self.assertGreater(peak, limit)
        self.assertLess(rest, limit)
        v0, other = limit + (d-1)*rest, limit - rest
        self.assertGreaterEqual(2*v0, 3*d*large)
        self.assertLess(2*other, 3*d*small)
        self.assertLessEqual(400*(d-1)*small**2, 9*d**2)
        self.assertLessEqual(d*(limit-peak)**2 * 80**2, 3*(9*mass)**2)
        # The signs (-1)^(x dot y) on two 20-bit halves transform to
        # themselves times root. Remove index zero from the correction.
        positive = (d + root)//2
        plus, minus = 3*small*(root-1), -3*small*(root+1)
        fourth = positive*plus**4 + (d-positive)*minus**4
        self.assertLessEqual(fourth, 3*d*(9*(d-1)*small**2)**2)
        self.assertLessEqual(max(abs(plus), abs(minus)), 10*d)
        self.assertGreaterEqual(4*v0, 5*d*large)
        for sign in (-1, 1):
            self.assertGreaterEqual(4*abs(other + sign*3*d*small), 5*d*small)

    def check_filters(self, target, n, k, grid):
        size, bits = 1 << (n - 4), n + k + 12
        unit = 1 << bits
        raw = np.rint(unit*target.real) + 1j*np.rint(unit*target.imag)
        weights = [sum(int(z.real)**2 + int(z.imag)**2 for z in block)
                   for block in raw.reshape(size, 16)]
        total = sum(weights)
        norms = [isqrt(w * unit**2 // total) for w in weights]
        h, v = self.envelope(norms, bits)
        direction = np.array(norms, float) / np.linalg.norm(norms)
        amplitude = np.sin(pi / 130)
        first = np.array(h) / (40 * unit)
        second = np.zeros(size)
        values = np.array(v) / (size * unit)
        np.divide(40 * amplitude * direction, values, out=second, where=values != 0)
        self.assertLess(max(abs(second)), 1)
        left = np.kron(rotation(2*np.arccos(first), grid), np.eye(2))
        right = np.kron(np.eye(2), rotation(2*np.arccos(second), grid))
        f = np.array([[(-1)**((i & j).bit_count()) for i in range(size)]
                      for j in range(size)]) / sqrt(size)

        def apply(state, adjoint=False):
            if adjoint:
                state = f @ np.einsum("dji,dj->di", right, state)
                return f @ np.einsum("dji,dj->di", left, state)
            state = f @ np.einsum("dij,dj->di", left, f @ state)
            return np.einsum("dij,dj->di", right, state)

        start = np.zeros((size, 4))
        start[0, 0] = 1
        state = apply(start)
        if not grid:
            np.testing.assert_allclose(state[:, 0], amplitude*direction, rtol=0, atol=1e-13)
        for _ in range(32):
            state[:, 0] *= -1
            state = -apply(state, adjoint=True)
            state[0, 0] *= -1
            state = apply(state)
        if not grid:
            desired = np.zeros_like(state)
            desired[:, 0] = direction
            self.assertLess(np.linalg.norm(state - desired), 1e-12)
        # Feed every output row to the suffix, including residual leakage.
        actual = finish_suffix(state, raw, grid)
        self.assertLess(np.linalg.norm(actual - target), 2.**-k)

    def test_literal_phase_after_32_steps_and_four_bit_suffix(self):
        rng = np.random.default_rng(199)
        for n in (5, 7, 9):
            dense = rng.normal(size=1 << n) + 1j*rng.normal(size=1 << n)
            sparse = dense * (rng.random(1 << n) < .15)
            sparse[-1] = 1j
            basis = np.zeros_like(dense)
            basis[-3] = np.exp(-2.92j)
            tiny = dense * np.geomspace(1, 1e-14, 1 << n)
            for case, values in enumerate((dense, sparse, tiny, basis)):
                target = values / np.linalg.norm(values)
                for k in (6, 12, 18):
                    for grid in (0., 2.**(-k-16)):
                        with self.subTest(n=n, k=k, grid=grid, case=case):
                            self.check_filters(target, n, k, grid)


class CoherentLoadingTests(unittest.TestCase):
    def test_one_payload_bit_with_a_superposed_address(self):
        # The low address bit is absent from each rotation table.
        # Its CNOTs must restore it without altering any relative phase.
        rng = np.random.default_rng(151)
        rows = rng.normal(size=(8, 2)) + 1j*rng.normal(size=(8, 2))
        rows[:4] = [[-1, 0], [0, -1j], [1, 1j], [-1, -1j]]
        rows /= np.linalg.norm(rows, axis=1, keepdims=True)
        alpha, beta = np.where(rows == 0, 0, np.angle(rows)).T
        theta = 2*np.arctan2(abs(rows[:, 1]), abs(rows[:, 0]))
        # Reference amplitudes in each row may be distinct.
        address = rng.normal(size=(8, 3)) + 1j*rng.normal(size=(8, 3))
        address /= np.linalg.norm(address)
        data = np.zeros((8, 2, 3), complex)
        data[:, 0] = address
        for axis, angles in (("Z", -alpha-beta), ("Y", theta), ("Z", beta-alpha)):
            even, odd = angles[::2], angles[1::2]
            for half in ((even + odd)/2, (even - odd)/2):
                table = rotation(half, 0, axis)
                data = (table[:, None] @ data.reshape(4, 2, 2, 3)).reshape(8, 2, 3)
                data[1::2] = data[1::2, ::-1].copy()
        expected = rows[:, :, None] * address[:, None, :]
        np.testing.assert_allclose(data, expected, rtol=0, atol=1e-14)
