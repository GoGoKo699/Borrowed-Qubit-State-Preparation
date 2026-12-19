"""Finite checks of paired centers, scalar programs and key removal.

The dirty test uses a two-dimensional representation of each pair of
involutions. The geometric Majorana construction is checked separately.
"""

from itertools import product
from math import pi, sqrt
import unittest

import numpy as np


I = np.eye(2)
X = I[::-1]
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
H = (X + Z) / sqrt(2)
PAULIS = (I, X, Y, Z)


def walsh(rows):
    """Apply the normalized Walsh transform on the first axis."""
    result = rows.copy(order="C")
    step = 1
    while step < len(rows):
        pairs = result.reshape(-1, 2, step, *rows.shape[1:])
        left = pairs[:, 0].copy()
        pairs[:, 0] += pairs[:, 1]
        pairs[:, 1] = left - pairs[:, 1]
        step *= 2
    return result / sqrt(len(rows))


def word(power, sign):
    first = I/2 + 1j*(sign*Y/sqrt(2) + Z/2)
    return np.linalg.matrix_power(first @ H @ first @ H, power)


def coefficients(power):
    """(A1 A2)^j = (a I + i b P)/4^j with P squared equal to 7 I."""
    a, b = 1, 0
    for _ in range(power):
        a, b = 3*a - 7*b, a + 3*b
    return a, b, 4**power


def program(value, bits):
    """Sign program for the signed numerator value over 2^bits."""
    unit = 1 << bits
    if value == -unit:
        return [1] * (bits + 2)
    return [((unit - value) >> j) & 1 for j in reversed(range(bits + 1))] + [0]


def comparison(y, threshold, width):
    if width == 1:
        return y == threshold, y < threshold
    low = width // 2
    mask = (1 << low) - 1
    eq_hi, lt_hi = comparison(y >> low, threshold >> low, width - low)
    eq_lo, lt_lo = comparison(y & mask, threshold & mask, low)
    return eq_hi & eq_lo, lt_hi ^ (eq_hi & lt_lo)


def amplify(select, start):
    """Return the initial block and all output rows of -L J L* J L."""
    rank = start.shape[1]

    def reflect(columns):
        result = columns.copy()
        result[:rank] *= -1
        return result

    first = select(start)
    inverse = select(reflect(first), adjoint=True)
    return first[:rank], -select(reflect(inverse))


class PrecisionWordTests(unittest.TestCase):
    def test_identity_shortcut_exceeds_same_box_estimate(self):
        t = np.diag([1, np.exp(1j*pi/4)])
        r = t @ H @ t
        first = r @ X @ r.conj().T @ X
        np.testing.assert_allclose(first, I/2 + 1j*(Y/sqrt(2) + Z/2), rtol=0, atol=1e-14)
        g = first @ H @ first @ H
        self.assertAlmostEqual(np.trace(g), 1.5)
        self.assertAlmostEqual(np.linalg.det(g), 1)
        # Cayley-Hamilton for a_j = 4^j tr(g^j)/2. Compare squared
        # distances by cross multiplication, without rounding the word.
        previous, a = 1, 3
        for _ in range(2, 114):
            previous, a = a, 6*a - 16*previous
        denominator = 4**113
        numerator = 2 * (denominator - a)
        self.assertGreater(256**2 * numerator, 8 * denominator)
        self.assertLess(64**2 * numerator, denominator)
        for sign in (1, -1):
            distance = np.linalg.norm(word(113, sign) - I, ord=2)
            self.assertAlmostEqual(distance, sqrt(numerator / denominator), delta=1e-12)

    def test_geometric_source_and_signed_programs(self):
        # Generate the three-wire Majorana source by the actual rotations.
        rotate = np.cos(pi/8)*np.eye(4) + 1j*np.sin(pi/8)*np.kron(Y, X)
        f = np.kron(I, rotate) @ np.kron(rotate, I)
        source = f @ np.kron(X, np.eye(4)) @ f.conj().T
        expected = (np.kron(X, np.eye(4))/sqrt(2) + np.kron(Z, np.kron(X, I))/2
                    + np.kron(Z, np.kron(Z, X))/2)
        np.testing.assert_allclose(source, expected, rtol=0, atol=1e-14)
        for mask in range(8):
            signs = [(-1)**((mask & i).bit_count()) for i in range(8)]
            altered = np.diag(signs) @ source @ np.diag(signs)
            scalar = (2*signs[4] + signs[2] + signs[1])/4
            actual = (source @ altered + altered @ source)/2
            np.testing.assert_allclose(actual, scalar*np.eye(8), rtol=0, atol=1e-14)
        for value in range(-4096, 4097):
            self.check_scalar(value, 12)

    def check_scalar(self, value, bits):
        weights = [1 << shift for shift in reversed(range(bits + 1))] + [1]
        signs = program(value, bits)
        total = sum((1 - 2*f)*w for f, w in zip(signs, weights))
        self.assertEqual(total, 2*value)
        return total / (2 << bits)

    def test_long_word_under_both_embeddings(self):
        # Central identity, 1078 letters and 1074 fractional scalar bits.
        a, b, denominator = coefficients(539)
        self.assertEqual(a*a + 7*b*b, denominator**2)
        self.assertLess(2*(denominator - a)*64**2, denominator)
        for sign in (1, -1):
            total = 16*I
            for numerator, gate in ((a-denominator, I), (b, 1j*X), (-b, 1j*Y),
                                    (b, 1j*Z), (-2*b, 1j*sign*X/sqrt(2)),
                                    (2*b, 1j*sign*Z/sqrt(2))):
                total = total + self.check_scalar(numerator, 1074)*gate
            np.testing.assert_allclose(total/32, word(539, sign)/2, rtol=0, atol=1e-12)

    def test_clean_thresholds_including_both_endpoints(self):
        for bits in range(8):
            size = 2 << bits
            y = np.arange(size)[None, :]
            threshold = np.arange(size + 1)[:, None]
            equal, less = comparison(y, threshold, bits + 2)
            np.testing.assert_array_equal(equal, y == threshold)
            np.testing.assert_array_equal(less, y < threshold)
            np.testing.assert_array_equal((1 - 2*less).sum(axis=1), size - 2*threshold[:, 0])

    def test_clean_amplification_with_all_comparison_labels(self):
        self.assertEqual(16383**2 + 2**2 + 59**2 + 242**2//2, 16384**2)
        goal = (16383*I + 1j*(2*X + 59*Y + 242*Z/sqrt(2))) / 16384
        # The first sixteen lanes are identities. On the others a zero
        # coefficient needs a balanced sign, not an identity branch.
        threshold = np.full(32, 1024)
        threshold[:16] = 0
        threshold[[16, 21, 25, 31]] -= [-1, 2, 59, 242]
        _, less = comparison(np.arange(2048), threshold[:, None], 12)
        phases = 1 - 2*less
        gates = [np.eye(4)] * 16
        for pauli in PAULIS:
            for scale in (I, H):
                for phase in (1, 1j):
                    gates.append(np.kron(scale, phase*pauli))
        lanes = np.stack(gates)

        def select(columns, adjoint=False):
            # One Walsh transform on the combined lane and label index.
            inputs = walsh(columns.reshape(-1, 4, 2)).reshape(32, 2048, 4, 2)
            ops = lanes.conj().swapaxes(1, 2) if adjoint else lanes
            outputs = np.einsum("lij,lyjk,ly->lyik", ops, inputs, phases)
            return walsh(outputs.reshape(-1, 4, 2)).reshape(-1, 2)

        start = np.zeros((32 * 2048 * 4, 2), complex)
        start[:2] = I
        block, amplified = amplify(select, start)
        np.testing.assert_allclose(block, goal/2, rtol=0, atol=1e-13)
        amplified[:2] -= goal
        self.assertLess(np.sqrt(np.sum(abs(amplified)**2)), 1e-12)

    def test_dirty_key_removal_under_both_embeddings(self):
        a, b, denominator = coefficients(113)
        self.assertEqual(a*a + 7*b*b, denominator**2)
        weights = np.zeros(32)
        weights[:16] = 1
        values = (a-denominator, b, -2*b, -b, b, 2*b)
        weights[[16, 21, 23, 25, 29, 31]] = [16*v/denominator for v in values]
        self.assertLessEqual(max(abs(weights)), 1)
        for sign in (1, -1):
            with self.subTest(embedding=sign):
                self.check_dirty_key(weights, sign)

    def check_dirty_key(self, weights, sign):
        lanes = []
        for lane, scalar in enumerate(weights):
            # Realize {X, N} = 2s I. Vary the transverse axis by lane.
            angle = 1.135 * lane
            axis = np.cos(angle)*Y + np.sin(angle)*Z
            n = scalar*X + sqrt(1 - scalar**2)*axis
            gate = I if lane < 16 else PAULIS[(lane - 16)//4]
            scale = sign*H if lane >= 16 and lane % 4 >= 2 else I
            predicate = lane >= 16 and lane % 2 == 1
            # Compute-S-uncompute acts on BOTH predicate-bit inputs.
            phase = np.diag([1j, 1] if predicate else [1, 1j])
            fixed = np.kron(scale, np.kron(phase, gate))
            for order in (X @ n, n @ X):
                lanes.append(np.kron(fixed, order))
        layers = np.stack(lanes)

        def select(columns, adjoint=False):
            inputs = walsh(columns.reshape(64, 16, -1))
            gates = layers.conj().swapaxes(1, 2) if adjoint else layers
            return walsh(gates @ inputs).reshape(columns.shape)

        start = np.zeros((1024, 4), complex)
        start[:4] = np.eye(4)
        goal = np.kron(word(113, sign), I)
        block, columns = amplify(select, start)
        np.testing.assert_allclose(block, goal/2, rtol=0, atol=1e-12)
        np.testing.assert_allclose(columns, start @ goal, rtol=0, atol=1e-12)

        # Check the full 1024-column mask via its four active columns.
        # Translating this support by XOR must cover each key exactly once.
        flip = np.kron(X, I)
        delta = flip - np.eye(4)
        mask = np.einsum("ij,kj->ik", columns @ delta, columns.conj())
        mask[:4, :4] -= goal @ delta @ goal.conj().T
        self.assertLess(np.sqrt(np.sum(abs(mask)**2)), 1e-12)

        # Apply all 256 translated masks in sequence on a joint input,
        # retaining the numerically computed columns, including leakage.
        rng = np.random.default_rng(709)
        joint = rng.normal(size=(256, 4, 3)) + 1j*rng.normal(size=(256, 4, 3))
        joint /= np.linalg.norm(joint)
        actual = (flip @ joint).reshape(1024, 3)
        for key in range(256):
            shifted = columns[np.arange(1024) ^ (4*key)]
            actual += shifted @ (delta @ (shifted.conj().T @ actual))
        expected = (goal @ flip @ goal.conj().T @ flip) @ joint
        self.assertLess(np.linalg.norm(actual.reshape(joint.shape) - expected), 1e-11)

    def test_stacked_lookup_with_two_dirty_temporary_bits(self):
        # Four blocks. Stack two 2-by-4 matrices in one 4-by-4 shear.
        # Enumerate both banks, two path bits, two temporaries and two
        # output bits, giving 4096 old strings for each table address.
        rng = np.random.default_rng(127)
        table = rng.integers(2, size=(4, 2, 2, 4), dtype=np.uint8)
        strings = np.arange(1 << 12)
        columns = ((strings >> np.arange(12)[:, None]) & 1).astype(np.uint8)
        old_y, old_x, path, old_temp, initial = np.split(columns, (2, 6, 8, 10))
        for block, row, col in product(range(4), range(2), range(4)):
            temp, result = old_temp.copy(), initial.copy()
            for toggle_y, toggle_x in product((False, True), repeat=2):
                y, x = old_y.copy(), old_x.copy()
                y[row] ^= toggle_y
                x[col] ^= toggle_x
                for leaf, matrices in enumerate(table):
                    rows = (matrices.reshape(4, 4) @ x).reshape(2, 2, -1)
                    forms = ((rows * y).sum(axis=1) & 1).astype(np.uint8)
                    first = (leaf >> 1) == (block >> 1)
                    last = (leaf & 1) == (block & 1)
                    for update in (first, False):
                        control = path[1] ^ ((path[0] ^ update) & last)
                        temp ^= forms
                        result ^= control & temp
                        temp ^= forms
                        result ^= control & temp
            np.testing.assert_array_equal(temp, old_temp)
            np.testing.assert_array_equal(result, initial ^ table[block, :, row, col, None])
