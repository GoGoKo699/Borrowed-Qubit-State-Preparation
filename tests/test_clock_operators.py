"""Check ratio projectors exactly and replay a windowed read in the Fourier basis."""

from itertools import product
import unittest

import numpy as np


def eye(n):
    return np.eye(n, dtype=np.int64)


def shift(size, power, signed=True):
    wraps, dest = np.divmod(np.arange(size) + power, size)
    out = eye(size)[:, dest]
    return out * (1 - 2 * (wraps % 2)) if signed else out


def scaled_projectors(modulus, signed):
    """Each matrix is the modulus times a ratio projector, with integer entries."""
    half = modulus // 2
    n = half if signed else modulus
    return [
        sum(np.kron(shift(n, j, signed), shift(half, -j * u)) for j in range(modulus))
        for u in range(modulus)
    ]


class ClockProjectorTests(unittest.TestCase):
    def test_orthogonal_resolution_for_both_numerator_types(self):
        for modulus, signed in product((2, 4, 8), (True, False)):
            with self.subTest(modulus=modulus, signed=signed):
                blocks = scaled_projectors(modulus, signed)
                np.testing.assert_array_equal(sum(blocks), modulus * eye(len(blocks[0])))
                for u, left in enumerate(blocks):
                    np.testing.assert_array_equal(left, left.T)
                    if signed and u % 2 == 0:
                        self.assertFalse(left.any())
                    for v, right in enumerate(blocks):
                        np.testing.assert_array_equal(left @ right, modulus * (u == v) * left)

    def test_consecutive_edges_commute_and_multiply_to_root_ratio(self):
        for modulus in (2, 4, 8):
            half = modulus // 2
            edges = scaled_projectors(modulus, True)
            root = np.kron(shift(half, 1), eye(half**2))
            total = np.zeros_like(root)
            for u, first in enumerate(edges):
                for v, second in enumerate(edges):
                    left = np.kron(first, eye(half))
                    right = np.kron(eye(half), second)
                    branch = left @ right
                    np.testing.assert_array_equal(branch, right @ left)
                    last = np.kron(eye(half**2), shift(half, u * v))
                    np.testing.assert_array_equal(last @ branch, root @ branch)
                    total += branch
            np.testing.assert_array_equal(total, modulus**2 * eye(half**3))

    def test_comparison_on_all_counter_reference_and_old_output_columns(self):
        for modulus in (2, 4, 8):
            half = modulus // 2
            blocks = scaled_projectors(modulus, False)
            xor = [eye(modulus)[:, np.arange(modulus) ^ u] for u in range(modulus)]
            read = sum(np.kron(p, x) for p, x in zip(blocks, xor))
            size = modulus * half * modulus
            np.testing.assert_array_equal(read.T @ read, modulus**2 * eye(size))
            for delta in range(modulus):
                with self.subTest(modulus=modulus, delta=delta):
                    aligned = sum(
                        np.kron(np.kron(np.diag(eye(modulus)[j]), shift(half, j * delta)),
                                eye(modulus))
                        for j in range(modulus)
                    )
                    # Both visits to the ratio read carry one factor of the modulus.
                    actual = aligned.T @ read.T @ aligned @ read
                    expected = modulus * sum(
                        np.kron(p, xor[u ^ ((u - delta) % modulus)])
                        for u, p in enumerate(blocks)
                    )
                    np.testing.assert_array_equal(actual, expected)
                    np.testing.assert_array_equal(actual.T @ actual, modulus**4 * eye(size))
                    if delta == 0:
                        np.testing.assert_array_equal(actual, modulus**2 * eye(size))
                    else:
                        # A nonzero displacement cannot leave any output label fixed.
                        for old in range(modulus):
                            self.assertFalse(actual[old::modulus, old::modulus].any())


def bases(modulus):
    indices = np.arange(modulus)
    ordinary = np.exp((-2j * np.pi / modulus) * np.outer(indices, indices)) / np.sqrt(modulus)
    signed = np.sqrt(2) * ordinary[:modulus // 2, 1::2]
    return ordinary, signed


def high_xor(state):
    """Apply a small ratio XOR on high counter, high reference and scratch."""
    local = np.moveaxis(state, (1, 3, 6), (0, 1, 2))
    d = local.shape[0]
    basis = np.kron(*bases(d))
    labels = [a * pow(t, -1, d) % d for a, t in product(range(d), range(1, d, 2))]
    block = basis.conj().T @ local.reshape(len(labels), -1)
    block = block.reshape(len(labels), d, -1)
    dest = np.array(labels)[:, None] ^ np.arange(d)
    block = block[np.arange(len(labels))[:, None], dest]
    out = basis @ block.reshape(len(labels), -1)
    return np.moveaxis(out.reshape(local.shape), (0, 1, 2), (1, 3, 6))


def apply_windows(state, widths, inverse=False):
    """State axes are counter, reference, scratch, XOR target and input column."""
    k = sum(widths)
    starts = list(zip(np.cumsum((0,) + widths[:-1]), widths))
    for used, width in reversed(starts) if inverse else starts:
        d, n = 1 << width, k - used
        shape = (
            1 << used, d, 1 << (n - width), d // 2, 1 << (k - width),
            state.shape[2] // d, d, *state.shape[3:],
        )
        hadamard = np.ones((1, 1))
        for _ in range(width):
            hadamard = np.kron(hadamard, [[1, 1], [1, -1]]) / np.sqrt(2)
        x = state.reshape(shape)
        if inverse:
            x = x.swapaxes(1, 6)
            x = np.moveaxis(np.tensordot(hadamard, x, axes=(1, 1)), 0, 1)
        else:
            x = high_xor(x)

        # Shift the entire reference. The wrap phase depends on its full length.
        z, r, s = np.ogrid[:state.shape[0], :state.shape[1], :state.shape[2]]
        power = ((s % d) * (z % (1 << n))) << used
        wraps, dest = np.divmod(r - power if inverse else r + power, state.shape[1])
        out = np.empty_like(state)
        out[z, dest, s] = x.reshape(state.shape) * (1 - 2 * (wraps % 2))[..., None, None]
        x = out.reshape(shape)
        if inverse:
            x = high_xor(x)
        else:
            x = np.moveaxis(np.tensordot(hadamard, x, axes=(1, 1)), 0, 1)
            x = x.swapaxes(1, 6)
        state = x.reshape(state.shape)
    return state


def stored(value, widths):
    """The least significant digit goes in the highest window."""
    result = 0
    for width in widths:
        value, digit = divmod(value, 1 << width)
        result = (result << width) | digit
    return result


class ClockWindowTests(unittest.TestCase):
    def test_window_storage_scratch_reuse_and_actual_inverse(self):
        schedules = [
            (1,), (1, 1), (2,), (1, 1, 1), (1, 2), (2, 1), (3,),
            (2, 2), (3, 1), (1, 3), (2, 1, 1),
        ]
        for widths in schedules:
            with self.subTest(widths=widths):
                self.check_windows(widths)

    def check_windows(self, widths):
        m = 1 << sum(widths)
        ordinary, signed = bases(m)
        minus = np.array([[1], [-1]]) / np.sqrt(2)
        np.testing.assert_allclose(
            ordinary[:, 1::2], np.kron(minus, signed), atol=1e-13, rtol=0,
        )
        # Check every old target through three bits. Larger examples check only
        # forward storage and the inverse, avoiding a quadratic target expansion.
        targets = m if m <= 8 else 1
        cols = m * (m // 2) * targets
        initial = np.zeros((m, m // 2, 1 << max(widths), targets, cols), complex)
        initial[:, :, 0] = np.kron(np.kron(ordinary, signed), np.eye(targets)).reshape(
            m, m // 2, targets, cols,
        )
        expected = np.zeros_like(initial)
        returned = np.zeros_like(initial)
        inputs = product(range(m), range(1, m, 2), range(targets))
        for col, (a, t, old) in enumerate(inputs):
            ratio = (a * pow(t, -1, m)) % m
            expected[stored(ratio, widths), :, 0, old, col] = signed[:, t // 2]
            returned[:, :, 0, (old ^ ratio) % targets, col] = initial[:, :, 0, old, col]
        output = apply_windows(initial, widths)
        np.testing.assert_allclose(output, expected, atol=1e-13, rtol=0)
        for value in range(m):
            row = output[stored(value, widths)]
            row[:] = row[:, :, np.arange(targets) ^ (value % targets)]
        actual = apply_windows(output, widths, inverse=True)
        np.testing.assert_allclose(actual, returned, atol=1e-13, rtol=0)
