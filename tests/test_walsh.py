"""Independent integer checks of Section 3.2 sign selection and table layout."""

from itertools import product
from random import Random
import unittest

from preprocessing.walsh import _shift, prefix_signs, sign_column


def dense_walsh(values):
    """Compute each row directly from the defining Walsh character."""
    return [sum(-value if (i & j).bit_count() % 2 else value
                for j, value in enumerate(values))
            for i in range(len(values))]


class WalshTests(unittest.TestCase):
    def check_column(self, residual):
        size = len(residual)
        first, second, column = sign_column(residual)
        for signs in (first, second):
            self.assertEqual(len(signs), size)
            self.assertTrue(set(signs) <= {-1, 1})
        spectrum = dense_walsh([s * x for s, x in zip(second, residual)])
        norm2 = sum(x * x for x in residual)
        self.assertLessEqual(sum(x**4 for x in spectrum), 3 * size * norm2**2)
        self.assertEqual(first, [1 if x >= 0 else -1 for x in spectrum])
        self.assertEqual(column, [s * x for s, x in zip(second, dense_walsh(first))])
        self.assertEqual(sum(x * x for x in column), size**2)
        overlap = sum(x * y for x, y in zip(column, residual))
        self.assertEqual(overlap, sum(abs(x) for x in spectrum))
        self.assertGreaterEqual(3 * overlap**2, size**2 * norm2)

    def test_each_shift_bit_minimizes_the_conditional_mean(self):
        rng = Random(1729)
        for size in (1, 2, 4, 8, 16, 32):
            for _ in range(8):
                a, b = ([rng.randrange(-10, 11) for _ in range(size)] for _ in range(2))
                costs = [sum(a[j]**2 * b[j ^ t]**2 for j in range(size))
                         for t in range(size)]
                shift = _shift(a, b)
                self.assertLessEqual(size * costs[shift], sum(costs))
                # The two candidate prefixes have equally many completions.
                low, high = 0, size
                while high - low > 1:
                    mid = (low + high) // 2
                    if sum(costs[low:mid]) <= sum(costs[mid:high]):
                        high = mid
                    else:
                        low = mid
                self.assertEqual(shift, low)

    def test_all_small_ternary_residuals(self):
        for size in (1, 2, 4, 8):
            for vector in product((-1, 0, 1), repeat=size):
                self.check_column(vector)

    def test_large_integers_and_nontrivial_shifts(self):
        rng = Random(314159)
        for size in (16, 32, 64, 128, 256):
            vector = [rng.randrange(-(1 << 120), 1 << 120) for _ in range(size)]
            self.check_column(vector)
            self.check_column([1] * size)
        self.assertEqual(sign_column([0] * 8), ([1] * 8, [1] * 8, [8] + [0] * 7))

    def test_replay_all_1024_columns_from_output_bytes(self):
        for norms, scale in [([1], 1), ([0, 1], 1), ([2458, 3277, 0, 0], 4096),
                             ([1024] * 16, 4096)]:
            size = len(norms)
            tables = prefix_signs(norms, scale)
            for table in tables:
                self.assertIsInstance(table, bytes)
                self.assertEqual(len(table), 1024 * size)
                self.assertTrue(set(table) <= {0, 1})
            r = [512 * size * x for x in norms]
            for j in range(1024):
                first, second = ([1 - 2 * bit for bit in table[j::1024]] for table in tables)
                column = [s * x for s, x in zip(second, dense_walsh(first))]
                overlap = sum(x * y for x, y in zip(column, r))
                self.assertGreaterEqual(overlap, 0)
                self.assertGreaterEqual(3 * overlap**2, size**2 * sum(x * x for x in r))
                r = [x - scale * y for x, y in zip(r, column)]
            self.assertLessEqual(sum(x * x for x in r), (size * scale)**2)

    def test_invalid_inputs_and_residual_guard(self):
        for values in ([], [1, 2, 3]):
            with self.assertRaises(ValueError):
                sign_column(values)
        with self.assertRaises(TypeError):
            sign_column([0.5, 1])
        with self.assertRaises(ValueError):
            prefix_signs([1, -1], 1)
        for scale in (0, -2, 3):
            with self.assertRaises(ValueError):
                prefix_signs([1], scale)
        with self.assertRaisesRegex(ValueError, "residual"):
            prefix_signs([3], 1)
