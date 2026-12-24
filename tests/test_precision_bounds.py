"""Finite checks of the lower tail and the one-qubit lattice obstruction."""

from itertools import product
from math import comb, isqrt, log, sqrt
import unittest


class PrecisionBoundsTests(unittest.TestCase):
    def test_smallest_fraction_of_layer_exponents(self):
        # Each site contributes -1, 0, 0, 1. The generating function of
        # their sum is x^-h (1+x)^(2h). Spectators repeat every value.
        for h in range(1, 81):
            multiplicities = [comb(2 * h, j) for j in range(2 * h + 1)]
            for initialized in range(1, h + 1):
                rank = 4 ** (h - initialized)
                remaining, total = rank, 0
                for j, count in enumerate(multiplicities):
                    take = min(count, remaining)
                    total += take * (j - h)
                    remaining -= take
                    if not remaining:
                        break
                bound = min(h, sqrt(initialized * h * log(4)))
                self.assertGreaterEqual(total / rank, -bound - 1e-12, (h, initialized))

    def test_minor_allowances_for_two_reflections(self):
        # Section 13.6. A borrowed spectator multiplies both the rank
        # bound and each layer multiplicity by four, so take b=0.
        for n in (16, 17, 32, 63, 128, 255, 488, 489, 512):
            q = (n+2)//2 + 30
            exponent = 2 * (8*q - 4 + n)
            self.assertLessEqual(exponent, 10*n + 488)
            # Count exponents at least n/4 exactly, then use symmetry
            # for complementary minors.
            threshold = (n+3)//4
            upper_tail = sum(comb(2*n, i) for i in range(n+threshold, 2*n+1))
            self.assertGreaterEqual(upper_tail, 4 * 2**n)
            if n >= 488:
                self.assertLessEqual(exponent, 44 * threshold)

    def test_nonzero_quadratic_norm_for_one_third(self):
        # z = (c+d sqrt(2))/sqrt(2)^m. Both embeddings are bounded by
        # one iff |c| + sqrt(2)|d| <= sqrt(2^m). Test this using integers.
        for m in range(14):
            radius = isqrt(1 << m)
            values = range(-radius, radius + 1)
            unit = 1 << (m // 2)
            for c, d in product(values, repeat=2):
                slack = (1 << m) - c*c - 2*d*d
                if slack < 0 or slack**2 < 8*c*c*d*d:
                    continue
                # Coefficients of sqrt(2)^m (3z - 1).
                a = 3*c - (unit if m % 2 == 0 else 0)
                b = 3*d - (unit if m % 2 else 0)
                self.assertGreaterEqual(abs(a*a - 2*b*b), 1, (m, c, d))
