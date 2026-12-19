"""Reversible addition and signed shifts, with the low bit first in each word."""

from itertools import product, zip_longest
import unittest

import numpy as np


def carry_ladder(start, end, width):
    """Recurse on disjoint subwords, then add the missing cross-boundary carries."""
    if end - start <= 1:
        return []
    mid = (start + end) // 2
    left = carry_ladder(start, mid, width)
    right = carry_ladder(mid, end, width)
    levels = [a + b for a, b in zip_longest(left, right, fillvalue=[])]
    last = mid - 1
    # A target j reads the last bit of the left subword and B[last:j].
    levels.append([(j, (last, *range(width + last, width + j))) for j in range(mid, end)])
    return levels


def adder_layers(width, carries):
    """Each entry toggles a target by the AND of the listed controls."""
    wall = [(width + i, (i,)) for i in range(1, width)]
    differences = [[(i, (i - 1,))] for i in reversed(range(2, width))]
    flips = [(width + i, ()) for i in range(1, width - 1)]
    final = [(width, (0,)), *wall]
    return [
        wall, *differences, *carries, wall, flips, *reversed(carries), flips,
        *reversed(differences), final,
    ]


def apply_layers(layers, wires):
    for layer in layers:
        for target, controls in layer:
            value = np.ones_like(wires[target])
            for source in controls:
                value &= wires[source]
            wires[target] ^= value


class ClockArithmeticTests(unittest.TestCase):
    def test_ladder_depth_and_disjoint_parallel_updates(self):
        for width in range(1, 34):
            with self.subTest(width=width):
                carries = carry_ladder(0, width, width)
                self.assertEqual(len(carries), (width - 1).bit_length())
                for layer in adder_layers(width, carries):
                    targets = {target for target, _ in layer}
                    self.assertEqual(len(targets), len(layer))
                    for _, controls in layer:
                        self.assertTrue(targets.isdisjoint(controls))

    def test_modular_adder_and_reversed_layers_on_all_word_pairs(self):
        for width in range(1, 10):
            with self.subTest(width=width):
                modulus = 1 << width
                columns = np.arange(modulus**2, dtype=np.uint32)
                a, b = columns % modulus, columns // modulus

                def bits(values):
                    return np.array([(values >> i) & 1 for i in range(width)], dtype=np.uint8)

                initial = np.vstack((bits(a), bits(b)))
                wires = initial.copy()
                layers = adder_layers(width, carry_ladder(0, width, width))
                apply_layers(layers, wires)
                np.testing.assert_array_equal(wires[:width], initial[:width])
                np.testing.assert_array_equal(wires[width:], bits((a + b) % modulus))
                apply_layers(reversed(layers), wires)
                np.testing.assert_array_equal(wires, initial)

    def test_signed_power_phase_and_arbitrary_high_bit_return(self):
        for width in range(1, 7):
            modulus = 1 << width
            half = modulus // 2
            for z, power, high in product(range(half), range(modulus), range(2)):
                before = z + half * high
                after = (before + power) % modulus
                sign = (high ^ (after // half)) * half
                self.assertEqual((after - power) % modulus, before)
                self.assertEqual(sign, ((z + power) // half % 2) * half)
                dest = (z + power) % half
                for key in range(1, modulus, 2):
                    self.assertEqual(
                        (-key * z + sign) % modulus,
                        (-key * dest + key * power) % modulus,
                    )
