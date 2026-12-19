"""Exact displacement decoding and signed-clock alignment on arbitrary old words."""

from itertools import product
from random import Random
import unittest


def four_visit_decode(shift, monomials, word, output, rng):
    """Each monomial is an output index and a tuple of shifted input positions."""
    a = [rng.getrandbits(1 << len(bits)) for _, bits in monomials]
    b = [rng.getrandbits(1 << len(bits)) for _, bits in monomials]
    initial = word, a[:], b[:]
    visits = 0
    for displaced in (False, True, False, True):
        for j, (target, bits) in enumerate(monomials):
            mask = (1 << len(bits)) - 1
            for v in range(mask + 1):
                output ^= ((a[j] >> v) & (b[j] >> (mask ^ v)) & 1) << target
        if displaced:
            word ^= shift
            visits += 1
        for j, (_, bits) in enumerate(monomials):
            index = sum(((word >> pos) & 1) << i for i, pos in enumerate(bits))
            (b if displaced else a)[j] ^= 1 << index
        if displaced:
            word ^= shift
            visits += 1
    return output, visits, (word, a, b) == initial


class DisplacementTests(unittest.TestCase):
    def test_overlapping_monomials_share_four_source_visits(self):
        terms = [(0, (0,)), (1, (1, 2)), (0, (1, 2, 0)), (1, (0, 2)), (2, (1, 0))]
        rng = Random(160817)
        for shift, word, output in product(range(8), repeat=3):
            expected = output
            for target, bits in terms:
                if all((shift >> j) & 1 for j in bits):
                    expected ^= 1 << target
            self.assertEqual(
                four_visit_decode(shift, terms, word, output, rng), (expected, 4, True),
            )

    def test_block_products_with_incomplete_final_block(self):
        rng = Random(2317)
        for bits, width in ((1, 1), (3, 2), (4, 2), (5, 2), (5, 3), (6, 1), (7, 3)):
            blocks = (bits + width - 1) // width
            radix = 1 << width
            last = 1 << (bits - (blocks - 1) * width)
            terms = [
                (v, tuple(i * radix + ((v >> (i * width)) % radix) for i in range(blocks)))
                for v in range(1 << bits)
            ]
            for padded in range(radix**blocks):
                shift = 0
                for i in range(blocks):
                    digit = (padded >> (width * i)) % radix
                    shift ^= 1 << (i * radix + digit)
                    if i == blocks - 1 and digit >= last:
                        shift ^= 1 << (i * radix + digit % last)
                word = rng.getrandbits(radix * blocks)
                old = rng.getrandbits(1 << bits)
                expected = old ^ (1 << (padded % (1 << bits)))
                self.assertEqual(
                    four_visit_decode(shift, terms, word, old, rng), (expected, 4, True),
                )


def tree_matchings(count):
    """One-based heap labels. Edge i joins parent i//2 to child i."""
    color = {1: None}
    for parent in range(1, count // 2 + 1):
        choices = iter(c for c in range(3) if c != color[parent])
        for i in (2 * parent, 2 * parent + 1):
            if i <= count:
                color[i] = next(choices)
    return [[i for i in color if color[i] == c] for c in range(3)]


def increment(word, addend, position, bit, modulus, direction):
    """Translate a suffix by a bit using an arbitrary addend and its low bit."""
    high, low = divmod(word, 1 << position)
    size = modulus >> position
    mask = (size - 1) * (addend & 1)
    high ^= mask
    if direction < 0:
        addend ^= bit
    high = (high - addend) % size
    addend ^= bit
    high = (high + addend) % size
    if direction > 0:
        addend ^= bit
    return ((high ^ mask) << position) + low, addend


class AlignmentTests(unittest.TestCase):
    def test_each_edge_occurs_once_in_three_disjoint_matchings(self):
        for count in range(1, 100):
            matchings = tree_matchings(count)
            self.assertEqual(sorted(sum(matchings, [])), list(range(2, count + 1)))
            for edges in matchings:
                self.assertEqual(len({v for i in edges for v in (i, i // 2)}), 2 * len(edges))

    def test_suffix_increment_restores_each_possible_addend(self):
        for width in range(1, 6):
            modulus = 1 << width
            for pos in range(width):
                for word, old, bit in product(range(modulus), range(modulus >> pos), range(2)):
                    result = increment(word, old, pos, bit, modulus, 1)
                    self.assertEqual(result, ((word + (bit << pos)) % modulus, old))
                    self.assertEqual(increment(*result, pos, bit, modulus, -1), (word, old))

    def path_ratios(self, keys, stages, modulus, rng):
        words = [rng.randrange(modulus) for _ in keys]
        old = words[:]

        def query(i):
            words[i] ^= keys[i // 2] * pow(keys[i], -1, modulus) % modulus

        for edges in stages:
            for i in edges:
                query(i)
        ratios = []
        for i in range(1, len(keys)):
            ratio, v = 1, i
            while v > 1:
                ratio = ratio * (words[v] ^ old[v]) % modulus
                v //= 2
            self.assertEqual(ratio * keys[i] % modulus, keys[1])
            ratios.append(ratio)
        for edges in reversed(stages):
            for i in edges:
                query(i)
        self.assertEqual(words, old)
        return ratios

    def visit(self, keys, ratios, mismatch, counter, modulus, rng):
        """Apply inverse powers, add translations, apply powers, then undo translations."""
        phase = 0
        for i, ratio in enumerate(ratios):
            delta = counter * ((mismatch >> i) & 1) * ratio % modulus
            exponent = rng.randrange(modulus)
            words = [rng.randrange(modulus) for _ in range(modulus.bit_length() - 1)]
            addends = [rng.randrange(modulus >> r) for r in range(len(words))]
            old = exponent, words[:], addends[:]
            phase -= keys[i + 1] * exponent
            # The forward translation subtracts the old sum, adds shifted
            # words and undoes their shifts. Reverse all four steps on exit.
            for forward in (True, False):
                steps = ("L-", "J+", "L+", "J-") if forward else ("J+", "L-", "J-", "L+")
                for operation in steps:
                    sign = 1 if operation[1] == "+" else -1
                    if operation[0] == "L":
                        exponent = (exponent + sign * sum(words)) % modulus
                    else:
                        for r in range(len(words)):
                            words[r], addends[r] = increment(
                                words[r], addends[r], r, (delta >> r) & 1, modulus, sign,
                            )
                if forward:
                    self.assertEqual(exponent, (old[0] + delta) % modulus)
                    phase += keys[i + 1] * exponent
            self.assertEqual((exponent, words, addends), old)
        return phase % modulus

    def check_row(self, keys, mismatch, modulus, stages, rng):
        ratios = self.path_ratios(keys, stages, modulus, rng)
        phases = [self.visit(keys, ratios, mismatch, j, modulus, rng) for j in range(modulus)]
        step = phases[1]
        expected = [(j * keys[1] * mismatch.bit_count()) % modulus for j in range(modulus)]
        self.assertEqual(phases, expected)
        inverse = pow(keys[1], -1, modulus)
        for counter in range(modulus):
            moved = (counter - step) % modulus
            self.assertTrue(all(
                (-j * counter + phase + j * moved) % modulus == 0
                for j, phase in enumerate(phases)
            ))
            for initial in range(modulus):
                u, v = rng.getrandbits(modulus), rng.getrandbits(modulus)
                for target in (0, 1):
                    label, output = initial, target
                    start = u, v, counter, label
                    for displaced in (False, True, False, True):
                        output ^= (u & v).bit_count() & 1
                        if not displaced:
                            u ^= 1 << label
                            continue
                        label ^= counter * inverse % modulus
                        counter = (counter - step) % modulus
                        label ^= counter * inverse % modulus
                        counter = (counter + step) % modulus
                        v ^= 1 << label
                        counter = (counter - step) % modulus
                        label ^= counter * inverse % modulus
                        counter = (counter + step) % modulus
                        label ^= counter * inverse % modulus
                    self.assertEqual((u, v, counter, label), start)
                    self.assertEqual(output, target ^ (mismatch == 0))

    def test_all_signed_labels_and_mismatches_through_four_clocks(self):
        rng = Random(78121)
        for count in range(1, 5):
            modulus = 1 << count.bit_length()
            stages = tree_matchings(count)
            for keys in product(range(1, modulus, 2), repeat=count):
                for mismatch in range(1 << count):
                    self.check_row((0,) + keys, mismatch, modulus, stages, rng)

    def test_sampled_signed_labels_through_thirty_one_clocks(self):
        rng = Random(9274)
        for count in (7, 8, 15, 31):
            modulus = 1 << count.bit_length()
            stages = tree_matchings(count)
            for _ in range(4):
                keys = (0,) + tuple(rng.randrange(1, modulus, 2) for _ in range(count))
                for mismatch in (0, 1, (1 << count) - 1, rng.getrandbits(count)):
                    self.check_row(keys, mismatch, modulus, stages, rng)
