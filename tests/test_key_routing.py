"""Ternary packing and shifted Hankel routing for selectively clean operations."""

from functools import lru_cache
from itertools import product
from random import Random
import unittest

import numpy as np


def exchange(a, b, enabled, old):
    b ^= int(b >= 2)
    flag = old
    for _ in range(2):
        flag ^= enabled and ((a == 1 and b >= 2) or (a >= 2 and b == 0))
        if flag:
            a, b = b ^ 1, a ^ 1
    if flag != old:
        raise AssertionError("pair exchange changed its borrowed flag")
    return a, b ^ int(b >= 2)


def shuffle(a, b, c, old=0):
    a, b = exchange(a, b, c >= 1, old)
    a, c = exchange(a, c, b == 1, old)
    flag = old
    for _ in range(2):
        flag ^= (a, b, c) in ((1, 1, 1), (2, 2, 0))
        if flag:
            a, b, c = a ^ 3, b ^ 3, c ^ 1
    if flag != old:
        raise AssertionError("triple exchange changed its borrowed flag")
    return a, b, c


def route(keys, data, width, inverse=False):
    levels = range(width - 1)
    for level in reversed(levels) if inverse else levels:
        stride = 3**level
        for first in range(0, len(keys), 3 * stride):
            children = range(first, first + 3 * stride, stride)
            labels = tuple(keys[i] >> level for i in children)
            new = shuffle(*labels)
            source = new if inverse else labels
            if 0 in source:
                i = children[source.index(0)]
                data[first], data[i] = data[i], data[first]
            for i, label in zip(children, new):
                keys[i] = (label << level) | (keys[i] % (1 << level))


def ternary_query(keys, data, width):
    route(keys, data, width, inverse=True)
    for i, key in enumerate(keys):
        # Payload bits from high to low are two input bits, target and copy.
        # The zero-key operation toggles the target by the AND of the inputs.
        for _ in range(2):
            if key == 0:
                data[i] ^= (data[i] >> 1) & 1
            data[i] ^= 2 * int(data[i] >> 2 == 3) if key == 0 else 14
    route(keys, data, width)


class TernaryRoutingTests(unittest.TestCase):
    def test_selective_copy_with_dense_mixing_away_from_zero_key(self):
        """The complement mixes keys and work. Only its actual adjoint cancels."""
        def eye(n):
            return np.eye(n, dtype=np.int64)

        x = eye(2)[::-1]
        plus, minus = eye(2) + x, eye(2) - x
        # Wire order is key, data, internal target, private work, copy.
        # Scale the unitary by 12 to keep the entire check integral.
        scaled = np.zeros((32, 32), dtype=np.int64)
        scaled[:8, :8] = -6 * (np.kron(plus, eye(4)) + np.kron(minus, np.kron(x, eye(2))))
        scaled[8:, 8:] = np.roll(12 * eye(24) - 1, 1, axis=0)
        v = np.kron(scaled, eye(2))
        np.testing.assert_array_equal(v.T @ v, 144 * eye(64))
        copy = eye(64)
        columns = np.arange(16)
        copy[:, columns] = copy[:, columns ^ ((columns >> 2) & 1)]
        expected = 144 * eye(64)
        expected[:16, :16] = 72 * (np.kron(plus, eye(8)) + np.kron(minus, np.kron(eye(4), x)))
        np.testing.assert_array_equal(v.T @ copy @ v @ copy, expected)
        self.assertFalse(np.array_equal(v @ copy @ v @ copy, expected))

    def test_shuffle_is_reversible_with_either_initial_flag(self):
        for width in range(2, 7):
            for row in product(range(1 << width), repeat=3):
                out = shuffle(*row)
                self.assertEqual(shuffle(*row, old=1), out)
                self.assertEqual(shuffle(*out), row)
                self.assertTrue(out[0] >= 2 or 0 in row)

    def test_tree_routes_a_zero_key_and_restores_every_payload(self):
        rng = Random(739)
        for width in range(1, 7):
            count = 3**(width - 1)
            if width <= 2:
                rows = product(range(1 << width), repeat=count)
            else:
                rows = ([rng.randrange(1 << width) for _ in range(count)] for _ in range(128))
            for row in rows:
                keys, ids = list(row), list(range(count))
                mask = 1 << (width - 1)
                route(keys, ids, width)
                if not keys[0] & mask:
                    self.assertEqual(row[ids[0]], 0)
                route(keys, ids, width, inverse=True)
                self.assertEqual((keys, ids), (list(row), list(range(count))))

                data = [rng.randrange(16) for _ in keys]
                initial = data[:]
                old = target = rng.randrange(2)
                for _ in range(2):
                    start = keys[:]
                    for _ in range(2):
                        if not keys[0] & mask:
                            target ^= data[0] & 1
                        ternary_query(keys, data, width)
                    self.assertEqual((keys, data), (start, initial))
                    keys[0] ^= mask
                self.assertEqual(keys, list(row))
                self.assertEqual(target, old ^ int(initial[0] >> 2 == 3))


@lru_cache(maxsize=3)
def parity_table(r):
    return np.array([i.bit_count() & 1 for i in range(1 << r)], dtype=np.uint8)


def hankel(width, slots, labels):
    """The j-th output is the parity of the label masked by slot bits j through j+r-1."""
    parity = parity_table(4 * width + 2)
    return sum(parity[(slots >> j) & labels] << j for j in range(width))


def offsets(width, images, rng):
    slots, size = images.shape
    allowed = np.ones((slots, 1 << width), bool)
    # Reserve the low bit at each power-of-two slot to recover the packed label.
    allowed[1 << np.arange(size.bit_length() - 1), 1::2] = False
    yield np.zeros(slots, np.uint8)
    draws = rng.random(allowed.shape)
    yield np.argmax(draws * allowed, axis=1).astype(np.uint8)
    high = size // 2
    patterns = [[size - 1]] if width == 1 else [[0], [0, high], [high - 1, size - 1, high]]
    for missing in patterns:
        choices = allowed.copy()
        for label in missing:
            choices[np.arange(slots), images[:, label]] = False
        if not choices.any(axis=1).all():
            raise AssertionError("no offset avoids the prescribed missing label")
        yield np.argmax(draws * choices, axis=1).astype(np.uint8)


def swap_payload(data, selected):
    """Swap with the first nonroot zero key by three XOR shears."""
    columns = np.flatnonzero(selected)
    rows = selected[columns]
    data[rows, columns] ^= data[0, columns]
    data[0, columns] ^= data[rows, columns]
    data[rows, columns] ^= data[0, columns]


def pack(labels, bad, shift):
    high = len(bad) // 2
    packed = labels ^ (high * bad[labels % high])
    return packed ^ (shift * (packed >= high))


def unpack(packed, bad, shift):
    high = len(bad) // 2
    labels = packed ^ (shift * (packed >= high))
    return labels ^ (high * bad[labels % high])


def first_shift(bad):
    missing = np.flatnonzero(bad)
    differences = np.zeros(len(bad), bool)
    differences[np.bitwise_xor.outer(missing, missing)] = True
    return int(np.flatnonzero(~differences[len(bad) // 2:])[0])


class ShiftedRoutingTests(unittest.TestCase):
    def check_echo(self, data, hit, active, target):
        before = data.copy()
        selected = hit.argmax(axis=0)
        self.assertTrue(hit[:, active].any(axis=0).all())
        for _ in range(2):
            target ^= active & (data[0] & 1)
            swap_payload(data, selected)
            for _ in range(2):
                data ^= hit & ((data >> 1) & 1)
                data ^= np.where(hit, 2 * (data >> 2 == 3), 14).astype(np.uint8)
            swap_payload(data, selected)
        np.testing.assert_array_equal(data, before)

    def test_hankel_uniformity_packing_and_both_payload_sectors(self):
        rng = np.random.default_rng(456)
        for width in (1, 2):
            r = 4 * width + 2
            slots, size, alphabet = 1 << (r + width - 1), 1 << r, 1 << width
            high = size // 2
            labels = np.arange(size)
            pivots = 1 << np.arange(r)
            images = hankel(width, np.arange(slots)[:, None], labels)
            for y in range(alphabet):
                self.assertTrue(np.all((images[:, 1:] == y).sum(axis=0) == slots // alphabet))

            for offset in offsets(width, images, rng):
                bad = np.all(images != offset[:, None], axis=0)
                missing = np.flatnonzero(bad)
                n = len(missing)
                counts = np.stack(
                    [(images[:, missing] == y).sum(axis=1) for y in range(alphabet)], axis=1,
                )
                self.assertFalse(counts[np.arange(slots), offset].any())
                self.assertEqual(
                    ((alphabet * counts - n)**2).sum(), slots * n * alphabet * (alphabet - 1),
                )
                self.assertLessEqual(n, alphabet * (alphabet - 1))
                shift = first_shift(bad)
                data = rng.integers(0, 16, size=images.shape, dtype=np.uint8)
                target = rng.integers(0, 2, size=size, dtype=np.uint8)
                expected = target ^ (data[0] >> 2 == 3)
                for flip in (0, high):
                    original = labels ^ flip
                    packed = pack(original, bad, shift)
                    np.testing.assert_array_equal(np.sort(packed), labels)
                    keys = images[:, packed] ^ offset[:, None]
                    self.check_echo(data, keys == 0, original < high, target)
                    restored = pivots @ (keys[pivots] & 1)
                    np.testing.assert_array_equal(
                        keys ^ images[:, restored], np.broadcast_to(offset[:, None], keys.shape),
                    )
                    np.testing.assert_array_equal(unpack(restored, bad, shift), original)
                np.testing.assert_array_equal(target, expected)

    def test_planted_missing_partners_force_nonzero_shift(self):
        """The unshifted high-bit partners fail simultaneously on these inputs."""
        for width, expected_shift in ((2, 1), (3, 2)):
            r = 4 * width + 2
            slots, size = 1 << (r + width - 1), 1 << r
            high = size // 2
            planted = [b + u for b in (0, high) for u in range(expected_shift)]
            rng = Random(66311 + width)
            pivots = 1 << np.arange(r)
            reserved = set(pivots)
            forbidden = hankel(width, np.arange(slots)[:, None], np.array(planted))
            offset = np.empty(slots, dtype=np.uint8)
            for i in range(slots):
                alphabet = range(0, 1 << width, 2 if i in reserved else 1)
                choices = sorted(set(alphabet).difference(forbidden[i]))
                offset[i] = rng.choice(choices)
            self.assertFalse((forbidden == offset[:, None]).any())

            # Eliminate labels as soon as they have a zero slot. This avoids
            # materializing the 65,536 by 16,384 image for three-bit keys.
            labels = np.arange(size)
            remaining = labels.copy()
            first = np.full(size, -1, dtype=np.int64)
            for i in range(slots):
                hits = hankel(width, i, remaining) == offset[i]
                first[remaining[hits]] = i
                remaining = remaining[~hits]
                if len(remaining) == len(planted):
                    break
            np.testing.assert_array_equal(remaining, planted)
            bad = first < 0
            self.assertTrue(bad[pack(labels[:high], bad, 0)].any())
            shift = first_shift(bad)
            self.assertEqual(shift, expected_shift)

            # Track the root and first selected payload for every packed input.
            gen = np.random.default_rng(66311 + width)
            data = gen.integers(0, 16, size=(2, size), dtype=np.uint8)
            target = gen.integers(0, 2, size=size, dtype=np.uint8)
            expected = target ^ (data[0] >> 2 == 3)
            for flip in (0, high):
                original = labels ^ flip
                packed = pack(original, bad, shift)
                np.testing.assert_array_equal(np.sort(packed), labels)
                selected = first[packed]
                hit = np.stack((selected == 0, selected > 0))
                self.check_echo(data, hit, original < high, target)
                keys = hankel(width, pivots[:, None], packed) ^ offset[pivots, None]
                restored = pivots @ (keys & 1)
                np.testing.assert_array_equal(unpack(restored, bad, shift), original)
            np.testing.assert_array_equal(target, expected)
