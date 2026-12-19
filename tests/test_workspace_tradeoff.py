"""Blocked lookup with a borrowed selector stack and a reused leaf bit.

Each column is a computational input. The component boundaries are the
completed bilinear XOR of §4.4 and the completed indicator of §7.3.
"""

from itertools import product
import unittest

import numpy as np


def basis(width):
    columns = np.arange(1 << width)
    return ((columns >> np.arange(width)[:, None]) & 1).astype(np.uint8)


def traverse(c, stack, visit, *, omit_root, inverse):
    """Reuse one bit per level. Pass two omits the first level of updates."""
    depth = len(stack)
    updates = 0

    def walk(level, prefix):
        nonlocal updates
        if level == depth:
            visit(prefix, stack[-1], inverse)
            return
        address_bit = (c >> (depth - level - 1)) & 1
        for branch in ((1, 0) if inverse else (0, 1)):
            skip = omit_root and level == 0
            if not skip:
                literal = int(address_bit == branch)
                stack[level] ^= literal if level == 0 else stack[level - 1] & literal
                updates += 1
            walk(level + 1, 2 * prefix + branch)
            if not skip:
                stack[level] ^= literal if level == 0 else stack[level - 1] & literal
                updates += 1

    walk(0, 0)
    return updates


def selected(matrices, c, y, x, stack, e, z, *, inverse):
    """Add the selected form to z, reversing all gate orders on inverse visits."""
    def form(t):
        return ((y * (matrices[t] @ x)).sum(axis=0) & 1).astype(np.uint8)

    def leaf(t, h, undo):
        # P(e), CCX(h,e;z), P†(e), CCX(h,e;z). P and CCX are
        # self-inverse at this interface.
        value = form(t)
        for _ in range(2):
            if undo:
                z[:] ^= h & e
                e[:] ^= value
            else:
                e[:] ^= value
                z[:] ^= h & e

    if not len(stack):
        z ^= form(0)
        return
    for omit_root in ((True, False) if inverse else (False, True)):
        traverse(c, stack, leaf, omit_root=omit_root, inverse=omit_root ^ inverse)


class WorkspaceTradeoffTests(unittest.TestCase):
    def test_two_pass_controls_and_linear_traversal(self):
        # A separate column for every initial stack, including all ones.
        for depth in range(1, 8):
            size = 1 << depth
            old = basis(depth)
            stack = old.copy()
            for c in range(size):
                controls = np.zeros((size, size), dtype=np.uint8)
                visits = []

                def record(t, h, undo):
                    controls[t] ^= h
                    visits.append(t)

                updates = 0
                for second in (False, True):
                    updates += traverse(c, stack, record, omit_root=second, inverse=second)
                    np.testing.assert_array_equal(stack, old)
                self.assertEqual(visits, list(range(size)) + list(reversed(range(size))))
                # Each pass updates at most twice per tree edge.
                self.assertLessEqual(updates, 2 * 2 * (2 * size - 2))
                expected = np.zeros_like(controls)
                expected[c] = 1
                np.testing.assert_array_equal(controls, expected)

    def test_first_pass_alone_can_select_the_wrong_leaf(self):
        stack = np.ones((1, 1), dtype=np.uint8)
        active = []

        def record(t, h, undo):
            if h[0]:
                active.append(t)

        traverse(0, stack, record, omit_root=False, inverse=False)
        self.assertEqual(active, [1])
        self.assertEqual(stack[0, 0], 1)

    def check_lookup(self, matrices, c, a, b, old):
        k, rows, cols = matrices.shape
        depth = k.bit_length() - 1
        wires = old.copy()
        y, x, stack, targets = np.split(wires, [rows, rows + cols, rows + cols + depth])
        e, z = targets
        # Check the selected shear separately so a defect that would cancel
        # between two corners cannot hide in the completed lookup.
        expected = old.copy()
        expected[-1] ^= ((y * (matrices[c] @ x)).sum(axis=0) % 2).astype(np.uint8)
        selected(matrices, c, y, x, stack, e, z, inverse=False)
        np.testing.assert_array_equal(wires, expected)
        selected(matrices, c, y, x, stack, e, z, inverse=True)
        np.testing.assert_array_equal(wires, old)

        # Four visits use the very same stack, helper and target.
        for _ in range(2):
            selected(matrices, c, y, x, stack, e, z, inverse=False)
            y[a] ^= 1
            selected(matrices, c, y, x, stack, e, z, inverse=True)
            x[b] ^= 1
        expected = old.copy()
        expected[-1] ^= matrices[c, a, b]
        np.testing.assert_array_equal(wires, expected)

    def test_exhaustive_small_blocked_tables(self):
        for depth, rows, cols in [(0, 2, 2), (1, 2, 2), (2, 1, 2)]:
            k = 1 << depth
            old = basis(rows + cols + depth + 2)
            for table in basis(k * rows * cols).T:
                matrices = table.reshape(k, rows, cols)
                for c, a, b in product(range(k), range(rows), range(cols)):
                    self.check_lookup(matrices, c, a, b, old)

    def test_seeded_larger_tables(self):
        rng = np.random.default_rng(421)
        for depth, rows, cols in [(3, 8, 8), (5, 4, 8), (8, 2, 2)]:
            k = 1 << depth
            matrices = rng.integers(2, size=(k, rows, cols), dtype=np.uint8)
            matrices[0] = 0
            matrices[-1] = 1
            for c in (0, k - 1, int(rng.integers(k))):
                old = rng.integers(2, size=(rows + cols + depth + 2, 128), dtype=np.uint8)
                self.check_lookup(matrices, c, rng.integers(rows), rng.integers(cols), old)

    def test_square_block_rounding(self):
        # Capacity here is the space left for a bank after reserving
        # selector and helper space. Probe both sides of powers of two.
        for p in range(129):
            m = 1 << p
            for j in range(p // 2 + 2):
                for cap in ((1 << j) - 1, 1 << j, (1 << j) + 1):
                    if not cap:
                        continue
                    r = min(cap.bit_length() - 1, p // 2)
                    side, blocks = 1 << r, 1 << (p - 2 * r)
                    self.assertEqual(blocks * side**2, m)
                    self.assertLessEqual(side, cap)
                    self.assertTrue(2 * side > cap or (2 * side)**2 > m)
                    # K < 4 max(1, M/cap²), including an odd address length.
                    self.assertLess(blocks * cap**2, 4 * max(cap**2, m))


if __name__ == "__main__":
    unittest.main()
