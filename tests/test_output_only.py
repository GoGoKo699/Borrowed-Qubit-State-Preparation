"""Finite checks for borrowing output wires during state preparation.

An integer packs a Boolean truth table, with bit x giving the value on input x.
The tests assume completed low-address XORs and Toffolis. They check reuse
of the two held-out outputs on arbitrary inputs. The final vector test
models the prefix and rotation errors, including a zero block.
"""

from fractions import Fraction
from itertools import product
from random import Random
import unittest

import numpy as np


def columns(n):
    """Values of each wire across all input columns, most significant first."""
    mask = (1 << (1 << n)) - 1
    # Each row alternates between runs of zeros and ones of length 'run'.
    runs = [1 << i for i in reversed(range(n))]
    return [(mask // ((1 << run) + 1)) << run for run in runs]


def mcx(wires, controls, target, scratch):
    """One arbitrary scratch wire. Recursion can temporarily borrow the target."""
    if len(controls) <= 2:
        toggle = wires[controls[0]]
        if len(controls) == 2:
            toggle &= wires[controls[1]]
        wires[target] ^= toggle
        return
    split = (len(controls) + 2) // 2
    left, right = controls[:split], controls[split:]
    for _ in range(2):
        mcx(wires, left, scratch, target)
        mcx(wires, right + (scratch,), target, left[0])


def one_helper_xor(n, low_bits, table):
    """Wire order is high address, low address, target, helper."""
    wires = columns(n + 2)
    mask = (1 << (4 << n)) - 1
    high = tuple(range(n - low_bits))
    rows = 1 << low_bits
    for block in range(1 << len(high)):
        # Compute the low table on every high input, including unselected ones.
        local = table >> (block * rows)
        toggle = sum(0b1111 << (4 * x) for x in range(1 << n) if local >> (x % rows) & 1)
        zeros = [i for i in high if not (block >> (len(high) - i - 1) & 1)]
        for _ in range(2):
            wires[n + 1] ^= toggle
            for i in zeros:
                wires[i] ^= mask
            mcx(wires, high + (n + 1,), n, len(high))
            for i in zeros:
                wires[i] ^= mask
    return wires


def permutation(n, table):
    """Read the action on basis labels from the simulated wire values."""
    wires = one_helper_xor(n, 1, table)
    result = np.zeros(4 << n, dtype=int)
    for wire in wires:
        bits = np.array([(wire >> x) & 1 for x in range(len(result))])
        result = 2 * result + bits
    return result


def apply_query(state, action, target):
    # Put the target before its sibling, then undo this change of basis.
    data = state.reshape(-1, 2, 2).swapaxes(1, 1 + target)
    result = np.empty_like(action, dtype=complex)
    result[action] = data.reshape(-1)
    return result.reshape(-1, 2, 2).swapaxes(1, 1 + target).reshape(-1, 4)


class OutputOnlyTests(unittest.TestCase):
    def test_one_scratch_conjunction(self):
        for n in range(1, 13):
            original = columns(n + 2)
            expected = original.copy()
            expected[n] ^= 0b1111 << ((4 << n) - 4)
            mcx(original, tuple(range(n)), n, n + 1)
            self.assertEqual(original, expected)

    def test_one_helper_lookup_on_all_columns(self):
        rng = Random(147)
        for n in range(2, 9):
            if n <= 3:
                tables = range(1 << (1 << n))
            else:
                tables = [0, 1, (1 << (1 << n)) - 1]
                tables.extend(rng.getrandbits(1 << n) for _ in range(4))
            for table in tables:
                expected = columns(n + 2)
                expected[n] ^= sum(0b1111 << (4 * x) for x in range(1 << n) if table >> x & 1)
                for low_bits in range(1, n):
                    self.assertEqual(one_helper_xor(n, low_bits, table), expected)

    def test_two_held_out_outputs_implement_prefix_signs(self):
        # All 8-entry prefix sign tables. Each computational column includes
        # an arbitrary initial target and an arbitrary initial helper.
        for table in range(256):
            action = permutation(3, table)
            labels = np.arange(32)
            inverse = np.argsort(action)
            np.testing.assert_array_equal(inverse[action], labels)
            phase_bits = ((action >> 1) ^ (labels >> 1)) & 1
            expected = [(table >> (x >> 2)) & 1 for x in labels]
            np.testing.assert_array_equal(phase_bits, expected)

    def test_each_suffix_wire_can_help_the_other(self):
        # A two-site rotation can entangle the helper and target between
        # calls. Both words must act coherently on these intermediate states.
        rng = np.random.default_rng(219)
        pauli = np.kron(np.diag([1, -1]), np.array([[0, -1j], [1j, 0]]))

        def rotation(theta):
            return np.cos(theta) * np.eye(4) + 1j * np.sin(theta) * pauli

        for target, table in product((0, 1), (0, 1, 0x49, 0xAA, 0xFF)):
            theta = 0.618
            state = rng.normal(size=(8, 4)) + 1j * rng.normal(size=(8, 4))
            state /= np.linalg.norm(state)
            active = np.array([bool(table >> x & 1) for x in range(8)])
            action = permutation(3, table)
            r = np.exp(0.57j) * rotation(theta / 2)
            data = apply_query(state, action, target) @ r.conj()
            data = apply_query(data, action, target) @ r.T
            expected = state.copy()
            expected[active] = state[active] @ rotation(theta).T
            self.assertLess(np.linalg.norm(data - expected), 1e-13)

    def test_block_norm_and_complex_suffix_errors(self):
        rng = np.random.default_rng(105)
        for size in (4, 8, 32):
            target = rng.normal(size=(size, 4)) + 1j * rng.normal(size=(size, 4))
            target[0] = 0
            target /= np.linalg.norm(target)
            norms = np.linalg.norm(target, axis=1)
            suffix = np.zeros_like(target)
            suffix[1:] = target[1:] / norms[1:, None]
            suffix[0, 0] = 1
            # Approximate block norms can put amplitude in a zero block.
            # The suffix phases matter even on exact nonzero columns.
            approx = norms.copy()
            approx[0] = 455 / 65536
            approx /= np.linalg.norm(approx)
            phases = np.exp(1j * np.linspace(-1, 1, size) * (172 / 65536))
            columns_out = phases[:, None] * suffix
            self.assertLess(np.linalg.norm(approx - norms), 455 / 65536)
            self.assertLess(np.max(np.linalg.norm(columns_out - suffix, axis=1)), 172 / 65536)
            self.assertLess(np.linalg.norm(approx[:, None] * columns_out - target), (455 + 172) / 65536)
        self.assertLess(Fraction(455 + 172 + 4, 65536), Fraction(1, 64))


if __name__ == "__main__":
    unittest.main()
