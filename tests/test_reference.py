"""Exact all-column checks of the one-helper minterm expansion."""

from itertools import product
import unittest

import numpy as np

from preprocessing.reference import native_gates


def exact_xor_matrix(gates, width):
    """Replay an expanded XOR using integer coefficients of 1, w, w², w³.

    Here w = exp(i*pi/4) and w^4 = -1. Hadamards in this implementation
    enclose X or Toffoli blocks in pairs. Defer the two normalization
    factors to the end of each pair, where division by two is exact.
    """
    labels = np.arange(1 << width)
    matrix = np.zeros((4, len(labels), len(labels)), dtype=np.int64)
    matrix[0] = np.eye(len(labels), dtype=np.int64)
    pending = False
    for name, *wires in gates:
        mask = 1 << (width - 1 - wires[-1])
        high = labels[labels & mask != 0]
        if name == "CX":
            control = 1 << (width - 1 - wires[0])
            rows = high[high & control != 0]
            matrix[:, rows], matrix[:, rows ^ mask] = matrix[:, rows ^ mask], matrix[:, rows]
        elif name == "H":
            low = high ^ mask
            a, b = matrix[:, low], matrix[:, high]
            matrix[:, low], matrix[:, high] = a + b, a - b
            if pending:
                if np.any(matrix % 2):
                    raise AssertionError("uncancelled Hadamard denominator")
                matrix //= 2
            pending = not pending
        else:
            power = {"T": 1, "S": 2, "t": 7}[name]
            # Advanced indexing copies these rows before permuting coefficients.
            before = matrix[:, high]
            for j in range(4):
                quotient, k = divmod(j + power, 4)
                matrix[k, high] = (-1)**quotient * before[j]
    if pending:
        raise AssertionError("unpaired Hadamard")
    return matrix


class ReferenceTests(unittest.TestCase):
    def check_xor(self, p, target, helper, table):
        width = max(target, helper or 0) + 1
        labels = np.arange(1 << width)
        marks = np.frombuffer(table, dtype=np.uint8)[labels >> (width - p)].astype(int)
        dest = labels ^ (marks << (width - 1 - target))
        expected = np.zeros((4, len(labels), len(labels)), dtype=np.int64)
        expected[0, dest, labels] = 1
        program = [("XOR", p, target, helper, table)]
        np.testing.assert_array_equal(exact_xor_matrix(native_gates(program), width), expected)

    def test_every_table_through_two_address_bits(self):
        for p in range(3):
            for table in product((0, 1), repeat=1 << p):
                self.check_xor(p, p, None if p < 2 else p + 1, bytes(table))

    def test_recursive_conjunctions_and_reversed_wire_order(self):
        self.check_xor(3, 4, 3, bytes([1, 0, 1, 1, 0, 0, 0, 1]))
        self.check_xor(4, 4, 5, bytes(int(j in (0, 3, 10, 15)) for j in range(16)))
        self.check_xor(5, 6, 5, bytes(int(j == 21) for j in range(32)))

    def test_native_passthrough_and_lazy_iteration(self):
        gates = [("H", 0), ("S", 1), ("T", 0), ("t", 1), ("CX", 1, 0)]
        stream = native_gates(iter(gates + [("XOR", 1, 1, None, bytes([0, 1]))]))
        self.assertEqual([next(stream) for _ in gates], gates)
        self.assertEqual(list(stream), [("CX", 0, 1)])

    def test_reject_malformed_lookup(self):
        for args in [(2, 2, 2, bytes(4)), (2, 1, 3, bytes(4)), (2, 2, None, bytes(4)),
                     (2, 2, 0, bytes(4)), (2, 2, 3, bytes(3)), (1, 1, None, bytes([0, 2]))]:
            with self.assertRaises(ValueError):
                list(native_gates([("XOR", *args)]))
