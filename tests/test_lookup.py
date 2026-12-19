"""Finite checks of scalar lookup, treating each raw indicator as an exact XOR.

Wire arrays use one row per wire and one column per computational input.
The shared output of a bilinear operation is kept as a two-dimensional
quantum system so an unwanted phase cannot pass a truth-table check.
"""

from itertools import product
import unittest

import numpy as np


HADAMARD = np.array([[1, 1], [1, -1]]) / np.sqrt(2)


def bit_columns(width):
    """Enumerate every old bit string, low bit first."""
    return ((np.arange(1 << width) >> np.arange(width)[:, None]) & 1).astype(np.uint8)


def shear_gates(matrix):
    """CNOTs for (X,d) -> (X,d XOR D X), with X followed by d."""
    h, j = matrix.shape
    u = max(1, (max(h, j).bit_length() - 1) // 2)
    gates = []
    for start in range(0, j, u):
        groups = {}
        for i, row in enumerate(matrix[:, start : start + u]):
            controls = tuple(start + int(k) for k in np.flatnonzero(row))
            if controls:
                groups.setdefault(controls, []).append(j + i)
        for controls, targets in groups.items():
            rep = targets[0]
            copies = [(rep, other) for other in targets[1:]]
            gates.extend(copies)
            gates.extend((control, rep) for control in controls)
            gates.extend(reversed(copies))
    return gates


def run_cnots(wires, gates):
    for control, target in gates:
        wires[target] ^= wires[control]


def bilinear_blocks(matrix, old):
    """Return the literal 2x2 output matrix for each old (Y,X,d) column."""
    h, j = matrix.shape
    y, x, d = np.split(old, [h, h + j])
    # The extra axis runs over the shared target Z in the diagonal basis.
    z = np.arange(2, dtype=np.uint8)[:, None]
    wires = np.repeat(np.vstack((x, d))[:, None, :], 2, axis=1)
    original = wires.copy()
    private = wires[j:]
    shear = shear_gates(matrix)
    exponent = np.zeros((2, old.shape[1]), dtype=np.int64)
    for a, b, c in product(range(2), repeat=3):
        if a:
            private ^= y[:, None, :]
        if b:
            private ^= z
        if c:
            run_cnots(wires, shear)
        # One T or inverse T on each distinct private wire in this band.
        exponent += (-1) ** (a + b + c) * private.sum(axis=0, dtype=np.int64)
        if c:
            run_cnots(wires, reversed(shear))
        if b:
            private ^= z
        if a:
            private ^= y[:, None, :]
    np.testing.assert_array_equal(wires, original)
    phases = np.exp(1j * np.pi / 4 * (exponent.T % 8))
    return HADAMARD @ (phases[:, :, None] * HADAMARD)


def fused_flip(tree, sources, address):
    """Conjugate a root X by the three successive level operations."""
    def level(i):
        parent, child = tree[i : i + 2]
        bank = sources[i]
        # B, E, B, E^dagger. A single bank shift serves every parent.
        for _ in range(2):
            child ^= (parent[:, None, :] & bank[None, :, :]).reshape(child.shape)
            bank[address[i]] ^= 1

    for i in reversed(range(3)):
        level(i)
    tree[0] ^= 1
    for i in range(3):
        level(i)


class LookupTests(unittest.TestCase):
    def test_rectangular_shears_on_a_linear_basis(self):
        rng = np.random.default_rng(781)
        for h, j in [(1, 1), (1, 33), (19, 2), (64, 65), (127, 257), (256, 93)]:
            with self.subTest(rows=h, columns=j):
                matrix = rng.integers(2, size=(h, j), dtype=np.uint8)
                # Include zero, repeated and fully occupied patterns.
                matrix[::5] = 0
                matrix[1::5] = 1
                gates = shear_gates(matrix)
                wires = np.eye(j + h, dtype=np.uint8)
                expected = wires.copy()
                expected[j:, :j] = matrix
                run_cnots(wires, gates)
                np.testing.assert_array_equal(wires, expected)
                u = max(1, (max(h, j).bit_length() - 1) // 2)
                blocks = (j + u - 1) // u
                self.assertLessEqual(len(gates), blocks * (2 * h + u * (1 << u)))

    def test_many_terms_on_one_target(self):
        # Also exercise nontrivial column groups inside the phase circuit.
        rng = np.random.default_rng(101)
        matrix = rng.integers(2, size=(32, 64), dtype=np.uint8)
        old = rng.integers(2, size=(128, 512), dtype=np.uint8)
        y, x, _ = np.split(old, [32, 96])
        phase_bit = ((y * (matrix @ x)).sum(axis=0) % 2).astype(int)
        expected = np.eye(2)[np.arange(2) ^ phase_bit[:, None]]
        np.testing.assert_allclose(bilinear_blocks(matrix, old), expected, atol=2e-15, rtol=0)

    def test_shared_target_and_four_corners(self):
        # For p <= 3 exhaust every truth table, address, arbitrary old
        # bank and private helper string, and both target basis vectors.
        for p in range(4):
            h, j = 1 << (p // 2), 1 << (p - p // 2)
            old = bit_columns(2 * h + j)
            y, x, _ = np.split(old, [h, h + j])
            identities = np.arange(old.shape[1])
            for truth in bit_columns(h * j).T:
                matrix = truth.reshape(h, j)
                blocks = bilinear_blocks(matrix, old)
                bit = (y * (matrix @ x)).sum(axis=0) % 2
                want = np.eye(2)[np.arange(2) ^ bit[:, None].astype(int)]
                np.testing.assert_allclose(blocks, want, atol=2e-15, rtol=0)
                for row, column in product(range(h), range(j)):
                    # The column number encodes the complete old (Y,X,d).
                    # Toggle Y, X, Y, X after the four successive shears.
                    indices = identities.copy()
                    result = np.eye(2)
                    for position in (row, h + column, row, h + column):
                        result = blocks[indices] @ result
                        indices ^= 1 << position
                    np.testing.assert_array_equal(indices, identities)
                    target = np.eye(2)[np.arange(2) ^ matrix[row, column]]
                    np.testing.assert_allclose(
                        result, np.broadcast_to(target, result.shape), atol=5e-15, rtol=0
                    )

    def test_three_block_fusion(self):
        rng = np.random.default_rng(884)
        for sizes in [(2, 2, 2), (2, 2, 4), (4, 2, 4), (4, 4, 4)]:
            lengths = np.cumprod((1,) + sizes)
            # Exhaust all 15 old tree bits at p=3. For larger blocks,
            # exercise arbitrary tree contents and all address choices.
            if sizes == (2, 2, 2):
                old = bit_columns(sum(lengths))
            else:
                old = rng.integers(2, size=(sum(lengths), 32), dtype=np.uint8)
            count = old.shape[1]
            for address in product(*(range(length) for length in sizes)):
                tree = list(np.split(old.copy(), lengths.cumsum()[:-1]))
                banks = [rng.integers(2, size=(n, count), dtype=np.uint8) for n in sizes]
                saved = [bank.copy() for bank in banks]
                output = rng.integers(2, size=tree[-1].shape, dtype=np.uint8)
                want = output.copy()
                want[np.ravel_multi_index(address, sizes)] ^= 1
                for _ in range(2):
                    output ^= tree[-1]
                    fused_flip(tree, banks, address)
                np.testing.assert_array_equal(output, want)
                np.testing.assert_array_equal(np.vstack(tree), old)
                for bank, before in zip(banks, saved):
                    np.testing.assert_array_equal(bank, before)


if __name__ == "__main__":
    unittest.main()
