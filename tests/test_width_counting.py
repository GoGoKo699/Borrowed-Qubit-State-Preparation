"""Recover zero-input Pauli moments and compare with native Clifford+T circuits."""

from itertools import product
import unittest

import numpy as np


I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
H = (X + Z) / np.sqrt(2)
S = np.diag([1, 1j])
T = np.diag([1, np.exp(1j * np.pi / 4)])
CX = np.eye(4)[[0, 1, 3, 2]]


def indices(mask):
    return [j for j in range(mask.bit_length()) if (mask >> j) & 1]


def dense_word(paulis, word):
    result = np.eye(len(paulis[0]))
    for j in word:
        result = result @ paulis[j]
    return result


def compress(paulis, borrowed=0):
    """Brute-force the kernel basis on small instances. Keep only bits and phases."""
    # Appending P_j to an ordered word crosses all present P_i with i > j.
    crosses = [
        sum(1 << i for i in range(j + 1, len(paulis))
            if np.allclose(paulis[i] @ p, -p @ paulis[i]))
        for j, p in enumerate(paulis)
    ]
    # Average the diagonal over the last wires. This vanishes for a Z
    # on a mixed site as well as for an X mask anywhere.
    d = 1 << borrowed
    span, basis = {0}, []
    for mask in range(1, 1 << len(paulis)):
        if mask in span:
            continue
        moment = dense_word(paulis, indices(mask)).diagonal()[:d].mean()
        if abs(moment) > 0.5:
            phase = min((1, -1, 1j, -1j), key=lambda z: abs(z - moment))
            basis.append((mask, phase))
            span |= {old ^ mask for old in span}
    return crosses, basis


def decoder(crosses, basis):
    """Reconstruct all moments without the Pauli matrices or the circuit width."""
    def reorder(mask, word):
        sign = 1
        for j in word:
            if (mask & crosses[j]).bit_count() % 2:
                sign = -sign
            mask ^= 1 << j
        return mask, sign

    phases = {0: 1}
    for new, phase in basis:
        for old, value in list(phases.items()):
            mask, sign = reorder(old, indices(new))
            phases[mask] = sign * value * phase

    def moment(word):
        mask, sign = reorder(0, word)
        return sign * phases.get(mask, 0)

    return moment


class WidthCountingTests(unittest.TestCase):
    def test_signed_products_and_kernel_phases(self):
        paulis = [X, -Y, Z, -X, Y]
        record = compress(paulis)
        moment = decoder(*record)
        self.assertEqual(moment([0]), 0)
        self.assertEqual(moment([0, 1]), -1j)
        self.assertEqual(moment([1, 0]), 1j)
        self.assertEqual(moment([0, 3]), -1)
        # Padding with unused wires leaves even the compressed description intact.
        self.assertEqual(record, compress([np.kron(p, I) for p in paulis]))
        for length in range(5):
            for word in product(range(len(paulis)), repeat=length):
                self.assertEqual(moment(word), dense_word(paulis, word)[0, 0])

    def test_mixed_wire_kernel(self):
        paulis = [np.kron(p, q) for p, q in
                  ((I, Z), (Z, Z), (Y, Y), (X, X), (Z, I))]
        moment = decoder(*compress(paulis, borrowed=1))
        self.assertEqual(moment([0]), 0)
        self.assertEqual(moment([0, 1]), 1)
        for length in range(5):
            for word in product(range(len(paulis)), repeat=length):
                dense = dense_word(paulis, word)
                self.assertEqual(moment(word), (dense[0, 0] + dense[1, 1]) / 2)

    def test_pulled_back_output_generators(self):
        h0, h1 = np.kron(H, I), np.kron(I, H)
        s0, s1 = np.kron(S, I), np.kron(I, S)
        t0, t1 = np.kron(T, I), np.kron(I, T)
        x0, x1 = np.kron(X, I), np.kron(I, X)
        z0, z1 = np.kron(Z, I), np.kron(I, Z)
        # Chronological gates. Each T or inverse T is paired with its signed axis.
        cases = [
            ([h0, (t0.conj(), -z0), CX, (t1, z1), s0, h0, (t0, z0), s1, h1],
             [x0, z0, x1, z1]),
            ([h0, CX, (t1, z1), CX, (t0.conj(), -z0), CX, (t1.conj(), -z1), CX, h0],
             [x0, z0]),
        ]
        c, s = np.cos(np.pi / 8), np.sin(np.pi / 8)
        for gates, generators in cases:
            native = clifford = np.eye(4)
            axes = []
            for gate in gates:
                if isinstance(gate, tuple):
                    gate, axis = gate
                    axes.append(clifford.conj().T @ axis @ clifford)
                else:
                    clifford = gate @ clifford
                native = gate @ native
            if len(generators) == 2:
                # The two controlled parity phases cancel on the entire register.
                np.testing.assert_allclose(native, h0 @ t0.conj() @ h0, atol=1e-12)

            pulled = [clifford.conj().T @ g @ clifford for g in generators]
            moment = decoder(*compress(axes + pulled))
            # Expand the ket as a sum of descending Pauli words and reverse for the bra.
            t = len(axes)
            terms = [(indices(m), c ** (t - m.bit_count()) * (-1j * s) ** m.bit_count())
                     for m in range(1 << t)]
            for mask in range(1 << len(generators)):
                output = [t + j for j in indices(mask)]
                actual = sum(a.conjugate() * b * moment(left + output + right[::-1])
                             for left, a in terms for right, b in terms)
                observable = dense_word(generators, indices(mask))
                expected = np.vdot(native[:, 0], observable @ native[:, 0])
                self.assertAlmostEqual(actual, expected, places=12)

    def test_address_characters_of_kernel_products(self):
        # Two address wires, one zero payload, one maximally mixed borrowed wire.
        paulis = [np.kron(np.kron(p, q), np.kron(t, w)) for p, q, t, w in
                  ((X, I, Z, I), (Y, I, Z, I), (Z, X, X, Z),
                   (I, Y, X, Z), (Z, Z, I, I), (Z, I, Z, Z))]
        crosses, basis = compress(paulis, borrowed=1)
        records = []
        for mask, phase in basis:
            diag = dense_word(paulis, indices(mask)).diagonal()
            z = sum(1 << j for j in range(2) if diag[4 << j] == -phase)
            records.append((mask, phase, z))
        self.assertGreater(len({z for _, _, z in records}), 1)
        for address in range(4):
            signed = [(mask, phase * (-1)**((z & address).bit_count()))
                      for mask, phase, z in records]
            moment = decoder(crosses, signed)
            for word in product(range(len(paulis)), repeat=4):
                diag = dense_word(paulis, word).diagonal()
                expected = diag[4*address:4*address+2].mean()
                self.assertEqual(moment(word), expected)
