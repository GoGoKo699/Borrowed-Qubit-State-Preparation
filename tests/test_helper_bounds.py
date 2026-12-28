"""Finite checks for the helper tests and lower bounds in §16."""

from functools import reduce
from itertools import product
import unittest

import numpy as np


I = np.eye(2)
X = I[::-1]
Z = np.diag([1., -1.])
Y = 1j * X @ Z


def pauli(word):
    factors = {"I": I, "X": X, "Y": Y, "Z": Z}
    return reduce(np.kron, (factors[letter] for letter in word))


def layer(*axes):
    u = np.eye(len(axes[0]))
    for axis in axes:
        u = np.cos(np.pi / 8)*u + 1j*np.sin(np.pi / 8)*(axis @ u)
    return u


class MixedHelperTests(unittest.TestCase):
    def test_first_slot_survives(self):
        # The first list has a constraint Z^w, w = 1111. The surviving
        # check has X mask w but its first-layer shear is nonzero.
        identity = np.eye(32)
        code = (identity + pauli("ZZZZI")) / 2
        check = pauli("XXXXZ")
        first = layer(*(pauli(w) for w in ("ZIIII", "IZIII", "IIZII", "IIIZI")))
        second = layer(*(pauli(w) for w in ("XXXXI", "ZZZZX", "ZZIIX", "IZZIX", "ZIZIX")))
        q = first @ check @ first.conj().T

        # T(w,w,y) vanishes for all even y. But T(w,1100,0110) = 1,
        # witnessed by an anticommuting displacement on the same code.
        w = pauli("XXXXI")
        np.testing.assert_allclose(w @ q @ w @ q @ code, code, atol=1e-13, rtol=0)
        u, v = pauli("XXIII"), pauli("IXXII")
        displacement = u @ q @ u @ q
        np.testing.assert_allclose(displacement @ v @ code, -v @ displacement @ code,
                                   atol=1e-13, rtol=0)
        # Two pure qubits are still recoverable by a Clifford. The full
        # rank-eight projector returns to its original stabilizer form.
        projector = code @ (identity + check) / 2
        self.assertEqual(np.trace(projector), 8)
        circuit = second @ first
        np.testing.assert_allclose(circuit @ projector @ circuit.conj().T, projector,
                                   atol=1e-13, rtol=0)

    def test_hidden_probe_stabilizes_by_a_nonzero_label(self):
        # A Bell state on the data and a mixed third qubit. The two axes
        # act identically on the code, and their product is a stabilizer.
        identity = np.eye(8)
        zz, xx, probe = map(pauli, ("ZZI", "XXI", "IIX"))
        projector = (identity + zz) @ (identity + xx) / 4
        a = layer(pauli("ZIZ"))
        b = layer(-pauli("IZZ"))
        for circuit, expected, overlap in ((a, -1j*pauli("ZIZ"), .5), (b @ a, zz, 1.)):
            d = circuit @ projector @ circuit.conj().T
            q = circuit @ xx @ circuit.conj().T
            displacement = probe @ q @ probe @ q
            zeta = np.trace(d @ probe @ d @ probe) / 2
            self.assertAlmostEqual(zeta, overlap)
            np.testing.assert_allclose(displacement, expected, atol=1e-13, rtol=0)
            self.assertAlmostEqual(np.trace(d @ displacement) / 2, 2*zeta - 1)
            if overlap == 1:
                np.testing.assert_allclose(displacement @ d, d, atol=1e-13, rtol=0)


class ReferenceHelperTests(unittest.TestCase):
    def test_bell_probe_and_middle_twirl(self):
        a, b, c = (layer(pauli(w)) for w in ("XZ", "ZY", "XX"))
        circuit = c @ b @ a
        bell = I.ravel() / np.sqrt(2)
        state = np.kron(circuit, I) @ np.kron(I[0], bell)
        direct = np.linalg.norm(state.reshape(2, 4) @ bell)**2
        basis = [np.kron(p, q) for p, q in product((I, X, Y, Z), repeat=2)]
        terms = np.empty((4, 2), complex)
        for i, p in enumerate((I, X, Y, Z)):
            right = c.conj().T @ np.kron(I, p) @ c @ b
            for j, s in enumerate((I, Z)):
                left = b @ a @ np.kron(s, p) @ a.conj().T
                terms[i, j] = np.trace(right.conj().T @ left) / 4
                twirl = sum(np.vdot(right @ x @ right.conj().T,
                                    left @ x @ left.conj().T) for x in basis) / 64
                self.assertAlmostEqual(twirl, abs(terms[i, j])**2)
            # The Bell projector pairs p with its transpose, including -Y.
            observable = np.kron(np.kron(I, p), p.T)
            self.assertAlmostEqual(np.vdot(state, observable @ state), terms[i].sum())
        self.assertAlmostEqual(terms.sum() / 4, direct)
        # Both the Y sign and the contribution of the initial data Z matter.
        self.assertGreater(abs(terms[2].sum()), .1)
        self.assertGreater(abs(terms[:, 1].sum()), .1)

    def test_mismatch_rank_and_quadratic_mean(self):
        # Each two pair types together form a basis. All six changed
        # pairs attain the polar rank lower bound of six divided by three.
        forms = (1, 2, 4, 8, 11, 14)
        bits = np.arange(16)[:, None] >> np.arange(4) & 1
        columns = bits[list(forms)].T
        for i in (0, 2, 4):
            two_types = np.delete(columns, [i, i+1], axis=1)
            self.assertEqual(len(np.unique(bits @ two_types % 2, axis=0)), 16)
        values = bits @ columns % 2
        masks = np.arange(64)[:, None] >> np.arange(6) & 1
        for mask in masks:
            polar = (columns * mask) @ columns.T % 2
            size = len(np.unique(bits @ polar % 2, axis=0))
            self.assertGreaterEqual(size**3, 2**int(mask.sum()))
            if mask.all():
                self.assertEqual(size, 4)
            # Allow every affine offset. A nonzero mean has squared
            # magnitude exactly reciprocal to the polar image size.
            phases = (values[:, None, :] ^ masks) @ mask % 4
            sums = np.array([1, 1j, -1, -1j])[phases].sum(axis=0)
            squares = sums.real**2 + sums.imag**2
            self.assertTrue(np.isin(squares, [0, 256 // size]).all())

    def test_class_fourier_signs_at_cuts(self):
        # A central bit y is projected back onto its Bell pair. Classify
        # paths by two parities of core cuts, central bit and final data.
        h = (X + Z) / np.sqrt(2)
        omega = np.exp(1j*np.pi/4)
        classes = np.zeros((2, 2, 2), complex)
        for y, a, b, c, x in product(range(2), repeat=5):
            weight = h[a, 0]*h[b, a]*h[c, b]*h[x, c] / 2
            phase = (a ^ y) - (b ^ y) + (c ^ y)
            classes[a ^ b ^ x, b ^ c ^ y, x] += weight * omega**phase
        norms = []
        for u, v in product(range(2), repeat=2):
            total = sum((-1)**(i*u + j*v)*classes[i, j]
                        for i, j in product(range(2), repeat=2))
            direct = np.zeros(2, complex)
            for y in (0, 1):
                core = I[0]
                for sign, insert in ((1, u), (-1, u ^ v), (1, v)):
                    core = (h @ core) * omega**(sign*np.array([y, 1-y]))
                    if insert:
                        core = Z @ core
                direct += (-1)**(v*y) * ((Z if u else I) @ h @ core) / 2
            np.testing.assert_allclose(total, direct, atol=1e-13, rtol=0)
            norms.append(np.vdot(total, total).real)
        self.assertLessEqual(max(norms), 1 + 1e-13)
        self.assertAlmostEqual(np.mean(norms), np.vdot(classes, classes))


class ComplementaryBasisTests(unittest.TestCase):
    def scores(self, a):
        # Keep the target amplitude matrix unnormalized. Compute both
        # joint success probabilities directly, including data failures.
        d = len(a)
        b = d.bit_length() - 1
        h = reduce(np.kron, [(X + Z) / np.sqrt(2)] * b)
        pz = np.mean(abs(np.diag(a))**2)
        px = np.mean(abs(np.diag(h @ a @ h))**2)
        omega = np.eye(d).ravel() / np.sqrt(d)
        out = np.kron(a, np.eye(d)) @ omega
        mixed = np.vdot(out, out).real
        bell = abs(np.vdot(omega, out))**2
        # The exact deficit consists of the Paulis in neither list.
        missing = sum(abs(np.vdot(pauli(word), a) / d)**2
                      for word in product("IXYZ", repeat=b)
                      if set(word) - {"I", "Z"} and set(word) - {"I", "X"})
        self.assertAlmostEqual(mixed + bell - pz - px, missing)
        self.assertGreaterEqual(min(pz, px) + 1e-13, bell)
        return pz, px, mixed, bell

    def test_scores_with_data_leakage(self):
        rng = np.random.default_rng(134)
        for d in (2, 4, 8):
            for _ in range(8):
                shape = (2*d, d)
                q, _ = np.linalg.qr(rng.normal(size=shape) + 1j*rng.normal(size=shape))
                # Project the data qubit of the isometry onto a Y eigenstate.
                a = (q[:d] + 1j*q[d:]) / np.sqrt(2)
                self.assertLess(self.scores(a)[2], 1)
        np.testing.assert_allclose(self.scores(Y), [0, 0, 1, 0], atol=1e-13)

    def test_mixed_and_operator_return(self):
        triple = np.diag([1] + [-1]*7)
        np.testing.assert_allclose(self.scores(triple), [1, 9/16, 1, 9/16], atol=1e-13)
        np.testing.assert_allclose(self.scores(np.eye(16)), [1, 1, 1, 1], atol=1e-13)
