"""One entangled input, discarded helpers and the determinant in §13."""

from itertools import product
import unittest

import numpy as np


I = np.eye(2)
X = I[::-1]
Z = np.diag([1., -1.])
Y = 1j * X @ Z
H = (X + Z) / np.sqrt(2)
T = np.diag([1, np.exp(1j * np.pi / 4)])
CX = np.eye(4)[[0, 1, 3, 2]]
PSI = np.sqrt([2 / 3, 1 / 3])


def paulis(n):
    basis = [np.ones((1, 1))]
    for _ in range(n):
        basis = [np.kron(p, q) for p in basis for q in (I, X, Y, Z)]
    return basis


def joint_state(f, helpers):
    """Feed a normalized entangled pair into isometry f and trace helpers."""
    d = f.shape[1]
    # Index order before transpose: output, discarded, borrowed, reference.
    v = f.reshape(2, helpers, d, d).transpose(0, 2, 3, 1)
    v = v.reshape(2 * d * d, helpers) / np.sqrt(d)
    return v @ v.conj().T


def joint_block(rho, basis):
    d = len(basis[0])
    k = rho[:d*d, :d*d] - rho[d*d:, d*d:]
    return np.array([[np.trace(np.kron(p, q.T) @ k)
                      for q in basis] for p in basis])


def column_sum(v, a):
    """Compute from full transfer entries, keeping every input Z string."""
    basis = paulis(1)
    block = np.zeros((4, 4), complex)
    for i, p in enumerate(basis):
        row = np.kron(np.kron(Z, np.eye(2**a)), p)
        for j, q in enumerate(basis):
            for masks in product((I, Z), repeat=1+a):
                col = q
                for factor in reversed(masks):
                    col = np.kron(factor, col)
                block[i, j] += np.trace(row @ v @ col @ v.conj().T) / len(v)
    return block


class JointReturnTests(unittest.TestCase):
    def test_joint_input_and_transfer_agree(self):
        # Generic near-ideal isometries exercise the norm estimate without
        # assuming a Clifford+T synthesis or imposing exact workspace return.
        rng = np.random.default_rng(62803)
        for b, a in product(range(3), range(2)):
            d, c = 2**b, 2**a
            basis = paulis(b)
            zero = np.eye(c)[:, 0]
            f0 = np.kron(np.kron(PSI, zero)[:, None], np.eye(d))
            target = np.kron(PSI, np.eye(d).ravel() / np.sqrt(d))
            ideal = np.outer(target, target)
            for delta in (0., 2**-24, 2**-12, .01, .36, 1.):
                noise = rng.normal(size=f0.shape) + 1j*rng.normal(size=f0.shape)
                u, _, vh = np.linalg.svd(f0 + delta*noise/np.sqrt(2*c*d),
                                         full_matrices=False)
                f = u @ vh
                rho = joint_state(f, c)
                error = np.sum(abs(np.linalg.eigvalsh(rho - ideal))) / 2
                block = joint_block(rho, basis)
                rows = [np.kron(np.kron(Z, np.eye(c)), p) for p in basis]
                direct = [[np.trace(row @ f @ q @ f.conj().T) / d
                           for q in basis] for row in rows]
                np.testing.assert_allclose(block, direct, atol=2e-13, rtol=0)
                self.assertLessEqual(np.linalg.norm(block), d + 1e-12)
                residual = block - np.eye(d*d) / 3
                self.assertLessEqual(np.linalg.norm(residual), 2*error*d + 1e-12)
                if delta == 0:
                    # Dropping the transpose flips the reference Y sign.
                    np.testing.assert_allclose(residual, 0, atol=1e-13)

    def test_joint_test_detects_unchanged_marginals(self):
        reference = np.eye(2).ravel() / np.sqrt(2)
        wrong = Z.ravel() / np.sqrt(2)
        self.assertAlmostEqual(np.dot(reference, wrong), 0)
        for bell in (reference, wrong):
            v = bell.reshape(2, 2)
            np.testing.assert_allclose(v @ v.T, I/2)
            np.testing.assert_allclose(v.T @ v, I/2)
        f = np.kron(PSI[:, None], Z)
        block = joint_block(joint_state(f, 1), paulis(1))
        np.testing.assert_allclose(block, np.diag([1, -1, -1, 1])/3, atol=1e-13)

    def test_native_column_sums_and_conjugate_determinants(self):
        # Two T layers, of sizes 2 and 1. The middle wire for a=1 is
        # discarded after entangling it with the borrowed input.
        for a in (0, 1):
            det = []
            for t in (T, Z @ T):
                v = np.kron(t @ H, np.kron(np.eye(2**a), t))
                if a:
                    v = np.kron(I, np.kron(H, I)) @ v
                entangle = CX if not a else np.kron(CX, I) @ np.kron(I, CX)
                v = np.kron(H @ t.conj().T, np.eye(2**(1+a))) @ entangle @ v
                c = column_sum(v, a)
                rho = joint_state(v[:, :2], 2**a)
                np.testing.assert_allclose(joint_block(rho, paulis(1)), c,
                                           atol=1e-13, rtol=0)
                self.assertLessEqual(np.linalg.norm(c), 2 + 1e-13)
                self.assertGreater(np.linalg.norm(c - np.trace(c)*np.eye(4)/4), .1)
                z = np.linalg.det(np.eye(4) - 3*c)
                # The comparison uses every order, including order zero.
                total = 1
                for mask in range(1, 16):
                    idx = [i for i in range(4) if (mask >> i) & 1]
                    total += (-3)**len(idx) * np.linalg.det(c[np.ix_(idx, idx)])
                self.assertAlmostEqual(total, z, places=11)
                det.append(z)
            # For a=0 the top four exponents of layer one are 2,1,1,1.
            # One spectator repeats the maximal 2 four times for a=1.
            exponent = (5 if not a else 8) + 4
            # The signed norm of sqrt(2) is -2. The unscaled
            # determinant and its conjugate are both 1 modulo 3.
            norm = (-2)**exponent * (det[0]*det[1]).real
            self.assertAlmostEqual(norm, round(norm), places=6)
            self.assertEqual(round(norm) % 3, pow(-2, exponent, 3))

    def test_return_only_on_the_preparation_input(self):
        # The first CX disturbs work off the initialized helper subspace.
        u = np.kron(H @ T, H) @ CX @ np.kron(T @ H, I)
        v = np.kron(u, I) @ np.kron(I, CX)
        self.assertGreater(np.linalg.norm(v - np.kron(u, I)), 1)
        z = (u.conj().T @ np.kron(Z, I) @ u)[0, 0]
        np.testing.assert_allclose(column_sum(v, 1), z * np.eye(4), atol=1e-13)
