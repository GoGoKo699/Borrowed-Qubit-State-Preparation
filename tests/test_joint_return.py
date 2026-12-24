"""One entangled input, discarded helpers and the determinant in §13."""

from fractions import Fraction
from itertools import product
from math import comb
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


# For the discarded-helper circuit below, the two characteristic
# polynomials multiply to (x - 1/2)^4 (x^4 + 1/16). Clear with J=12.
# Coefficients here and in the Sylvester matrix are in ascending order.
NORM_POLY = tuple(16 * v for v in np.convolve(
    [1, -8, 24, -32, 16], [1, 0, 0, 0, 16]
).tolist())


def shifted_resultant(t):
    """Exact Sylvester determinant of F(x), F(x+t) by fraction-free elimination."""
    f = NORM_POLY
    n = len(f) - 1
    shifted = [sum(comb(j, i) * f[j] * t**(j-i) for j in range(i, n+1))
               for i in range(n+1)]
    matrix = [[0]*i + list(row) + [0]*(n-1-i)
              for row in (f, shifted) for i in range(n)]
    previous = sign = 1
    for j in range(2*n-1):
        pivot = next((i for i in range(j, 2*n) if matrix[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
            sign = -sign
        row = matrix[j]
        for other in matrix[j+1:]:
            for col in range(j+1, 2*n):
                value = row[j]*other[col] - row[col]*other[j]
                other[col], rem = divmod(value, previous)
                if rem:
                    raise ArithmeticError("inexact Sylvester elimination")
        previous = row[j]
    return sign * matrix[-1][-1]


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
                # Schur's bound applies without a normality assumption.
                eigen_errors = abs(np.linalg.eigvals(residual))
                self.assertLessEqual(np.linalg.norm(eigen_errors),
                                     np.linalg.norm(residual) + 2e-12)
                self.assertLessEqual(4 * np.sum(eigen_errors > 4*error + 1e-11), d*d)
                if delta == 0:
                    # Dropping the transpose flips the reference Y sign.
                    np.testing.assert_allclose(residual, 0, atol=1e-13)

    def test_paired_probe_distribution(self):
        # Section 9.5. Two commuting lifts XX.Y and ZZ.Y. The input
        # transpose is essential when exactly one borrowed Y is selected.
        identity = np.eye(4)
        xx, zz = np.kron(X, X), np.kron(Z, Z)
        probes = [identity, xx, zz, xx @ zz]
        inputs = [identity, np.kron(Z, I), np.kron(I, Z), zz]
        signs = np.array([[(-1)**((a & y).bit_count()) for a in range(4)]
                          for y in range(4)])
        u = np.kron(T @ H, H @ T) @ CX @ np.kron(H, T @ H)
        v = np.kron(u, I)
        choi = v.ravel() / np.sqrt(8)
        entries = np.empty((4, 4), complex)
        for a, p in enumerate(probes):
            borrowed = Y if a in (1, 2) else I
            for j, q in enumerate(inputs):
                operator = np.kron(np.kron(p, borrowed), np.kron(q, borrowed).T)
                entries[a, j] = np.vdot(choi, operator @ choi)
                expected = np.trace(p @ u @ q @ u.conj().T) / 4
                self.assertAlmostEqual(entries[a, j], expected, places=13)
        probabilities = signs @ entries.sum(axis=1) / 4
        state = u[:, 0]
        for y, row in enumerate(signs):
            projector = sum(s*p for s, p in zip(row, probes)) / 4
            self.assertAlmostEqual(probabilities[y], np.vdot(state, projector @ state))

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
        # Two T layers of sizes 2 and 1. For a=1 the middle wire
        # controls both neighbors before it is discarded.
        reverse_cx = np.eye(4)[[0, 3, 2, 1]]
        for a in (0, 1):
            entangle = CX if not a else np.kron(reverse_cx, I) @ np.kron(I, CX)
            det, polys = [], []
            for sign, t in ((1, T), (-1, Z @ T)):
                v = np.kron(t @ H, np.kron(np.eye(2**a), t))
                if a:
                    v = np.kron(I, np.kron(H, I)) @ v
                v = np.kron(H @ t.conj().T, np.eye(2**(1+a))) @ entangle @ v
                c = column_sum(v, a)
                rho = joint_state(v[:, :2], 2**a)
                np.testing.assert_allclose(joint_block(rho, paulis(1)), c,
                                           atol=1e-13, rtol=0)
                self.assertLessEqual(np.linalg.norm(c), 2 + 1e-13)
                self.assertGreater(np.linalg.norm(c - np.trace(c)*np.eye(4)/4), .1)
                z = np.linalg.det(np.eye(4) - 3*c)
                if a:
                    # Tracing the helper mixes the two branches equally.
                    # The I,Z block is I/2. The X,Y block is a rotation
                    # by pi/4 multiplied by sign/2.
                    self.assertAlmostEqual(np.trace(rho @ rho), .5, places=12)
                    self.assertAlmostEqual(np.linalg.det(c), 1/16, places=12)
                    self.assertAlmostEqual(z, (13 - sign*6*np.sqrt(2))/16, places=12)
                # The comparison uses every order, including order zero.
                total = 1
                for mask in range(1, 16):
                    idx = [i for i in range(4) if (mask >> i) & 1]
                    minor = np.linalg.det(c[np.ix_(idx, idx)])
                    if a:
                        # All 15 principal minors contribute. The full
                        # determinant has the smallest magnitude.
                        self.assertGreaterEqual(abs(minor), 1/16 - 1e-13, mask)
                    total += (-3)**len(idx) * minor
                self.assertAlmostEqual(total, z, places=11)
                det.append(z)
                polys.append(np.poly(c))
            # For a=0 the top four exponents of layer one are 2,1,1,1.
            # One spectator repeats the maximal 2 four times for a=1.
            exponent = (5 if not a else 8) + 4
            # The signed norm of sqrt(2) is -2. The unscaled
            # determinant and its conjugate are both 1 modulo 3.
            norm = (-2)**exponent * (det[0]*det[1]).real
            self.assertAlmostEqual(norm, round(norm), places=6)
            self.assertEqual(round(norm) % 3, pow(-2, exponent, 3))
            if a:
                self.assertEqual(round(norm), 1552)
                scaled = 2**exponent * np.convolve(*polys)
                np.testing.assert_allclose(scaled[::-1], NORM_POLY, atol=2e-10, rtol=0)

    def test_shift_keeps_repeated_roots(self):
        # Four copies of 1/2 and four simple roots give 4^2 + 4 equal
        # ordered pairs. The remaining differences from the quartic roots
        # come from opposite and adjacent vertices of a square. Check the
        # entire degree-64 identity at 65 integer points, including zero.
        def remaining(t):
            cross = ((t + Fraction(1, 2))**4 + Fraction(1, 16)) * (
                (t - Fraction(1, 2))**4 + Fraction(1, 16))
            return 2**192 * cross**4 * (t**4 + 1) * (t**4 - Fraction(1, 4))**2

        for t in range(65):
            self.assertEqual(shifted_resultant(t), t**20 * remaining(t))
        self.assertEqual(remaining(0), 2**164)

    def test_return_only_on_the_preparation_input(self):
        # The first CX disturbs work off the initialized helper subspace.
        u = np.kron(H @ T, H) @ CX @ np.kron(T @ H, I)
        v = np.kron(u, I) @ np.kron(I, CX)
        self.assertGreater(np.linalg.norm(v - np.kron(u, I)), 1)
        z = (u.conj().T @ np.kron(Z, I) @ u)[0, 0]
        np.testing.assert_allclose(column_sum(v, 1), z * np.eye(4), atol=1e-13)
