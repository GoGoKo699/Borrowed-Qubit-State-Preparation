"""Finite state-preparation checks using completed Boolean XORs.

The Walsh tests use all ten suffix wires. The rotation tests use explicit
small unitaries, including phase and inverse errors. They check the reduction
to lookup, without synthesizing the fixed finite net of suffix circuits.
"""

from fractions import Fraction
from itertools import product
from math import ceil
import unittest

import numpy as np


M = 1 << 10
I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
PAULIS = [np.kron(a, b) for a, b in product((I, X, Y, Z), repeat=2)][1:]


def walsh(state, axis):
    """Apply the normalized Walsh matrix along a power-of-two axis."""
    data = np.swapaxes(state, 0, axis).copy(order="C")
    width = 1
    while width < len(data):
        pairs = data.reshape(-1, 2, width, *data.shape[1:])
        left, right = pairs[:, 0].copy(), pairs[:, 1].copy()
        pairs[:, 0] = left + right
        pairs[:, 1] = left - right
        width *= 2
    return np.swapaxes(data / np.sqrt(len(data)), 0, axis)


def choose_tables(target):
    """Search the second sign diagonal exactly for small prefix dimensions."""
    size = len(target)
    hadamard = walsh(np.eye(size), 0)
    signs = np.array(list(product((-1.0, 1.0), repeat=size)))
    first = np.empty((M, size))
    second = np.empty_like(first)
    residual = M * target / 2
    minimum_slack = np.inf
    for index in range(M):
        transformed = (signs * residual) @ hadamard
        best = np.argmax(np.abs(transformed).sum(axis=1))
        first[index] = np.where(transformed[best] >= 0, 1.0, -1.0)
        second[index] = signs[best]
        column = second[index] * (hadamard @ first[index]) / np.sqrt(size)
        slack = column @ residual - 0.57 * np.linalg.norm(residual)
        minimum_slack = min(slack, minimum_slack)
        residual -= column
    return first, second, residual, minimum_slack


def apply_average(state, first, second, reverse=False):
    """Use axes (suffix, prefix) and the actual reversed operation for A*."""
    state = walsh(state, 0)
    if reverse:
        state = walsh(state * second, 1)
        state = walsh(state * first, 1)
    else:
        state = walsh(state, 1) * first
        state = walsh(state, 1) * second
    return walsh(state, 0)


def amplify(g, first, second):
    """Flip the zero suffix, undo A, flip nonzero labels, then apply A."""
    state = g.copy()
    state[0] *= -1
    state = apply_average(state, first, second, reverse=True)
    state *= -1
    state[0, 0] *= -1
    return apply_average(state, first, second)


def sign_with_borrowed_target(state, predicate):
    """Chronological XOR, Z, inverse XOR, Z on an arbitrary target."""
    result = state.copy()
    for _ in range(2):
        result[predicate] = result[predicate, ::-1]
        result[:, 1] *= -1
    return result


def rotation(pauli, angle):
    return np.cos(angle) * np.eye(len(pauli)) + 1j * np.sin(angle) * pauli


class StatePreparationTests(unittest.TestCase):
    def test_equal_weight_budget_with_rational_arithmetic(self):
        slope = Fraction(114, 100)
        steps = []
        for start, end, drop in [(512, 8, Fraction(52, 100)), (8, 2, Fraction(32, 100))]:
            # (x - drop)^2 - (x^2 + 1 - slope*x) is affine increasing.
            self.assertGreater(slope - 2 * drop, 0)
            self.assertGreaterEqual((slope - 2 * drop) * end + drop**2 - 1, 0)
            steps.append(ceil((start - end) / drop))
        steps.append(ceil((2**2 - 1) / (slope - 1)))
        self.assertEqual(steps, [970, 19, 22])
        self.assertLessEqual(sum(steps), M)
        self.assertLess(Fraction(7, M) + Fraction(1, 256), Fraction(1, 64))

    def test_all_suffix_sectors_after_amplification(self):
        rng = np.random.default_rng(20261219)
        for size in (2, 4, 8):
            targets = [
                np.eye(size)[0], np.ones(size), np.arange(size),
                np.geomspace(1, 1e-13, size),
                *np.abs(rng.normal(size=(16, size))),
            ]
            for trial, target in enumerate(targets):
                with self.subTest(size=size, trial=trial):
                    target = target / np.linalg.norm(target)
                    first, second, residual, slack = choose_tables(target)
                    self.assertGreaterEqual(slack, -1e-11)
                    self.assertLessEqual(np.linalg.norm(residual), 1 + 1e-10)
                    vacuum = np.zeros((M, size))
                    vacuum[0, 0] = 1
                    g = apply_average(vacuum, first, second)
                    recovered = apply_average(g, first, second, reverse=True)
                    self.assertLess(np.linalg.norm(recovered - vacuum), 1e-12)
                    self.assertLess(np.linalg.norm(g[0] - target / 2 + residual / M), 1e-12)
                    actual = amplify(g, first, second)
                    predicted = (1 - 4 * np.vdot(g[0], g[0])) * g
                    predicted[0] += 2 * g[0]
                    self.assertLess(np.linalg.norm(actual - predicted), 1e-12)
                    ideal = np.zeros_like(actual)
                    ideal[0] = target
                    self.assertLess(np.linalg.norm(actual - ideal), 7 / M)

    def test_complex_amplification_at_the_error_boundary(self):
        # Test radial, transverse and phase errors independently of the
        # sign-table search, which can produce much smaller residuals.
        v = np.array([1, 0, 0, 0], dtype=complex)
        for direction in ((1, 0), (-1, 0), (1j, 0), (0, 1j)):
            z = v / 2
            z[:2] += np.array(direction) / M
            g = z.copy()
            g[2] = 1j * np.sqrt(1 - np.linalg.norm(z)**2)
            reflect_g = 2 * np.outer(g, g.conj()) - np.eye(4)
            actual = reflect_g @ np.diag([-1, -1, 1, 1]) @ g
            predicted = 2 * z + (1 - 4 * np.linalg.norm(z)**2) * g
            self.assertLess(np.linalg.norm(actual - predicted), 1e-14)
            self.assertLess(np.linalg.norm(actual - v), 7 / M)

    def test_sign_echo_on_every_column_and_entangled_inputs(self):
        # All three-bit predicates and all input columns, including y=1.
        basis = np.eye(16, dtype=int).reshape(8, 2, 16)
        for bits in product((False, True), repeat=8):
            predicate = np.array(bits)
            expected = basis * (1 - 2 * predicate[:, None, None])
            np.testing.assert_array_equal(sign_with_borrowed_target(basis, predicate), expected)

        rng = np.random.default_rng(412)
        for _ in range(64):
            # Address, arbitrary target and external reference.
            state = rng.normal(size=(8, 2, 4)) + 1j * rng.normal(size=(8, 2, 4))
            state /= np.linalg.norm(state)
            predicate = rng.integers(0, 2, size=8).astype(bool)
            expected = state * (1 - 2 * predicate[:, None, None])
            np.testing.assert_array_equal(sign_with_borrowed_target(state, predicate), expected)

    def test_reuse_one_borrowed_target_through_sixteen_queries(self):
        # Exercise the full operator on arbitrary output, target and
        # reference amplitudes. Compare with a direct tensor identity.
        rng = np.random.default_rng(85)
        shape = (M, 2, 2, 3)
        joint = rng.normal(size=shape) + 1j * rng.normal(size=shape)
        joint /= np.linalg.norm(joint)
        first, second = rng.choice([-1, 1], size=(2, M, 2))
        queries = 0

        def sign(state, diagonal):
            nonlocal queries
            queries += 2
            rows = state.reshape(-1, 2, 3)
            return sign_with_borrowed_target(rows, diagonal.ravel() < 0).reshape(shape)

        def average(state, reverse=False):
            state = walsh(state, 0)
            if reverse:
                state = walsh(sign(state, second), 1)
                state = walsh(sign(state, first), 1)
            else:
                state = sign(walsh(state, 1), first)
                state = sign(walsh(state, 1), second)
            return walsh(state, 0)

        suffix_sign = np.ones((M, 2))
        suffix_sign[0] = -1
        vacuum_sign = -np.ones((M, 2))
        vacuum_sign[0, 0] = 1
        state = sign(average(joint), suffix_sign)
        state = sign(average(state, reverse=True), vacuum_sign)
        actual = average(state)
        self.assertEqual(queries, 16)
        expected = np.empty_like(joint)
        for y, ref in product(range(2), range(3)):
            g = apply_average(joint[:, :, y, ref], first, second)
            expected[:, :, y, ref] = amplify(g, first, second)
        self.assertLess(np.linalg.norm(actual - expected), 1e-13)

    def test_conditional_pauli_rotations_preserve_relative_phase(self):
        identity = np.eye(4)
        pairs = 0
        for p, q in product(PAULIS, repeat=2):
            if np.any(p @ q + q @ p):
                continue
            pairs += 1
            for theta in (0.01, 0.8, 3.14, -2.3):
                ideal = rotation(p, theta / 2)
                desired = rotation(p, theta)
                for perturbation in (0, 1e-4):
                    # A suffix synthesis may have a large common phase as
                    # well as a small, noncommuting operator perturbation.
                    approx = np.exp(0.29j) * rotation(q, perturbation) @ ideal
                    error = np.linalg.norm(approx - np.exp(0.29j) * ideal, ord=2)
                    false = approx @ identity @ approx.conj().T @ identity
                    true = approx @ q @ approx.conj().T @ q
                    self.assertLess(np.linalg.norm(false - identity), 1e-13)
                    self.assertLess(np.linalg.norm(true - desired, ord=2), 2 * error + 1e-13)
        self.assertEqual(pairs, 120)

    def test_special_unitary_completion_with_zero_blocks(self):
        rng = np.random.default_rng(739)
        for _ in range(64):
            target = rng.normal(size=(8, 4)) + 1j * rng.normal(size=(8, 4))
            target[rng.integers(0, 8)] = 0
            target /= np.linalg.norm(target)
            output = np.zeros_like(target)
            for index, row in enumerate(target):
                weight = np.linalg.norm(row)
                unitary = np.eye(4, dtype=complex)
                if weight:
                    column = row / weight
                    rest = rng.normal(size=(4, 3)) + 1j * rng.normal(size=(4, 3))
                    unitary, _ = np.linalg.qr(np.column_stack((column, rest)))
                    unitary[:, 0] *= np.vdot(unitary[:, 0], column)
                    unitary[:, -1] *= np.linalg.det(unitary).conjugate()
                self.assertLess(abs(np.linalg.det(unitary) - 1), 1e-12)
                self.assertLess(np.linalg.norm(unitary.conj().T @ unitary - np.eye(4)), 1e-12)
                output[index] = weight * unitary[:, 0]
            self.assertLess(np.linalg.norm(output - target), 1e-12)

    def test_prefix_and_complex_suffix_together(self):
        # Apply two disjoint conditional words to the actual amplified
        # vector. They write different literal phases and different suffix
        # basis states. No suffix sector is projected away.
        weights = np.array([0.6, 0.8])
        first, second, _, _ = choose_tables(weights)
        vacuum = np.zeros((M, 2))
        vacuum[0, 0] = 1
        g = apply_average(vacuum, first, second)
        output = amplify(g, first, second).astype(complex)
        ideal = np.zeros_like(output)
        ideal[0] = weights
        target = np.zeros_like(output)
        for active, theta in enumerate((0.7, -1.3)):
            target[active, active] = weights[active] * np.exp(1j * theta)
            r = np.exp(1.1j) * rotation(Z, (theta + 1 / 512) / 2)
            for index in range(2):
                q = X if index == active else I
                word = r @ q @ r.conj().T @ q
                if active:
                    word = q @ word
                for state in (output, ideal):
                    pairs = state[:, index].reshape(-1, 2)
                    pairs[:] = pairs @ word.T
        self.assertLess(np.linalg.norm(ideal - target), 1 / 256)
        self.assertLess(np.linalg.norm(output - ideal), 7 / M)
        self.assertLess(np.linalg.norm(output - target), 11 / M)


if __name__ == "__main__":
    unittest.main()
