"""Exact calibration for small probe schedules and coherent extraction at modulus eight."""

from fractions import Fraction
from itertools import product
import unittest

import numpy as np


def probe_records(width):
    """Short diagnostic schedules, with one quadrature for the parity probe."""
    modulus = 1 << width
    probes = [(1 << j, r) for j in range(width) for r in range(1 if j == width - 1 else 2)]
    signs = np.array(list(product((-1, 1), repeat=len(probes))), dtype=np.int64)
    phase = np.array([
        [(-1j)**r * np.exp(2j * np.pi * j * d / modulus) for j, r in probes]
        for d in range(modulus)
    ])
    distances = ((signs[:, None, :] - phase.real[None, :, :])**2).sum(axis=2)
    # Round before breaking ties by lowest label. Once this decoder is fixed,
    # the calibration test below performs only integer and rational arithmetic.
    return probes, signs, phase, distances.round(9).argmin(axis=1)


def multiply(a, b):
    """Multiply coefficient vectors modulo X^h + 1 at a primitive 2h-th root."""
    h = len(a)
    c = np.convolve(a, b)
    c[:h - 1] -= c[h:]
    return c[:h]


def shift_coefficients(coeffs, power):
    h = coeffs.shape[1]
    quotient, residue = divmod(power, h)
    out = np.roll(coeffs, residue, axis=1) * (-1)**(quotient % 2)
    out[:, :residue] *= -1
    return out


def probability_law(modulus, probes, signs, estimates):
    """Rows index true labels, columns decoded labels. The denominator is 4^m."""
    h = modulus // 2
    law = np.zeros((modulus, modulus, h), dtype=np.int64)
    for d in range(modulus):
        weights = np.zeros((len(signs), h), dtype=np.int64)
        weights[:, 0] = 1
        for index, (j, r) in enumerate(probes):
            t = j * d - r * modulus // 4
            weights = 2 * weights + signs[:, index, None] * (
                shift_coefficients(weights, t) + shift_coefficients(weights, -t)
            )
        np.add.at(law[d], estimates, weights)
    return law


def success_totals(law):
    """Accumulate ratio success separately from success on both labels."""
    modulus = len(law)
    odd = range(1, modulus, 2)
    hits = np.zeros(modulus // 2, dtype=np.int64)
    both = np.zeros_like(hits)
    irrational_sectors = 0
    for d, e in product(range(modulus), odd):
        sector = np.zeros_like(hits)
        for e_hat in odd:
            d_hat = d * pow(e, -1, modulus) * e_hat % modulus
            sector += multiply(law[d, d_hat], law[e, e_hat])
        hits += sector
        both += multiply(law[d, d], law[e, e])
        irrational_sectors += int(np.any(sector[1:]))
    return hits, both, irrational_sectors


def calibration_weights(modulus, probability):
    alpha = Fraction(modulus // probability, 4 * modulus)
    beta = modulus * (Fraction(1, 4) - alpha * probability)
    return alpha, beta


class CalibrationTests(unittest.TestCase):
    def test_ratio_average_is_dyadic_even_with_irrational_sector_weights(self):
        # These small schedules stress the arithmetic independently of any
        # concentration bound for a longer list of probes.
        fixtures = {
            4: (Fraction(1), 0),
            8: (Fraction(7, 8), 8),
            16: (Fraction(845, 1024), 32),
            32: (Fraction(194873, 262144), 320),
        }
        for width in range(2, 6):
            modulus = 1 << width
            with self.subTest(modulus=modulus):
                probes, signs, _, estimates = probe_records(width)
                law = probability_law(modulus, probes, signs, estimates)
                denominator = 4**len(probes)
                expected = np.zeros((modulus, modulus // 2), dtype=np.int64)
                expected[:, 0] = denominator
                np.testing.assert_array_equal(law.sum(axis=1), expected)
                hits, both, count = success_totals(law)
                self.assertFalse(np.any(hits[1:]))
                self.assertEqual(hits[0] % (modulus // 2), 0)
                self.assertEqual(bool(np.any(both[1:])), modulus >= 8)
                scale = modulus * (modulus // 2) * denominator**2
                probability = Fraction(int(hits[0]), scale)
                self.assertEqual((probability, count), fixtures[modulus])
                alpha, beta = calibration_weights(modulus, probability)
                self.assertEqual(alpha * probability + beta / modulus, Fraction(1, 4))
                self.assertTrue(0 <= alpha and 0 <= beta and alpha + beta <= 1)
                for weight in (alpha, beta):
                    self.assertEqual(weight.denominator & (weight.denominator - 1), 0)
                if modulus == 8:
                    self.assertEqual((alpha, beta), (Fraction(9, 32), Fraction(1, 32)))
                    # sqrt(2) = X - X^3 at a primitive eighth root.
                    np.testing.assert_array_equal(
                        both, [7 * scale // 16, scale // 4, 0, -scale // 4],
                    )
                    np.testing.assert_array_equal(
                        law[1, 5], [3 * denominator // 8, -denominator // 4, 0,
                                    denominator // 4],
                    )


def verification_phases(modulus):
    """Run the zero-register sign between a residual test and its adjoint."""
    root = np.exp(2j * np.pi / modulus)
    h = np.ones((1, 1))
    while len(h) < modulus:
        h = np.kron(h, [[1, 1], [1, -1]]) / np.sqrt(2)
    phases = []
    for residue in range(modulus):
        test = h @ np.diag(root**(residue * np.arange(modulus))) @ h
        after = test[:, 0].copy()
        after[0] *= -1
        returned = test.conj().T @ after
        sign = -1 if residue == 0 else 1
        np.testing.assert_allclose(returned, sign * np.eye(modulus)[0], atol=1e-13, rtol=0)
        phases.append(returned[0])
    return np.array(phases)


class RelativeExtractionTests(unittest.TestCase):
    def test_nearest_mean_decoder_agrees_with_integer_scores(self):
        _, signs, _, estimates = probe_records(3)
        guesses = []
        for outcomes in signs:
            parity = int(outcomes[4] < 0)
            low = parity + 2 * int(outcomes[2 + parity] < 0)
            axis = ((1, 0), (1, 1), (0, 1), (-1, 1))[low]
            guesses.append(low + 4 * int(outcomes[:2] @ axis < 0))
        np.testing.assert_array_equal(estimates, guesses)

    def test_amplification_copy_and_reverse_on_every_eighth_root_sector(self):
        modulus = 8
        odd = range(1, modulus, 2)
        _, signs, phase, estimates = probe_records(3)
        amplitudes = ((1 + signs[None, :, :] * phase[:, None, :]) / 2).prod(axis=2)
        alpha, beta = map(float, calibration_weights(modulus, Fraction(7, 8)))
        phases = verification_phases(modulus)
        # Label modulus marks an invalid estimate of the denominator.
        ratios = np.array([
            [int(d) * pow(int(e), -1, modulus) % modulus if e % 2 else modulus
             for e in estimates] for d in estimates
        ])
        for a, b in product(range(modulus), odd):
            with self.subTest(numerator=a, denominator=b):
                records, candidates = [], []
                for s, t in product(range(modulus), odd):
                    d, e = t * (a + s * b) % modulus, t * b % modulus
                    records.append(np.outer(amplitudes[d], amplitudes[e]))
                    candidates.append(np.where(ratios == modulus, modulus, (ratios - s) % modulus))
                vector = np.r_[
                    np.sqrt(alpha / (modulus * len(odd))) * np.ravel(records),
                    np.full(modulus, np.sqrt(beta / modulus)), np.sqrt(1 - alpha - beta),
                ]
                labels = np.r_[np.ravel(candidates), np.arange(modulus), modulus]
                marked = np.where(labels == modulus, 1, phases[(a - b * labels) % modulus])
                answer = a * pow(b, -1, modulus) % modulus
                self.assertAlmostEqual(float(np.sum(abs(vector)**2)), 1, delta=1e-13)
                self.assertAlmostEqual(
                    float(np.sum(abs(vector[labels == answer])**2)), 0.25, delta=1e-13,
                )

                def reflect(state):
                    overlap = np.einsum("i,ij->j", vector.conj(), state)
                    return 2 * vector[:, None] * overlap - state

                amplified = reflect((marked * vector)[:, None])[:, 0]
                error = amplified - 2 * vector * (labels == answer)
                self.assertLess(np.sum(abs(error)**2), 1e-24)
                copied = np.zeros((len(vector), modulus), dtype=complex)
                copied[np.arange(len(vector)), labels % modulus] = amplified
                returned = marked.conj()[:, None] * reflect(copied)
                # XOR translations commute with all operations on the record.
                for old in range(modulus):
                    translated = returned[:, np.arange(modulus) ^ old]
                    translated[:, old ^ answer] -= vector
                    self.assertLess(np.sum(abs(translated)**2), 1e-24)
