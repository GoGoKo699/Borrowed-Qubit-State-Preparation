"""Exact checks of the CCZ threshold and the 1–3–4 separation in §16."""

from collections import Counter, defaultdict
from itertools import combinations, product
import unittest

import numpy as np


def bit(x, y):
    return (x & y).bit_count() & 1


def span(rows):
    space = {0}
    for row in rows:
        space |= {v ^ row for v in space}
    return space


def stabilizing_shifts(phases):
    """Return a bit mask of nonzero shifts for each row of mod-eight exponents."""
    n = phases.shape[1]
    x = np.arange(n)
    units = [1 << i for i in range(n.bit_length() - 1)]
    bits = (x[:, None] >> np.arange(len(units))) & 1
    masks = np.zeros(len(phases), dtype=np.int64)
    for a in range(1, n):
        # Removing the constant leaves four times a linear bit precisely
        # when a Z string can compensate this shift on a full-support state.
        diff = (phases[:, x ^ a] - phases - phases[:, [a]] + phases[:, [0]]) % 8
        values = diff[:, units]
        valid = (values % 4 == 0).all(axis=1) & (diff == values @ bits.T % 8).all(axis=1)
        masks |= valid.astype(np.int64) << a
    return masks


class PhaseTests(unittest.TestCase):
    def test_ccz_phases_and_pauli_biases(self):
        self.assertEqual(len(span([4, 5, 6])), 8)
        for x, y, z in product(range(2), repeat=3):
            u, v, w = z, x ^ z, y ^ z
            phase = u - v - w + (u ^ v ^ w)
            self.assertEqual(phase, 4*x*y*z - 2*x*y)
            # H maps the third bit to xy, so S adds 2xy before the last H.
            self.assertEqual((phase + 2*x*y) % 8, 4*x*y*z)
            seven = x + y + z - (x ^ y) - (y ^ z) - (x ^ z) + (x ^ y ^ z)
            self.assertEqual(seven, 4*x*y*z)

        # Numerators over eight, omitting the Pauli's overall phase.
        counts = Counter()
        for a, b in product(range(8), repeat=2):
            value = sum((-1)**((x == 7) + ((x ^ a) == 7) + bit(x, b)) for x in range(8))
            if b == 0:
                self.assertEqual(value, 4 if a else 8)
            counts[abs(value)] += 1
        self.assertEqual(counts, {0: 35, 4: 28, 8: 1})

    def test_signed_mask_layers(self):
        schedules = {
            3: [(1, 2, 4), (3, 5, 7), (6,)],
            4: [(1, 2, 4, 8), (3, 6, 12, 11), (5, 10, 7, 14), (15, 13, 9)],
        }
        for width, layers in schedules.items():
            d = 1 << width
            self.assertEqual(len(layers), width)
            masks = [v for layer in layers for v in layer]
            self.assertEqual(sorted(masks), list(range(1, d)))
            for layer in layers:
                self.assertEqual(len(span(layer)), 1 << len(layer))
            for sign, u, z in product((-1, 1), range(2), range(d)):
                exponent = -sign * sum(u ^ bit(v, z) for v in masks)
                residual = 4 if width == 3 and z else 0
                self.assertEqual((exponent - sign*u) % 8, residual)

    def test_overlap_rank(self):
        cases = 0
        for r in range(1, 5):
            n = 1 << r
            units = [1 << j for j in range(r)]
            for a, b, alt, shift in product(range(n), range(n), range(2), range(n)):
                rows = units + [a, b]
                active = [(v, (-1)**(j*alt)) for j, v in enumerate(rows) if bit(v, shift)]
                # Binary rows of M^t diag(w) M, with w = M shift.
                gram = [0] * r
                for v, _ in active:
                    for j, unit in enumerate(units):
                        if v & unit:
                            gram[j] ^= v
                support_size = len(span(gram))
                # Strip the constant eighth root. The remaining Fourier
                # coefficients have Gaussian integer numerators over n.
                q = [-sum(s * bit(v, x) for v, s in active) % 4 for x in range(n)]
                nonzero = 0
                for char in range(n):
                    hist = [0] * 4
                    for x, exponent in enumerate(q):
                        hist[exponent] += 1 - 2*bit(x, char)
                    square = (hist[0] - hist[2])**2 + (hist[1] - hist[3])**2
                    if square:
                        self.assertEqual(square * support_size, n*n)
                        nonzero += 1
                self.assertEqual(nonzero, support_size)
                cases += 1
        self.assertEqual(cases, 9360)

    def test_parity_reduction(self):
        # Modulo diagonal Cliffords we need just subsets of the nonzero forms.
        total = 0
        for r in range(1, 5):
            n = 1 << r
            x = np.arange(n)
            units = [1 << i for i in range(r)]
            bits = (x[:, None] >> np.arange(r)) & 1
            subsets = (np.arange(1 << (n-1))[:, None] >> np.arange(n-1)) & 1
            forms = np.array([[bit(a, b) for b in range(n)] for a in range(1, n)])
            phases = subsets @ forms % 8
            masks = stabilizing_shifts(phases)
            for mask in np.unique(masks):
                shifts = {a for a in range(1, n) if mask & (1 << a)} | {0}
                basis = []
                for v in sorted(shifts):
                    if v not in span(basis):
                        basis.append(v)
                self.assertEqual(span(basis), shifts)
                d = len(basis)
                for v in units:
                    if v not in span(basis):
                        basis.append(v)
                # Order by coefficients in this basis, stabilizing shifts first.
                order = [0]
                for v in basis:
                    order += [i ^ v for i in order]
                p = phases[masks == mask][:, order]
                total += len(p)
                clifford = np.zeros_like(p)
                for i in range(d):
                    a = p[:, [units[i]]]
                    self.assertTrue((a % 2 == 0).all())
                    clifford += a * bits[:, i]
                    for j in range(i+1, r):
                        b = p[:, [units[i] ^ units[j]]] - a - p[:, [units[j]]]
                        self.assertTrue((b % 4 == 0).all())
                        clifford += b * bits[:, i] * bits[:, j]
                tail = p[:, ::1 << d]
                self.assertTrue(((p - clifford - tail[:, x >> d]) % 8 == 0).all())
                self.assertFalse(stabilizing_shifts(tail).any())
        self.assertEqual(total, 32906)


# The third axis from the end holds coefficients in the basis 1,w,w^2,w^3
# for w = exp(i pi/4). Extra leading axes let us multiply batches at once.
def multiply(a, b):
    result = np.zeros(np.broadcast_shapes(a.shape, b.shape), dtype=np.int64)
    for i, j in product(range(4), repeat=2):
        term = a[..., i, :, :] @ b[..., j, :, :]
        result[..., (i+j) % 4, :, :] += term if i+j < 4 else -term
    return result


def adjoint(a):
    result = a.swapaxes(-1, -2)[..., [0, 3, 2, 1], :, :].copy()
    result[..., 1:, :, :] *= -1
    return result


def pauli(label, n=4):
    """Hermitian Pauli with X mask x, Z mask z and label x + n*z."""
    z, x = divmod(label, n)
    result = np.zeros((4, n, n), dtype=np.int64)
    for a in range(n):
        exponent = (2*(x & z).bit_count() + 4*bit(z, a)) % 8
        result[exponent % 4, a ^ x, a] = 1 if exponent < 4 else -1
    return result


def scaled_layer(layer, n=4):
    """Return four times the unitary, with at most two signed rotations."""
    identity = pauli(0, n)
    result = identity
    for v, sign in layer:
        # Twice the rotation is I + P + w^sign (I - P) up to global phase.
        axis = pauli(v, n)
        shifted = np.roll(identity - axis, sign, axis=0)
        shifted[0 if sign == 1 else -1] *= -1
        result = multiply(result, identity + axis + shifted)
    return result * (4 >> len(layer))


def bracket(a, b):
    return bit(a % 4, b // 4) ^ bit(b % 4, a // 4)


def signed_layers():
    for size in range(3):
        for axes in combinations(range(1, 16), size):
            if not any(bracket(a, b) for a, b in combinations(axes, 2)):
                for signs in product((1, -1), repeat=size):
                    yield tuple(zip(axes, signs))


def split_outer(axes, x, z):
    classes = defaultdict(list)
    for a in axes:
        classes[bracket(x, a) + 2*bracket(z, a)].append(a)
    kept = [group[0] for key, group in classes.items() if key and len(group) == 1]
    return kept, set(axes) - set(kept)


def shear(axes, probe, label):
    result = label
    for v in axes:
        if bracket(probe, v) and bracket(label, v):
            result ^= v
    return result


class ThreeLayerTests(unittest.TestCase):
    def check_core(self, first, middle, last, xout, zout):
        # Wire 0 is data. The borrowed input generators have labels 2 and 8.
        self.assertTrue(bracket(xout, zout))
        left, e1 = split_outer(first, 2, 8)
        right, e3 = split_outer(last, xout, zout)
        core = left + list(middle) + right
        self.assertFalse(any(bracket(a, b) for a, b in combinations(core, 2)))
        space = span(middle)
        generators = (1, 2, 4, 8)
        swaps = False
        for p, q in ((2, xout), (8, zout), (10, xout ^ zout)):
            perm = tuple(shear(first, p, v) for v in middle)
            self.assertEqual(set(perm), set(middle))
            self.assertEqual(perm, tuple(shear(last, q, v) for v in middle))
            swaps |= perm != middle
            for x in generators:
                self.assertIn(shear(first, p, x) ^ shear(last, q, x), space)
            if any(bracket(p, a) for a in e1) or any(bracket(q, a) for a in e3):
                continue
            for x, y in product(generators, repeat=2):
                value = sum(bracket(p, v)*bracket(x, v)*bracket(y, v) for v in core)
                self.assertEqual(value % 2, 0)
        return swaps, bool(left or right)

    def test_signed_layer_triples(self):
        layers = list(signed_layers())
        positive = [all(s == 1 for _, s in layer) for layer in layers]
        self.assertEqual((len(layers), sum(positive)), (211, 61))
        axes = [tuple(v for v, _ in layer) for layer in layers]
        r = np.stack([scaled_layer(layer) for layer in layers])
        paulis = np.stack([pauli(v) for v in range(16)])
        for x, z in combinations(range(1, 16), 2):
            np.testing.assert_array_equal(
                multiply(paulis[x], paulis[z]),
                (-1)**bracket(x, z) * multiply(paulis[z], paulis[x]),
            )
        self.assertTrue((multiply(r, adjoint(r)) == 16*paulis[0]).all())

        # Compare X and Z after two layers to every signed Pauli pulled
        # back by the third layer. Both sides use denominator 256.
        last = r[:, None]
        pulled = 16 * multiply(multiply(adjoint(last), paulis[None, 1:]), last)
        inverse = defaultdict(dict)
        for c, images in enumerate(pulled):
            for v, image in enumerate(images, 1):
                for sign in (1, -1):
                    record = inverse[(sign * image).tobytes()]
                    self.assertNotIn(c, record)
                    record[c] = v

        checked = {}
        matches = all_positive = swaps = singletons = 0
        for a, first in enumerate(r):
            prefix = multiply(r, first)[:, None]
            forward = multiply(multiply(prefix, paulis[None, [2, 8]]), adjoint(prefix))
            for b, (x, z) in enumerate(forward):
                xs = inverse.get(x.tobytes(), {})
                zs = inverse.get(z.tobytes(), {})
                for c in xs.keys() & zs.keys():
                    # The structural conclusions depend only on the unsigned
                    # axes and the Pauli labels available to the final Clifford.
                    key = axes[a], axes[b], axes[c], xs[c], zs[c]
                    if key not in checked:
                        checked[key] = self.check_core(*key)
                    swap, singleton = checked[key]
                    matches += 1
                    all_positive += positive[a] and positive[b] and positive[c]
                    swaps += swap
                    singletons += singleton
        self.assertEqual((matches, all_positive, swaps, singletons), (50599, 1936, 0, 47808))

    def test_middle_axis_swap(self):
        # Two data wires and one borrowed wire. A acts on Z1 Zb and Z2 Zb.
        # B acts on XX and YY. The borrowed X induces the swap absent above.
        xx, yy = 3, 3 + 3*8
        a = scaled_layer([(5*8, -1), (6*8, -1)], 8)
        b = scaled_layer([(xx, -1), (yy, -1)], 8)
        np.testing.assert_array_equal(multiply(multiply(adjoint(a), b), a), 16*b)
        q = multiply(multiply(a, pauli(4, 8)), adjoint(a))
        for source, target in ((xx, yy), (yy, xx)):
            image = multiply(multiply(q, pauli(source, 8)), adjoint(q))
            expected = 256*pauli(target, 8)
            self.assertTrue(np.array_equal(image, expected) or np.array_equal(image, -expected))
