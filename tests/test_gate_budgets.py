"""Exact phase, cut and return checks for the shared budgets in §17."""

from collections import Counter
from itertools import product
from random import Random
import unittest


def bit(x, a):
    return (x & a).bit_count() & 1


def combine(columns, index):
    result = 0
    for i, column in enumerate(columns):
        if index >> i & 1:
            result ^= column
    return result


def span(values):
    space = {0}
    for v in values:
        space |= {u ^ v for u in space}
    return space


def square(a, b):
    """Square a + b sqrt(2)."""
    return a*a + 2*b*b, 2*a*b


def nonnegative(a, b):
    if a >= 0 and b >= 0:
        return True
    if a < 0 and b < 0:
        return False
    return a*a >= 2*b*b if a >= 0 else 2*b*b >= a*a


def sample_circuit(rng, b, j, style):
    """Three data wires. Vary which borrowed wires receive a Hadamard."""
    width = 3 + b
    if style == 0:
        hs = [0, 1, 2] + [rng.randrange(3) for _ in range(j)]
    elif style == 1:
        hs = list(range(3 + min(j, b))) + [0] * max(0, j-b)
    else:
        hs = [rng.randrange(width) for _ in range(3+j)]
    gates = []
    for i in range(len(hs) + 1):
        for _ in range(2):
            control, target = rng.sample(range(width), 2)
            if style != 2 and control >= 3 and target >= 3:
                control = 0
            if style != 2 and target >= 3:
                control, target = target, control
            gates.append(("CX", control, target))
        gates.append(("S", rng.randrange(width), 2))
        active = rng.sample(range(width), rng.randrange(1, width+1))
        gates.append(("T", [(wire, rng.choice([1, -1])) for wire in active], None))
        if i < len(hs):
            gates.append(("H", hs[i], None))
    return gates


def evolve(gates, b):
    """Direct Bell overlap with CCZ, scaled by 2^(b+(3+h)/2).

    Use the four coefficients of 1, w, w^2, w^3 with w^4 = -1. Each
    Hadamard acts without its denominator. No path variables are used.
    """
    answer = [0] * 4
    for z in range(1 << b):
        state = {(z << 3, 0): 1}
        for gate, a, t in gates:
            out = Counter()
            for (y, k), value in state.items():
                if gate == "CX":
                    out[y ^ (((y >> a) & 1) << t), k] += value
                elif gate == "H":
                    low = y & ~(1 << a)
                    out[low, k] += value
                    out[low | (1 << a), k] += -value if y >> a & 1 else value
                else:
                    phases = [(a, t)] if gate == "S" else a
                    delta = sum(e * ((y >> i) & 1) for i, e in phases)
                    exponent = (k + delta) % 8
                    out[y, exponent % 4] += -value if exponent >= 4 else value
            state = {key: v for key, v in out.items() if v}
        for (y, k), value in state.items():
            if y >> 3 == z:
                answer[k] += -value if y % 8 == 7 else value
    return answer


def path_data(gates, b):
    """Linear wire labels on the initial b bits followed by h path bits."""
    rows = [0]*3 + [1 << i for i in range(b)]
    h = 0
    terms, layers, cuts = [], [], []
    for gate, a, t in gates:
        cuts.append(rows.copy())
        if gate == "CX":
            rows[t] ^= rows[a]
        elif gate == "H":
            value = 1 << (b+h)
            terms.append((4, rows[a], value))
            rows[a] = value
            h += 1
        elif gate == "S":
            terms.append((2, rows[a], None))
        else:
            layers.append([rows[i] for i, _ in a])
            terms.extend((e, rows[i], None) for i, e in a)
    cuts.append(rows)
    return h, terms, layers, cuts


def read(rows, path):
    return sum(bit(v, path) << i for i, v in enumerate(rows))


class GateBudgetTests(unittest.TestCase):
    def test_third_differences_and_bias(self):
        # All subsets of the seven nonzero parities, repeated directions included.
        signatures = set()
        for mask in range(128):
            forms = [i+1 for i in range(7) if mask >> i & 1]
            phase = [sum(bit(x, v) for v in forms) for x in range(8)]
            tensor = []
            for a, b, c in product(range(8), repeat=3):
                diff = (phase[a ^ b ^ c] - phase[a ^ b] - phase[b ^ c] - phase[a ^ c]
                        + phase[a] + phase[b] + phase[c] - phase[0])
                value = sum(bit(a, v)*bit(b, v)*bit(c, v) for v in forms) % 2
                self.assertEqual(diff % 8, 4*value)
                tensor.append(value)
            signatures.add(tuple(tensor))
            bias_sum = len(tensor) - 2*sum(tensor)
            hist = Counter((i-j) % 8 for i in phase for j in phase)
            # Twice the squared modulus of the unnormalized phase sum.
            norm = (2*(hist[0]-hist[4]), hist[1]+hist[7]-hist[3]-hist[5])
            a, b = square(*square(*norm))
            self.assertTrue(nonnegative(16 * 8**5 * bias_sum - a, -b))
        self.assertEqual(len(signatures), 128)

    def test_ccz_schedules_and_missing_borrowed_phase(self):
        # Mobius inversion tests the residual modulo diagonal Cliffords.
        matches = []
        for mask in range(128):
            forms = [i+1 for i in range(7) if mask >> i & 1]
            coeff = [4*(x == 7) - sum(bit(x, f) for f in forms) for x in range(8)]
            for unit in (1, 2, 4):
                for x in range(8):
                    if x & unit:
                        coeff[x] -= coeff[x ^ unit]
            if all(coeff[x] % (1 << x.bit_count()) == 0 for x in range(1, 8)):
                matches.append(forms)
        self.assertEqual(matches, [list(range(1, 8))])
        plain = [[1, 2, 4], [3, 5, 7], [6]]
        augmented = [[0, 1, 2, 4], [7, 6, 5, 3]]
        self.assertEqual(sorted(sum(plain, [])), matches[0])
        self.assertEqual(sorted(sum(augmented, [])), list(range(8)))
        for layer in plain:
            self.assertEqual(len(span(layer)), 1 << len(layer))
        for layer in augmented:
            self.assertEqual(len(span(8 | a for a in layer)), 16)
        for x, z in product(range(8), range(2)):
            terms = [(-1)**(1+a.bit_count()) * (z ^ bit(a, x)) for a in range(8)]
            goal = 4*(x == 7)
            self.assertEqual(sum(terms) % 8, goal)
            self.assertEqual((sum(terms[1:]) - goal) % 8, z)

    def check_paths(self, gates, b):
        h, terms, layers, cuts = path_data(gates, b)
        # Solve the endpoint constraints by enumeration, then use one
        # solution for each unit vector to build a linear section.
        section, kernel = {}, []
        for path in range(1 << (b+h)):
            y = read(cuts[-1], path)
            if y >> 3 == path % (1 << b):
                section.setdefault(y, path)
                if y == 0:
                    kernel.append(path)
        if len(section) < 1 << (3+b):
            self.assertLessEqual(len(section), 1 << (2+b))
            return None
        cols = [section[1 << i] for i in range(3+b)]
        p = len(kernel).bit_length() - 1
        j = h - 3
        self.assertEqual(len(kernel), 1 << p)
        self.assertLessEqual(p, j)

        def zpart(row):
            return sum(bit(u, row) << i for i, u in enumerate(cols[3:]))

        losses = [b - (len(span(map(zpart, cut))).bit_length()-1) for cut in cuts]
        self.assertLessEqual(max(losses), j-p)
        pivots = []
        for layer in layers:
            for row in layer:
                if zpart(row) not in span(map(zpart, pivots)):
                    pivots.append(row)
        self.assertLessEqual(max(map(len, layers)), h-p+len(pivots))

        # Add a borrowed input shift to each data column, killing all
        # independent pivots simultaneously without changing the data.
        for i in range(3):
            shifts = (cols[i] ^ combine(cols[3:], z) for z in range(1 << b))
            cols[i] = next(u for u in shifts if read(pivots, u) == 0)
            self.assertEqual(read(cuts[-1], cols[i]) % 8, 1 << i)
        hist = Counter()
        for w, v, x in product(range(1 << b), kernel, range(8)):
            base = combine(cols[3:], w) ^ v
            path = combine(cols[:3], x) ^ base
            self.assertEqual(read(cuts[-1], path), x | ((path % (1 << b)) << 3))
            self.assertEqual(read(pivots, path), read(pivots, base))
            exponent = sum(c * bit(a, path) * (1 if t is None else bit(t, path))
                           for c, a, t in terms) - 4*(x == 7)
            hist[exponent % 8] += 1
        # The number of terms over the common denominator is 2^(p-j/2).
        size = sum(hist.values())
        self.assertEqual(size**2 * (1 << j), 1 << (2*b+3+h+2*p))
        if j == 0 and len(hist) > 1:
            self.assertLessEqual(8 * max(hist.values()), 7 * size)
        self.assertEqual([hist[i]-hist[i+4] for i in range(4)], evolve(gates, b))
        return p, j-p, max(losses), len(pivots)

    def test_reindexed_bell_overlap(self):
        rng = Random(240126)
        covered = Counter()
        for b, j, style, _ in product((1, 2), range(5), range(3), range(32)):
            result = self.check_paths(sample_circuit(rng, b, j, style), b)
            if result is None:
                continue
            p, extra, lost, pivots = result
            covered["minimal"] += j == 0
            covered["multiple"] += p > 0
            covered["both"] += p > 0 and extra > 0
            covered["lost"] += lost > 0
            covered["pivots"] += pivots
        for event in ("minimal", "multiple", "both", "lost", "pivots"):
            self.assertGreater(covered[event], 0, event)
