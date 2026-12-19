"""Replay complete state programs, retaining literal output phases.

Small cases execute every emitted reference gate. Larger cases replace each
completed XOR by its table permutation and multiply adjacent one-qubit gates
on the same wire before applying them. The latter exercise the full prefix
and suffix without materializing an exponential list of minterms per XOR.
"""

from itertools import product
from math import isqrt
import unittest

import numpy as np

from preprocessing import compile_state, native_gates


LOCAL = {
    "H": np.array([[1, 1], [1, -1]]) / np.sqrt(2),
    "S": np.diag([1, 1j]),
    "T": np.diag([1, np.exp(1j * np.pi / 4)]),
    "t": np.diag([1, np.exp(-1j * np.pi / 4)]),
}


def replay(program, n, output_only, expand):
    """Carry one column per initial basis vector of the borrowed register."""
    width = n if output_only else n + 2
    borrowed = 1 << (width - n)
    rows = np.arange(1 << width)
    state = np.zeros((len(rows), borrowed), dtype=complex)
    state[:borrowed] = np.eye(borrowed)

    def local(wire, matrix):
        view = state.reshape(1 << wire, 2, -1)
        view[:] = matrix @ view

    pending = None
    gates = native_gates(program) if expand else program
    for gate in gates:
        name = gate[0]
        if pending is not None and (name not in LOCAL or gate[1] != pending):
            local(pending, matrix)
            pending = None
        if name in LOCAL:
            _, wire = gate
            if not 0 <= wire < width:
                raise AssertionError("local gate outside the wire budget")
            if expand:
                local(wire, LOCAL[name])
            else:
                matrix = LOCAL[name] if pending is None else LOCAL[name] @ matrix
                pending = wire
            continue
        if name == "CX":
            _, control, target = gate
            if not 0 <= control < width or control == target:
                raise AssertionError("invalid CX control")
            toggles = (rows >> (width - 1 - control)) & 1
        elif name == "XOR" and not expand:
            _, p, target, _, table = gate
            truth = np.frombuffer(table, dtype=np.uint8).astype(np.intp)
            toggles = truth[rows >> (width - p)]
        else:
            raise AssertionError(f"unexpected gate {name}")
        if not 0 <= target < width:
            raise AssertionError("target outside the wire budget")
        state = state[rows ^ (toggles << (width - 1 - target))]
    if pending is not None:
        local(pending, matrix)
    return state.reshape(1 << n, borrowed, borrowed)


def random_target(n, seed):
    rng = np.random.default_rng(seed)
    v = rng.normal(size=1 << n) + 1j * rng.normal(size=1 << n)
    return v / np.linalg.norm(v)


class CompileStateTests(unittest.TestCase):
    def check_program(self, target, output_only, expand):
        n = len(target).bit_length() - 1
        scale = 1 << (n + 15)
        samples = [(round(z.real * scale), round(z.imag * scale)) for z in target]
        program = list(compile_state(samples, output_only=output_only))
        budget = n if output_only else n + 2
        queries = [op for op in program if op[0] == "XOR"]
        self.assertLessEqual(len(queries), 526 if output_only else 376)
        for _, p, site, helper, table in queries:
            self.assertTrue(0 <= p <= site < budget)
            self.assertTrue(p <= helper < budget)
            self.assertNotEqual(site, helper)
            self.assertIsInstance(table, bytes)
            self.assertEqual(len(table), 1 << p)
            self.assertLessEqual(max(table), 1)
        if n > (12 if output_only else 10):
            # All eight prefix signs act on the same target and helper.
            p = n - 2 if output_only else n
            self.assertEqual([op[1:4] for op in queries[:16]], [(p, p, p + 1)] * 16)
            self.assertGreater(len(queries), 16)

        actual = replay(program, n, output_only, expand)
        vector = actual[:, 0, 0]
        self.assertLess(np.linalg.norm(vector - target), 631 / 65536)
        # This complete input-column check also tests off-diagonal leakage
        # and phase differences between borrowed inputs entangled with a reference.
        identity = np.eye(actual.shape[1])
        self.assertLess(np.linalg.norm(actual - vector[:, None, None] * identity), 1e-10)

    def test_literal_reference_circuits(self):
        for n, output_only in product((1, 2, 3, 4), (False, True)):
            with self.subTest(n=n, output_only=output_only):
                self.check_program(random_target(n, 501 + n), output_only, expand=True)

    def test_literal_phase_on_a_single_nonzero_amplitude(self):
        for output_only in (False, True):
            self.check_program(np.array([0, 0, -1j, 0]), output_only, expand=True)

    def test_full_prefix_and_suffix(self):
        for n, output_only in ((11, False), (12, False), (13, True), (15, True)):
            with self.subTest(n=n, output_only=output_only):
                self.check_program(random_target(n, 907 + n), output_only, expand=False)

    def test_zero_blocks_after_rounding(self):
        # Values below half a grid unit disappear from half the blocks.
        # Keep those entries in the reference vector for the error check.
        for n, paired in ((12, False), (15, True)):
            target = random_target(n, 711 + n)
            target[:len(target) // 2] = (1 - 1j) / (1 << (n + 18))
            target /= np.linalg.norm(target)
            self.check_program(target, paired, expand=False)

    def test_short_descriptions_feed_the_same_compiler(self):
        # §12.5. Include a large unary quotient and both signs.
        for n in (1, 4, 7):
            for target in (random_target(n, 672 + n), -1j * np.eye(1, 1 << n)[0]):
                h, t = (n + 2) // 2, 15
                z = [int(x * (1 << (h+t))) for v in target for x in (v.real, v.imag)]
                stream = "".join(str(int(x < 0)) + format(abs(x) % (1 << t), f"0{t}b")
                                 + "1" * (abs(x) >> t) + "0" for x in z)
                self.assertLessEqual(len(stream), (2*t + 8) * (1 << n))
                pos, recovered = 0, []
                for _ in range(2 << n):
                    stop = stream.index("0", pos + t + 1)
                    high = stop - (pos + t + 1)
                    low = int(stream[pos+1:pos+t+1], 2)
                    recovered.append((-1)**int(stream[pos]) * ((high << t) + low))
                    pos = stop + 1
                self.assertEqual((recovered, pos), (z, len(stream)))
                scale = 1 << (n+t)
                total = sum(x*x for x in recovered)
                fine = [(-1 if x < 0 else 1)*isqrt((scale*x)**2 // total)
                        for x in recovered]
                for x, y in zip(z, fine):
                    self.assertLessEqual(y*y*total, (scale*x)**2)
                    self.assertLess((scale*x)**2, (abs(y)+1)**2*total)
                samples = list(zip(fine[::2], fine[1::2]))
                program = compile_state(samples, output_only=True)
                state = replay(program, n, output_only=True, expand=False)
                self.assertLess(np.linalg.norm(state[:, 0, 0] - target), 635 / 65536)

    def test_reject_bad_lengths_numerators_and_norms(self):
        scale = 1 << 16
        for bad in ([], [(1, 0)], [(0, 0)] * 3, [(0, 0)] * 2,
                    [(scale - 3, 0), (0, 0)], [(0, scale + 3), (0, 0)],
                    [(scale, 0), (1, 2, 3)]):
            with self.assertRaises(ValueError):
                list(compile_state(bad))
        with self.assertRaises(TypeError):
            list(compile_state([(float(scale), 0), (0, 0)]))


if __name__ == "__main__":
    unittest.main()
