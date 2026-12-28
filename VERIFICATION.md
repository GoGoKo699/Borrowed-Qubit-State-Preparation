# Reproducing the checks

Use Python 3.11 or 3.13 and NumPy. From a fresh checkout, run the following in the repository root.

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

After NumPy is installed the suite runs offline. The checks require no other repository, precomputed data, quantum SDK or accelerator. The [workflow](.github/workflows/validation.yml) runs the same tests on pull requests and pushes to the main branch.

## Generating a circuit

The [generator](preprocessing/prepare.py) uses the Python standard library.
Supply $`2^n`$ integer pairs in computational-basis order, most significant
bit first. Each integer represents a real or imaginary component in units
of $`2^{-n-15}`$. The caller supplies the one-unit accuracy guarantee of
[Theorem 4](paper/02-results.md#25-deterministic-classical-preprocessing).
The code checks the input shape and a necessary norm bound.

For example, prepare $`(|000\rangle+i|001\rangle-|110\rangle-i|111\rangle)/2`$
on three outputs with no auxiliary wires.

```python
from preprocessing import compile_state, native_gates

s = 1 << (3 + 15)
samples = [(s // 2, 0), (0, s // 2), (0, 0), (0, 0),
           (0, 0), (0, 0), (-s // 2, 0), (0, -s // 2)]
program = list(compile_state(samples, output_only=True))
print(sum(g[0] == "XOR" for g in program))     # 20
print(sum(1 for _ in native_gates(program)))   # 2740
```

The first count is the number of scalar lookups after removing constant
predicates. The second is the gate count for the reference expansion.
Both iterators yield operations in chronological order. Wire numbers
start at zero. The symbols `H`, `S`, `T`, `t` and `CX` denote H, S, T,
inverse T and CNOT. Each `("XOR", p, target, helper, table)` adds the
byte indexed by the first $`p`$ wires into the target modulo two,
returning the helper exactly.

The [compact input alternative](paper/12-word-lookup.md#an-optimal-length-input)
is decoded before calling `compile_state`. The [worked test](tests/test_compile_state.py)
encodes signed coordinates, recovers them from the bit stream, rounds
the normalized vector using integer square roots and replays the resulting
program. The generator's input format is unchanged.

The default layout uses ten index bits for large states, with two
external wires in the reference expansion. Set `output_only=True`
to use the output wires alone. The [reference expansion](preprocessing/reference.py)
streams a conjunction per marked address and uses the same implementation
for either direction of an exact self-adjoint XOR or sign. For the
approximate rotations it always reverses and adjoints the actual word.

The optimized lookup and T-layer scheduling algorithm is given in
[§8.10](paper/08-counts.md#810-generating-the-native-gate-list).
The executable expansion is for verifying the state construction and
does not implement the recursive clock schedule or achieve the paper's
asymptotic quantum gate and depth bounds.

## What is checked

| Proof step | Finite checks |
| --- | --- |
| [§3. Output reuse](tests/test_state_preparation.py) | Rational residual bounds, full amplification including leakage, a borrowed target entangled with a reference across sixteen queries, conditional phases and complex blocks |
| [§3.2. Sign selection](tests/test_walsh.py) | Conditional means, all ternary residuals through dimension eight, fourth moments and integer column replay |
| [§§3.4–3.5. Angle tables](tests/test_angles.py) | Rational bounds for the fixed constants, extreme ratios, zero blocks, phase cuts and both rotation layouts |
| [§3.4. Fixed words](tests/test_axes.py) | Outward-rounded integer enclosures for all thirty axes, plus numerical checks of both branches with literal adjoints |
| [Program replay](tests/test_compile_state.py) | Full reference circuits through four qubits and complete circuits with table permutations on eleven, twelve, thirteen and fifteen qubits |
| [Reference expansion](tests/test_reference.py) | Exact coefficients and phases on every input for small Boolean tables and selected larger ones |
| [§§4, 7.3 and 8.1. Lookup and counts](tests/test_lookup.py) | Every Boolean table and basis input through three address bits, literal phases, three-block fusion and rectangular shears on a linear basis |
| [§5.1. Arithmetic](tests/test_clock_arithmetic.py) | Layer disjointness, modular addition and its inverse on all operand pairs through nine bits, signed powers and return of the high bit |
| [§5.2. Calibration](tests/test_clock_extraction.py) | Exact dyadic averages at small moduli, decoding, amplified copy and actual reversal at modulus eight |
| [§§5 and 7.1. Operators](tests/test_clock_operators.py) | Orthogonal projectors, adjacent edge products, counter comparisons and window order |
| [§6. Routing](tests/test_key_routing.py) | Off-key mixing, reversible shuffles, ternary trees, Hankel packing and constructed cases requiring nonzero shifts |
| [§7.1. Alignment](tests/test_clock_alignment.py) | Four-visit products, disjoint edge sets, aligned shifts for every mismatch and odd label through four clocks, and seeded samples through 31 clocks |
| [§§8.5–8.6. Workspace budgets](tests/test_workspace_tradeoff.py) | Two traversal passes on every selector input through seven levels, a one-pass counterexample, controlled blocks and their inverses, four-corner lookup and rounding bank sizes |
| [§§8.7–8.8. Output wires alone](tests/test_output_only.py) | One-spare-bit conjunctions through twelve controls, one-helper lookup, exact signs on arbitrary reserved outputs, both choices of suffix target and the two-stage error bound |
| [§8.9. Counting](tests/test_width_counting.py) | Reconstruction of signed Pauli products from commutation and kernel data, including imaginary phases, compared with dense matrices and small Clifford+T circuits |
| [§9.5. Paired probes](tests/test_joint_return.py) | Recover a two-qubit measurement distribution from normalized Choi correlations with matching borrowed Y factors |
| [§10. Two filters](tests/test_precision_filters.py) | Extreme dyadics, two rounds of clipping by frequency classes, and 72 small state evolutions through all 32 amplification steps and the four-output suffix |
| [§§11–12. Words and lookup](tests/test_precision_words.py) | Exact center counterexample, geometric source, a long algebraic word under both embeddings, translated key sectors and two-bit lookup on arbitrary old values |
| [§13. Minor bound](tests/test_precision_bounds.py) | Multiplicities in the extreme tail of a parallel layer and integer norms of lattice points near one third |
| [§13. Joint return](tests/test_joint_return.py) | Pauli transfer sums against normalized entangled inputs, nonscalar determinants in both embeddings, a discarded helper, and a Bell pair whose marginals miss a phase change |
| [§13.5. Repeated roots](tests/test_joint_return.py) | Shifted Sylvester determinant from the discarded-helper circuit. Exact integer evaluations at 65 points check the degree-64 identity, including its order-20 zero and first nonzero coefficient. |
| [§13.6. Minor allowances](tests/test_precision_bounds.py) | Exact exponent tails at selected widths through 512 outputs and the two-reflection denominator bound |
| [§14. Initialized rotation](tests/test_precision_words.py) | Both threshold endpoints and amplification with 32 lanes and 2,048 comparison labels |
| §15. Coherent loading | [Literal row phases](tests/test_precision_filters.py) for a superposed address entangled with a reference and [address characters](tests/test_width_counting.py) of compressed Pauli products on a mixed borrowed wire |
| [§16. CCZ and clean conversion](tests/test_fixed_depth.py) | CCZ Pauli biases, 9,360 overlap ranks, both signed mask schedules on every input and 32,906 parity subsets in up to four variables |
| [§§16.3–16.4. Three layers](tests/test_fixed_depth.py) | Exact search over all signed two-qubit layer triples, plus a three-qubit example where the middle axes swap |
| [§§16.7–16.10. Mixed work and Bell return](tests/test_helper_bounds.py) | Five-wire projection counterexample, exact probe displacement, reference transpose, Pauli twirl, mismatch ranks, quadratic means and Fourier signs at the three cuts |
| [§16.11. Complementary bases](tests/test_helper_bounds.py) | Z and X scores with data leakage, the missing Pauli weights, and the triple with perfect mixed return but Bell probability $`9/16`$ |
| [§17. Gate budgets](tests/test_gate_budgets.py) | 65,536 third differences, bias inequalities, cut ranks, reindexed Bell overlaps against direct evolution, and the seven- and eight-gate CCZ schedules |
| [Manuscript navigation](tests/test_documents.py) | Internal links and heading anchors, chapter order and Markdown math delimiters |

## Fixed-accuracy depth checks

To run a single component, use a filename pattern. For the two fixed-accuracy chapters run

```bash
python -m unittest discover -s tests -p 'test_fixed_depth.py' -v
python -m unittest discover -s tests -p 'test_helper_bounds.py' -v
python -m unittest discover -s tests -p 'test_gate_budgets.py' -v
```

After the Cliffords are moved to the output, there are 211 signed layers on two qubits, including the empty layer. Of the $`211^3`$ triples, 50,599 map both borrowed generators to Paulis and hence admit a final Clifford restoring that qubit. None permutes the middle axes nontrivially. The separate three-qubit circuit exercises that possibility.

The five-wire example recovers two pure outputs even though the first-layer tensor need not vanish when its first argument lies in the constraint direction. This checks why §16.7 uses separate lifts in just the last two slots. For §16.10 a six-pair case attains the mismatch rank bound, and all 4,096 choices of masks and affine offsets test the quadratic mean. In §16.11 a Y error shows that the upper score inequality can be strict.

The path test generates 960 circuits on three data qubits with one or two borrowed wires. It compares the reindexed sum with direct evolution whenever all required endpoints are reachable. This includes multiple paths per endpoint and cuts where the borrowed rank drops. Both calculations use exact integer coefficients in the eighth-root basis. Reachability alone gives no guarantee of accuracy.

## Where the checks stop

The suite combines exact integer, rational and permutation checks with small floating-point matrices. These finite checks cannot establish asymptotic bounds or priority. The [proofs](paper/02-results.md) derive the resource bounds.

* **Substituted operations.** The state tests assume exact XORs, the lookup tests assume indicator shifts, and the workspace tests use completed bilinear operations and low-address lookups. The two-output error check models approximate vectors. Shifted routing checks full permutations on small instances and selected payloads on larger ones.
* **Variable precision.** The tests exercise individual operations. The translated-key test uses a reduced anticommutator representation and the initialized test starts from the sign table. The suite implements neither the full variable-precision generator nor the external fanout compilation.
* **Joint return.** The transfer formula is compared with the joint state for 36 isometries, including perturbed cases. The determinant examples use actual Clifford+T matrices. One discarded-helper example has all 15 nonempty principal minors nonzero. The characteristic polynomial comparison uses floating point, while the resultant identity uses exact arithmetic.

[Manuscript contents](README.md)
