# Reproducing the checks

Use Python 3.11 or 3.13 and NumPy. From a fresh checkout, run the following in the repository root.

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

For a single component, use a filename pattern. For example, this runs the state preparation checks.

```bash
python -m unittest discover -s tests -p 'test_state_preparation.py' -v
```

After NumPy is installed the suite runs offline. The checks require no other repository, precomputed data, quantum SDK or accelerator. The [workflow](.github/workflows/validation.yml) runs the same tests on pull requests and pushes to the main branch.

## What is checked

| Proof step | Finite checks |
| --- | --- |
| [§3. Output reuse](tests/test_state_preparation.py) | Rational residual bounds, full amplification including leakage, a borrowed target entangled with a reference across sixteen queries, conditional phases and complex blocks |
| [§§4, 7.3 and 8.1. Lookup and counts](tests/test_lookup.py) | Every Boolean table and basis input through three address bits, literal phases, three-block fusion and rectangular shears on a linear basis |
| [§5.1. Arithmetic](tests/test_clock_arithmetic.py) | Layer disjointness, modular addition and its inverse on all operand pairs through nine bits, signed powers and return of the high bit |
| [§5.2. Calibration](tests/test_clock_extraction.py) | Exact dyadic averages at small moduli, decoding, amplified copy and actual reversal at modulus eight |
| [§§5 and 7.1. Operators](tests/test_clock_operators.py) | Orthogonal projectors, adjacent edge products, counter comparisons and window order |
| [§6. Routing](tests/test_key_routing.py) | Off-key mixing, reversible shuffles, ternary trees, Hankel packing and constructed cases requiring nonzero shifts |
| [§7.1. Alignment](tests/test_clock_alignment.py) | Four-visit products, disjoint edge sets, aligned shifts for every mismatch and odd label through four clocks, and seeded samples through 31 clocks |
| [§§8.5–8.6. Workspace budgets](tests/test_workspace_tradeoff.py) | Two traversal passes on every selector input through seven levels, a one-pass counterexample, controlled blocks and their inverses, four-corner lookup and rounding bank sizes |
| [§§8.7–8.8. Output wires alone](tests/test_output_only.py) | One-spare-bit conjunctions through twelve controls, one-helper lookup, exact signs on arbitrary reserved outputs, both choices of suffix target and the two-stage error bound |
| [§8.9. Counting](tests/test_width_counting.py) | Reconstruction of signed Pauli products from commutation and kernel data, including imaginary phases, compared with dense matrices and small Clifford+T circuits |
| [Manuscript navigation](tests/test_documents.py) | Internal links and heading anchors, chapter order and Markdown math delimiters |

## Where the checks stop

Exact integer, rational and permutation checks are supplemented with small floating-point complex matrices. Some tests substitute an operation's proved action. For instance the state tests use exact XORs, and the lookup tests use indicator shifts. The larger shifted-routing cases track selected payloads. Small instances check the full permutation. The workspace tests use completed bilinear operations and low-address lookups. The two-output error check models approximate vectors, and the Pauli tests verify finite reconstructions. Neither test supplies an asymptotic lower bound.

The suite does not build a universal suffix net, compile every recursive circuit to elementary gates, prove an asymptotic bound or certify priority. The [proof](paper/02-results.md) supplies the reasoning that connects the component identities to one circuit.

[Manuscript contents](README.md)
