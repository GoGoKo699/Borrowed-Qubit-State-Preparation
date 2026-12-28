# Source and scope

The signed-clock construction comes from [Hopf Frame Compilation](REFERENCES.md#hopf-frame-compilation), [v1.1.0](https://github.com/GoGoKo699/Hopf-Frame-Compilation/releases/tag/v1.1.0) ([d4c1278](https://github.com/GoGoKo699/Hopf-Frame-Compilation/tree/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877)). The proofs and checks here have no runtime dependency on that project.

## What changed

The [earlier statement](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/manuscript/PUBLICATION_SCOPE.md) prepares a state through a prescribed frame with one initialized ancilla and a joint error guarantee. [Theorem 1](paper/02-results.md#22-the-state-preparation-theorem) prescribes only the output vector. Its proof uses ten output qubits twice, keeps the residual amplitude in the output space and makes every auxiliary operation return its borrowed inputs exactly. The subsequent [layerwise frame proof](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/af5e0f0674431d78c748e9d78f464cf0629d69a0/docs/ZERO_CLEAN_FRAMES.md) uses our lookup and rotation lemmas on arbitrary inputs. It processes the levels sequentially. No proof here depends on that later result.

## The workspace theorem

[Theorem 3](paper/02-results.md#24-the-workspace-tradeoff) extends the [first release](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/tree/v1.0.0) to arbitrary budgets. Its selected blocks adapt the [two-pass traversal](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/docs/BLOCKED_BILINEAR_LOOKUP.md#2-select-a-bilinear-block-with-dirty-traversal) to a single output, one temporary target and the rectangular CNOT bound. The one-helper lookup and the two reserved outputs in §§8.7–8.8 extend the state argument to zero external wires. The lower bound in §8.9 builds on [prior Pauli counting](REFERENCES.md#lks).

## Classical preprocessing

[Theorem 4](paper/02-results.md#25-deterministic-classical-preprocessing) replaces the earlier terminating search with a bit-complexity bound. The paper now gives a deterministic Walsh sign construction, explicit controlled rotations and a cost analysis of the clock choices and circuit generation. The [reference code](VERIFICATION.md#generating-a-circuit) implements the target-dependent steps and a simple expansion of exact lookup for testing.

## Precision and initialization

[Theorems 5 and 6](paper/02-results.md#26-precision-and-workspace) extend the [fixed-error paper](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/tree/6f8c1fa1a7571c06dcc29ab93dbf421d051876a5). The variable-precision construction uses two amplitude filters and a table of algebraic words.

* [Section 11](paper/11-rotations.md) uses the [geometric Majorana source](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/docs/OPERATOR_SOURCE_COMPILER.md) for dyadic scalars on unknown wires. The paired centers bound both field embeddings before exact amplification and removal of the eight-bit key.
* [Section 12](paper/12-word-lookup.md) specializes the [parallel bilinear word query](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/research/depth/PARALLEL_BILINEAR_WORD_QUERY.md) to stacked binary matrices and combines it with the indicator and rectangular shear of this paper.
* The [earlier frame argument](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/research/depth/PRECISION_COUNT_DEPTH_TRADEOFF.md) already contains the one-third witness, the layer estimate and a determinant modulo three. [Section 13](paper/13-lower-bounds.md) handles a prescribed state column and discarded initialized helpers. The same joint test bounds the borrowed correlation matrix for both the fixed witness and typical targets. For the latter, [§13.5](paper/13-lower-bounds.md#135-approximate-return-for-typical-targets) uses a shifted resultant in place of the [earlier exact-return lattice argument](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/2ce466285f4e5f46c69b4c006c77a3fa5997fba4/paper/13-lower-bounds.md#135-exact-return-and-a-column-of-the-density-matrix).
* [Section 14](paper/14-initialization.md) builds on [exact clean rotations](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/research/depth/EXACT_RETURN_LINEAR_CLEAN_ROTATIONS.md) and the [clean-space tradeoff](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/research/depth/CLEAN_SPACE_PRECISION_DEPTH.md). The elementary tree comparison and the faster proof using [exact depth reduction](REFERENCES.md#fs) are given separately.

## Initialization at fixed accuracy

[Theorems 7–9](paper/02-results.md#28-initialization-at-fixed-accuracy) hold the error fixed while the target grows. The CCZ and cubic phase arguments combine [parallel parity phases](REFERENCES.md#circuit-ingredients) and [phase-polynomial methods](REFERENCES.md#phase-polynomials-and-scheduling) with different tests of the work register.

* [§§16.3–16.6](paper/16-fixed-depth.md#163-three-layers-with-exact-return) retain the [earlier one-versus-four bound](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/blob/4c28a155471e461e75ba60279fbda2743103633a/paper/02-results.md#28-initialization-at-fixed-accuracy) with its sharper exceptional fraction under operator return. Both conversions start from an exact one-layer preparation with all clean helpers returned to zero.
* [§16.7](paper/16-fixed-depth.md#167-two-layers-with-mixed-helpers) counts near-pure outputs with unlimited discarded mixed work. The matching schedule uses the [Campbell–Howard columns](REFERENCES.md#phase-polynomials-and-scheduling). [§§16.8–16.10](paper/16-fixed-depth.md#168-three-layers-with-a-reference) bound three-layer success on one entangled input without assuming operator return. The [complementary-basis test](REFERENCES.md#testing-the-helpers) transfers that bound to product inputs.
* [Section 17](paper/17-gate-budgets.md) bounds the number of independent borrowed inputs entering phase gates by reindexing the joint overlap. [Lampert's bound](REFERENCES.md#lampert) controls the effect of extra Hadamards.

A separate [application to Haar-typical targets](paper/09-discussion.md#95-a-conditional-lower-bound-for-typical-states) uses the [signed-law theorem](REFERENCES.md#signed-correlations) from a later frame revision as an external premise. The fixed-accuracy separations are independent of this application.

## Correspondence

| Here | Earlier material |
| --- | --- |
| [§3. State preparation](paper/03-state-preparation.md) | New direct argument using the [sign-column method](REFERENCES.md#gkw) |
| [§4. Boolean lookup](paper/04-lookup.md) | [Dirty lookup](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/docs/PARALLEL_DIRTY_LOOKUP.md) and [bilinear queries](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/research/depth/PARALLEL_BILINEAR_WORD_QUERY.md) |
| [§5. Relative extraction](paper/05-clocks.md) | [Clock extraction](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/research/depth/RELATIVE_CLOCK_EXTRACTION.md) and [windows](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/research/depth/RELATIVE_CLOCK_WINDOWS.md) |
| [§6. Removing initialized work](paper/06-routing.md) | [Ternary routing](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/research/depth/TERNARY_KEY_ROUTING.md) and [shifted routing](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/research/depth/SHIFTED_KEY_ROUTING.md) |
| [§7. Indicator depth and size](paper/07-depth.md) | [Alignment](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/research/depth/SIGNED_CLOCK_ALIGNMENT.md) and [indicator fusion](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/research/depth/POLYNOMIAL_OVERHEAD_INDICATOR_FUSION.md) |
| [§8. Gate counts](paper/08-counts.md) | [General count argument](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/research/depth/CLIFFORD_COUNT_AT_SQUARE_ROOT_WIDTH.md), specialized here to the [blocked linear map](REFERENCES.md#pmh) |
| [Finite checks](VERIFICATION.md) | Adapted [clock and routing checks](https://github.com/GoGoKo699/Hopf-Frame-Compilation/tree/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/scripts/certificates/indicator_transfer), with separate tests of the state reduction, single-bit lookup and rectangular shear |

Both repositories use the [MIT license](LICENSE). This manuscript has its own [citation metadata](CITATION.cff) and release history.

[Manuscript contents](README.md)
