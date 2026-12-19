# Source and scope

This manuscript develops the state preparation result from [Hopf Frame Compilation at revision d4c1278](https://github.com/GoGoKo699/Hopf-Frame-Compilation/tree/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877). The links below identify mathematical antecedents. The proofs and checks in this repository have no runtime dependency on that project.

## What changed

The [earlier statement](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/manuscript/PUBLICATION_SCOPE.md) prepares a state through a prescribed frame with one initialized ancilla and a joint error guarantee. [Theorem 1](paper/02-results.md#22-the-state-preparation-theorem) prescribes only the output vector. Its proof uses ten output qubits twice, keeps the residual amplitude in the output space and makes every auxiliary operation return its borrowed inputs exactly. This argument does not give a zero-ancilla theorem for an entire prescribed frame.

The state reduction uses only single-bit lookup. For this case a rectangular CNOT construction suffices to prove the total gate count. The general word-query tradeoffs, Clifford synthesis for arbitrary layers, frame constructions and research history remain in the source project.

## The workspace theorem

[Theorem 3](paper/02-results.md#24-the-workspace-tradeoff) extends the [first release](https://github.com/GoGoKo699/Borrowed-Qubit-State-Preparation/tree/v1.0.0) to arbitrary budgets. Its selected blocks adapt the [two-pass traversal](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/docs/BLOCKED_BILINEAR_LOOKUP.md#2-select-a-bilinear-block-with-dirty-traversal) to a single output, one temporary target and the rectangular CNOT bound. The one-helper lookup and the two reserved outputs in §§8.7–8.8 extend the state argument to zero external wires. The lower bound in §8.9 builds on [prior Pauli counting](REFERENCES.md#lks). These results concern fixed-error state preparation and do not change the full-frame guarantee.

## Classical preprocessing

[Theorem 4](paper/02-results.md#25-deterministic-classical-preprocessing) replaces the earlier terminating search with a bit-complexity bound. The paper now gives a deterministic Walsh sign construction, explicit controlled rotations and a cost analysis of the clock choices and circuit generation. The [reference code](VERIFICATION.md#generating-a-circuit) implements the target-dependent steps and a simple expansion of exact lookup for testing.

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
