# Sublogarithmic T-Depth for Quantum State Preparation with Borrowed Workspace

**Ruge Lin · Research manuscript**

How many sequential T layers are needed to prepare an arbitrary quantum state when the only qubits initialized to zero are the output qubits?

**Sublogarithmically many suffice, with both gate counts optimal in the worst case.** For any complex $`n`$-qubit unit vector $`|\psi\rangle`$, a single measurement-free Clifford+T circuit prepares the state to vector error below $`1/64`$. All auxiliary qubits may start in an unknown joint state, even entangled with a reference. The circuit acts as the identity on them exactly.

[Read the paper](paper/01-introduction.md) · [Theorem statements](paper/02-results.md) · [Verification](VERIFICATION.md) · [References](REFERENCES.md)

## Main result

Write $`N=2^n`$. The same circuit meets every bound below.

| Resource | Bound |
| --- | --- |
| Native T-depth | $`2^{O(\sqrt{\log\log(n+4)})}=(\log n)^{o(1)}`$ |
| T and inverse T gates | $`O(\sqrt N)`$ |
| Total elementary gates | $`O(N/n)`$ |
| Borrowed qubits | $`O(\sqrt N)`$ |
| Initialized ancillas | **Zero** |

The circuit implements $`U\otimes I_b`$ on the entire input space. Only $`U|0^n\rangle`$ is required to approximate the target. The construction uses ten of the output qubits first to combine real columns and then to store complex amplitudes. Its main ingredient is an exact, coherent lookup of an arbitrary Boolean function into a target of unknown initial value.

Native T-depth counts parallel layers of T or inverse T gates on distinct wires. The intervening Clifford circuits may be deep. Their elementary gates count toward total size. The optimal T-depth with borrowed workspace remains open.

## Manuscript

1. [Introduction](paper/01-introduction.md) explains why initialization matters.
2. [Computational model and main results](paper/02-results.md) states the state and lookup theorems.
3. [State preparation without initialized ancillas](paper/03-state-preparation.md) reduces complex states to a constant number of exact lookups.
4. [Exact coherent Boolean lookup](paper/04-lookup.md) cancels the unknown values of two indicator banks.
5. [Relative signed-clock extraction](paper/05-clocks.md) reads one unknown phase label in units of another.
6. [Removing initialized workspace](paper/06-routing.md) implements that operation using only borrowed registers.
7. [Recursive depth reduction](paper/07-depth.md) aligns the clocks and constructs the complete indicator.
8. [Simultaneously optimal gate counts](paper/08-counts.md) completes both proofs and gives the worst-case count lower bounds.
9. [Discussion](paper/09-discussion.md) compares initialized circuits and identifies the open depth question.

## Reproduce the checks

Run from the repository root in a Python environment with pip.

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

The [checks](VERIFICATION.md) exercise finite instances of the proof, including phases, reversals and entangled inputs. This repository contains the proof and its tests. It does not provide a practical compiler for arbitrary states.

## Origin

This manuscript grew out of [Hopf Frame Compilation](https://github.com/GoGoKo699/Hopf-Frame-Compilation). The full-frame results and research history remain there. The [provenance note](PROVENANCE.md) identifies the source revision and the changes for this paper. The proof and tests can be read and run independently.

[Citation metadata](CITATION.cff) · [MIT license](LICENSE)
