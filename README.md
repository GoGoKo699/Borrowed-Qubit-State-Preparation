# The Cost of Initialization in Quantum State Preparation

**Ruge Lin · Research manuscript**

How much does it cost to prepare a quantum state if every spare qubit already holds information?

**Borrowing matches initialization in both worst-case gate counts. Initialization can still save an unbounded factor in T-depth.** This happens even for a single qubit as precision grows. At fixed error, the answer can depend on the gate budget.

[Read the paper](paper/01-introduction.md) · [Nine theorems](paper/02-results.md) · [Verification](VERIFICATION.md) · [References](REFERENCES.md)

The target is a known complex unit vector. The $`n`$ output qubits start at zero. The circuit can choose all other columns of its unitary $`U`$. It implements $`U\otimes I_b`$ **exactly** on the entire space, so even a borrowed register entangled with a reference returns intact. Only the prepared vector $`U|0^n\rangle`$ incurs approximation error.

## Precision and workspace

For vector error below $`2^{-k}`$ with integer $`k\ge6`$ and at most $`B`$ auxiliary qubits, put $`N=2^n`$, $`q=n+B`$ and $`W_k=\min\{q,\sqrt{Nk}\}`$. [Theorem 5](paper/02-results.md#26-precision-and-workspace) gives all these bounds in one measurement-free Clifford+T circuit.

| Resource | Bound |
| --- | --- |
| Worst-case T-count | $`\Theta(k+Nk/W_k)`$ |
| Worst-case total elementary gates | $`\Theta(k+Nk/\log_2(W_k+2))`$ |
| Borrowed T-depth | $`O(k+d(n)+Nk/q^2)`$ |
| Initialized helpers required | **Zero** |

Here $`d(n)=2^{O(\sqrt{\log\log(n+4)})}`$. T-depth counts layers of T or inverse T gates on distinct wires. Intervening Cliffords count toward total size. The [count lower bounds](paper/13-lower-bounds.md#135-approximate-return-for-typical-targets) hold for a common set of Haar-typical targets across budgets, even allowing initialized helpers and approximate joint return of borrowed wires.

### Can every state have constant T-depth?

At error $`1/64`$ with $`O(\sqrt N)`$ borrowed qubits, [Theorem 1](paper/02-results.md#22-the-state-preparation-theorem) attains $`O(\sqrt N)`$ T gates and $`O(N/n)`$ total gates in $`(\log n)^{o(1)}`$ T layers. [Initialized workspace](paper/09-discussion.md#91-what-changes-with-initialized-workspace) permits constant depth at these count orders. The [borrowed-only question](paper/09-discussion.md#94-what-remains-open) remains open. With [only the output wires](paper/08-counts.md#88-state-preparation-on-the-output-wires-alone) the optimal worst-case depth is $`\Theta(N/n^2)`$.

## What does initialization buy at fixed accuracy?

At error $`1/64`$, a typical cubic phase state takes **one T layer with initialized workspace and four with borrowed workspace**. Tighter gate budgets turn this into a linear separation.

| Target and gate budget | Initialized | Borrowed only |
| --- | --- | --- |
| [CCZ states](paper/16-fixed-depth.md#161-one-initialized-qubit-per-ccz-state), no gate caps | 1 layer with one helper per copy | 2 layers |
| [Typical cubic phase state](paper/16-fixed-depth.md), no gate caps | 1 | 4 |
| [Same cubic, shared budgets](paper/17-gate-budgets.md) | 1 | $`\Theta(n)`$ |

A cubic phase state has equal magnitudes and signs $`(-1)^{f(x)}`$ for a homogeneous cubic $`f`$ on $`n`$ bits. The last two rows hold for almost every choice of coefficients. The four-layer lower bound uses exact borrowed return on all inputs. [Four layers suffice](paper/16-fixed-depth.md#166-the-cost-of-one-clean-layer) for every exact one-layer clean preparation that restores its helpers.

Both models can minimize Hadamards first and then T-count at the same pair $`(n,\tau(f))`$. The last row allows $`O(1)`$ extra Hadamards and $`O(n)`$ extra T gates. These budgets are specific to the target.

## A single qubit exhibits the separation

Consider the fixed state $`\sqrt{2/3}|0\rangle+\sqrt{1/3}|1\rangle`$ at error $`2^{-k}`$. Give both circuits a sufficiently large $`\Theta(k)`$ auxiliary budget and impose linear T-count and total size.

| Initial workspace | T-depth at these counts |
| --- | --- |
| Arbitrary and borrowed | $`\Theta(k)`$ required and attained |
| Initialized to zero | $`O(\log(k+2))`$ by comparison trees |
| Initialized to zero, with [exact depth reduction](REFERENCES.md#fs) | $`O(\sqrt{\log(k+2)})`$ |

The [borrowed lower bound](paper/13-lower-bounds.md#134-approximate-return-for-a-fixed-witness) survives approximate return. It suffices to test the output, the borrowed qubits and an inaccessible reference **jointly** on one maximally entangled input. Both [clean constructions](paper/14-initialization.md) return all helpers to zero exactly. Optimal clean T-depth at these counts remains open.

What if just $`a`$ helpers start at zero? Write $`t=\min(k,a+1)`$. At the same linear counts, [§14.5](paper/14-initialization.md#145-two-consequences) gives a lower bound $`\Omega(k/t)`$ and a construction of depth $`O((k/t)\sqrt{\log(t+2)})`$. A bounded supply of initialized qubits therefore leaves the linear depth requirement intact.

## Manuscript

For the count proof, follow Sections 3–8 at fixed error and 10–13 at variable precision. For the one-qubit example, go to Sections 13–14. For the CCZ and cubic examples, go to Sections 16–17.

| Topic | Chapters |
|---|---|
| Model and results | 1 [Introduction](paper/01-introduction.md) · 2 [Computational model and main results](paper/02-results.md) |
| From states to lookup | 3 [State preparation without initialized ancillas](paper/03-state-preparation.md) · 4 [Exact coherent Boolean lookup](paper/04-lookup.md) |
| Borrowed clocks | 5 [Relative signed-clock extraction](paper/05-clocks.md) · 6 [Removing initialized workspace](paper/06-routing.md) · 7 [Recursive depth reduction](paper/07-depth.md) |
| Fixed-error bounds | 8 [Simultaneously optimal gate counts](paper/08-counts.md) · 9 [Discussion at fixed accuracy](paper/09-discussion.md) |
| Arbitrary precision | 10 [State preparation at arbitrary precision](paper/10-precision.md) · 11 [Rotations on borrowed qubits](paper/11-rotations.md) · 12 [Word lookup and classical compilation](paper/12-word-lookup.md) |
| Depth and initialization | 13 [Lower bounds and approximate return](paper/13-lower-bounds.md) · 14 [What initialization buys](paper/14-initialization.md) |
| Addressed states | 15 [Coherent state loading](paper/15-loading.md) |
| Fixed-error separations | 16 [Initialization at fixed accuracy](paper/16-fixed-depth.md) · 17 [Depth under shared gate budgets](paper/17-gate-budgets.md) |

## Reproduce the checks

Run from the repository root in a Python environment with pip.

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

The [checks](VERIFICATION.md) exercise finite instances of the proof, including phases, reversals and entangled inputs. The fixed-error [runnable example](VERIFICATION.md#generating-a-circuit) generates the tables and streams a reference Clifford+T circuit. Its simple lookup expansion is for verification. The variable-precision tests cover individual constructions and proof identities. The optimized schedules are given in [§8.10](paper/08-counts.md#810-generating-the-native-gate-list) at fixed error and [§12.4](paper/12-word-lookup.md#124-fitting-the-rotation-words-at-every-width) at variable precision.

## Origin

The [fast Hopf frame compiler](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/9fb3ae1c823209bbd30a1503298771cd3b260585/docs/JOINT_RETURN_FRAMES.md) prescribes every column and includes borrowed return in its joint error. Here the compiler may choose the completion and must return borrowed wires exactly. In [Hopf Coherent Updates](https://github.com/GoGoKo699/Hopf-Coherent-Updates/blob/main/science/state.md) an objective determines a hidden target, so preparing even the first column costs objective calls.

The [source map](PROVENANCE.md) traces the shared constructions and identifies the external premise of the separate [six-layer bound](paper/09-discussion.md#95-a-conditional-lower-bound-for-typical-states). Cite the revision you use.

[Citation metadata](CITATION.cff) · [MIT license](LICENSE)
