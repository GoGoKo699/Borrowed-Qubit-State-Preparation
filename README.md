# The Cost of Initialization in Quantum State Preparation

**Ruge Lin · Research manuscript**

What does it cost to prepare a state when every spare qubit already holds information?

**Borrowing matches initialization in both worst-case gate counts. Initialization can still save an unbounded factor in T-depth.**

[Read the paper](paper/01-introduction.md) · [Nine theorems](paper/02-results.md) · [Verification](VERIFICATION.md) · [References](REFERENCES.md)

Only one column of $`U`$ is prescribed. Starting from $`n`$ zero outputs, $`U|0^n\rangle`$ must approximate a known complex unit vector. The circuit implements $`U\otimes I_b`$ **exactly** on all inputs, preserving the borrowed register even when it is entangled with a reference.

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

At error $`1/64`$ and $`\Theta(\sqrt N)`$ borrowed qubits, [Theorem 1](paper/02-results.md#22-the-state-preparation-theorem) gives $`(\log n)^{o(1)}`$ T-depth with both counts optimal. [Initialized helpers](paper/09-discussion.md#91-what-changes-with-initialized-workspace) permit constant T-depth at those counts. The [borrowed case](paper/09-discussion.md#94-what-remains-open) remains open. With [only the output wires](paper/08-counts.md#88-state-preparation-on-the-output-wires-alone) the answer is $`\Theta(N/n^2)`$ in the worst case.

## What does initialization buy at fixed accuracy?

For almost every homogeneous cubic $`f`$, prepare the equal superposition with signs $`(-1)^{f(x)}`$. [Theorem 8](paper/02-results.md#28-initialization-at-fixed-accuracy) gives three sharp minimum T-depths at trace error $`1/64`$, with unlimited helper width and no gate-count caps.

| Initial helpers | What the verifier checks | T-depth |
| --- | --- | --- |
| Zeros | Output | **1** |
| [Jointly maximally mixed](paper/16-fixed-depth.md#167-two-layers-with-mixed-helpers) | Output, even if all work is discarded | **3** |
| [Halves of Bell pairs](paper/16-fixed-depth.md#168-three-layers-with-a-reference) | Output and the original pairs together | **4** |

The circuit sees the same input in the last two rows. Three layers can restore the entire mixed register exactly and still change its correlations with a reference. In the [complementary-basis test](paper/16-fixed-depth.md#1611-complementary-bases), a hidden random string arrives in either the Z or X basis. The output and every returned bit must pass together. The best three-layer score tends to one half. Four layers score one.

[Three and four layers suffice](paper/16-fixed-depth.md#166-the-cost-of-one-clean-layer) for any exact one-layer initialized preparation that restores its helpers, with mixed and operator return respectively. For [products of CCZ states](paper/16-fixed-depth.md#161-one-initialized-qubit-per-ccz-state), one layer requires one initialized helper per copy and two layers need none.

**With shared gate budgets**, the same cubic has depth one with initialization and [linear depth with borrowing](paper/17-gate-budgets.md). In both models the minimum Hadamard count is $`n`$. At that minimum the least T-count is $`\tau(f)`$. The linear separation tolerates $`O(1)`$ additional Hadamards and $`O(n)`$ additional T gates.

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

[Run the finite checks](VERIFICATION.md) or [generate a reference circuit](VERIFICATION.md#generating-a-circuit). The example uses a simple lookup expansion. The optimized schedules appear in [Section 8.10](paper/08-counts.md#810-generating-the-native-gate-list) and [Section 12.4](paper/12-word-lookup.md#124-fitting-the-rotation-words-at-every-width).

## Origin

The [fast Hopf frame compiler](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/9fb3ae1c823209bbd30a1503298771cd3b260585/docs/JOINT_RETURN_FRAMES.md) prescribes every column and includes work return in the joint error. In [Hopf Coherent Updates](https://github.com/GoGoKo699/Hopf-Coherent-Updates/blob/main/science/state.md) an objective hides the target, so even preparing one column costs objective calls.

The [source map](PROVENANCE.md) traces the shared constructions and identifies the external premise of the separate [six-layer bound](paper/09-discussion.md#95-a-conditional-lower-bound-for-typical-states). Cite the revision you use.

[Citation metadata](CITATION.cff) · [MIT license](LICENSE)
