# The Cost of Initialization in Quantum State Preparation

**Ruge Lin · Research manuscript**

How much does it cost to prepare a quantum state if every spare qubit already holds information?

**Borrowed qubits match initialized qubits in optimal worst-case T-count and total gate count up to constant factors. Initialization can still reduce T-depth by an unbounded factor at those counts as precision grows.**

[Read the paper](paper/01-introduction.md) · [Count theorem](paper/02-results.md#26-precision-and-workspace) · [Fixed accuracy](paper/02-results.md#28-initialization-at-fixed-accuracy) · [Growing precision](paper/02-results.md#27-the-cost-of-initialization) · [Verification](VERIFICATION.md) · [References](REFERENCES.md)

The output qubits start at zero. Only the prepared vector is prescribed, so the circuit can choose the remaining columns. Every borrowed qubit returns **exactly**, even when entangled with a reference.

## What does initialization buy at fixed accuracy?

At error $`1/64`$, the same target can cost **one T layer with initialized workspace and exactly four with borrowed workspace**, even if arbitrarily many borrowed qubits are available. At the same error, requiring both circuits to minimize Hadamards and then T-count gives **one versus linear depth**.

| Target and gate budget | Initialized | Borrowed only |
| --- | --- | --- |
| [CCZ states](paper/16-fixed-depth.md#161-one-initialized-qubit-per-ccz-state), no gate caps | 1 layer with one helper per copy | 2 layers |
| [Typical cubic phase state](paper/16-fixed-depth.md), no gate caps | 1 | 4 |
| [Same cubic, shared budgets](paper/17-gate-budgets.md) | 1 | $`\Theta(n)`$ |

A cubic phase state has equal magnitudes and signs $`(-1)^{f(x)}`$ for a homogeneous cubic $`f`$ on $`n`$ bits. The last two rows hold for almost every choice of its coefficients. The four-layer lower bound requires the borrowed register to return by operator identity on **all** inputs. [Four layers also suffice](paper/16-fixed-depth.md#166-the-cost-of-one-clean-layer) for every exact one-layer clean preparation that returns its helpers to zero.

In the last row the minimum pair $`(n,\tau(f))`$ is the same in both models. Even allowing $`O(1)`$ extra Hadamards and $`O(n)`$ extra T gates leaves the linear gap. The [three-qubit example](paper/17-gate-budgets.md#175-eight-phases-for-one-ccz-state) keeps the Hadamard count at three. An eighth T gate reduces depth from three to two while preserving the borrowed qubit’s phase.

## A single qubit exhibits the separation

For a depth separation with both gate counts optimal in order, prepare the same state at error $`2^{-k}`$ for increasing $`k`$.

```math
|\psi_*\rangle
=\sqrt{2/3}|0\rangle+\sqrt{1/3}|1\rangle .
```

Give each implementation the same sufficiently large $`\Theta(k)`$ auxiliary budget and impose linear T-count and linear total size.

| Initial workspace | T-depth at these counts |
| --- | --- |
| Arbitrary and borrowed | $`\Theta(k)`$ required and attained |
| Initialized to zero | $`O(\log(k+2))`$ by comparison trees |
| Initialized to zero, with [exact depth reduction](REFERENCES.md#fs) | $`O(\sqrt{\log(k+2)})`$ |

The [borrowed lower bound](paper/13-lower-bounds.md#134-approximate-return-for-a-fixed-witness) survives approximate return. It suffices to test the output, the borrowed qubits and an inaccessible reference **jointly** on one maximally entangled input. Both [clean constructions](paper/14-initialization.md) return all helpers to zero exactly. Optimal clean T-depth at these counts remains open.

What if just $`a`$ helpers start at zero? Write $`t=\min(k,a+1)`$. At the same linear counts, [§14.5](paper/14-initialization.md#145-two-consequences) gives a lower bound $`\Omega(k/t)`$ and a construction of depth $`O((k/t)\sqrt{\log(t+2)})`$. A bounded supply of initialized qubits therefore leaves the linear depth requirement intact.

## Precision and workspace

Let $`N=2^n`$ for $`n`$ output qubits, $`k\ge6`$ an integer and $`B\ge0`$ the auxiliary budget. Put $`q=n+B`$ and $`W_k=\min(q,\sqrt{Nk})`$. [Theorem 5](paper/02-results.md#26-precision-and-workspace) gives a single measurement-free Clifford+T circuit for every complex unit vector, with vector error below $`2^{-k}`$.

| Resource | Bound |
| --- | --- |
| Worst-case T-count | $`\Theta(k+Nk/W_k)`$ |
| Worst-case total elementary gates | $`\Theta(k+Nk/\log_2(W_k+2))`$ |
| Borrowed T-depth | $`O(k+d(n)+Nk/q^2)`$ |
| Initialized helpers required | **Zero** |

Here $`d(n)=2^{O(\sqrt{\log\log(n+4)})}`$. The circuit implements $`U\otimes I_b`$ on the whole space for $`b\le B`$, including when the borrowed register is entangled with another system. Only $`U|0^n\rangle`$ must approximate the target.
The [converse](paper/13-lower-bounds.md#135-approximate-return-for-typical-targets) holds for a common set of Haar-typical targets across all budgets and splits. Initialized helpers can be discarded. The borrowed part needs only the same approximate joint test as in the one-qubit example. With no borrowed wires the test concerns the output alone.

Native T-depth counts T or inverse T layers on distinct physical sites. Clifford circuits between layers can be deep. Their elementary gates count toward total size. [Coherent state loading](paper/15-loading.md) extends the construction to a superposition of addresses, retaining relative phases.

## Fixed error and sublogarithmic T-depth

At error $`1/64`$, [Theorem 1](paper/02-results.md#22-the-state-preparation-theorem) uses $`O(\sqrt N)`$ borrowed wires, $`O(\sqrt N)`$ T gates and $`O(N/n)`$ total gates in $`(\log n)^{o(1)}`$ T layers. With [initialized helpers](paper/09-discussion.md#91-what-changes-with-initialized-workspace), constant T-depth suffices at these count orders. Whether borrowed qubits can do this for **every** target [remains open](paper/09-discussion.md#94-what-remains-open). The linear gap for cubic phases uses tighter, target-specific budgets.

### How much does borrowing fewer qubits cost at this error?

[Theorem 3](paper/02-results.md#24-the-workspace-tradeoff) gives optimal worst-case T-count and total gate count at **every** borrowed-qubit budget. With at most $`B`$ borrowed qubits, write $`W=\min\{n+B,\sqrt N\}`$. The two counts scale as $`N/W`$ and $`N/\log_2(W+2)`$, respectively. Achieving $`O(\sqrt N)`$ T-count for all targets therefore requires $`\Omega(\sqrt N)`$ borrowed qubits.

* With **only the output wires**, the optimal worst-case T-depth is $`\Theta(N/n^2)`$. [Two outputs serve as temporary helpers](paper/08-counts.md#88-state-preparation-on-the-output-wires-alone) before they store the last two qubits of the state.
* With $`\lfloor\sqrt N/(\log n)^{1/4}\rfloor`$ borrowed qubits, the optimal worst-case T-depth is $`\Theta(\sqrt{\log n})`$. The total gate count stays optimal at $`\Theta(N/n)`$ while T-count grows to $`\Theta(\sqrt N(\log n)^{1/4})`$.

The [lower bounds](paper/08-counts.md#89-a-common-hard-target-across-budgets) hold simultaneously across all budgets for a Haar-random target with probability tending to one.

## How much classical work does compilation take?

At fixed error, [Theorem 4](paper/02-results.md#25-deterministic-classical-preprocessing) gives a deterministic $`N\,\mathrm{poly}(\log N)`$ bit-time algorithm for every workspace budget. It starts from $`N`$ complex samples with $`n+15`$ fractional bits per component and produces a scheduled native circuit. The time is linear in the table size up to powers of its logarithm.

A [Walsh recursion](paper/03-state-preparation.md#32-the-prefix-and-its-equal-weight-approximation) selects all signs. [Fifteen fixed one-qubit words](preprocessing/axes.py) suffice for the complex phases and magnitudes. The reduction uses at most 376 Boolean lookups with a bank and 526 on the outputs alone.

For variable precision, [§12.6](paper/12-word-lookup.md#126-deterministic-synthesis-time) gives $`N\,\mathrm{poly}_c(n)`$ deterministic bit operations for $`k\le cn`$ with fixed $`c`$. The general bound is $`N\,2^{O(k)}\mathrm{poly}(n+k)`$.

Both compilers can read an [optimal-length description](paper/12-word-lookup.md#an-optimal-length-input) of the target. It uses $`O(N)`$ bits at fixed error or $`O(Nk)`$ at variable precision. Decoding produces the dyadic samples used internally.

## Manuscript

For fixed accuracy, start with [Theorems 7–9](paper/02-results.md#28-initialization-at-fixed-accuracy) and go directly to Sections 16–17. For the one-qubit separation, start with [Theorem 6](paper/02-results.md#27-the-cost-of-initialization) and follow Sections 13–14.

1. [Introduction](paper/01-introduction.md) explains why initialization matters.
2. [Computational model and main results](paper/02-results.md) states the nine theorems.
3. [State preparation without initialized ancillas](paper/03-state-preparation.md) reduces complex states to a constant number of exact lookups.
4. [Exact coherent Boolean lookup](paper/04-lookup.md) cancels the unknown values of two indicator banks.
5. [Relative signed-clock extraction](paper/05-clocks.md) reads one unknown phase label in units of another.
6. [Removing initialized workspace](paper/06-routing.md) implements that operation using only borrowed registers.
7. [Recursive depth reduction](paper/07-depth.md) aligns the clocks and constructs the complete indicator.
8. [Simultaneously optimal gate counts](paper/08-counts.md) proves the bounds from zero borrowed qubits to square-root width and beyond.
9. [Discussion at fixed accuracy](paper/09-discussion.md) compares initialized circuits and identifies the open depth question.
10. [State preparation at arbitrary precision](paper/10-precision.md) uses two filters and a common amplification angle.
11. [Rotations on borrowed qubits](paper/11-rotations.md) implements a chosen word and removes the temporary initialization.
12. [Word lookup and classical compilation](paper/12-word-lookup.md) counts gates, wires and deterministic generation time.
13. [Lower bounds and approximate return](paper/13-lower-bounds.md) uses one entangled input for the fixed witness and the typical-target bounds.
14. [What initialization buys](paper/14-initialization.md) proves the clean depth bounds and the separation.
15. [Coherent state loading](paper/15-loading.md) extends the tradeoff to address-dependent states.
16. [Initialization at fixed accuracy](paper/16-fixed-depth.md) proves the CCZ threshold and the sharp one-versus-four separation.
17. [Depth under shared gate budgets](paper/17-gate-budgets.md) proves the growing separation and a finite T-count bound.

## Reproduce the checks

Run from the repository root in a Python environment with pip.

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

The [checks](VERIFICATION.md) exercise finite instances of the proof, including phases, reversals and entangled inputs. The fixed-error [runnable example](VERIFICATION.md#generating-a-circuit) generates the tables and streams a reference Clifford+T circuit. Its simple lookup expansion is for verification. The variable-precision tests cover individual constructions and proof identities. The optimized schedules are given in [§8.10](paper/08-counts.md#810-generating-the-native-gate-list) at fixed error and [§12.4](paper/12-word-lookup.md#124-fitting-the-rotation-words-at-every-width) at variable precision.

## Origin

[Hopf Frame Compilation](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/9fb3ae1c823209bbd30a1503298771cd3b260585/docs/JOINT_RETURN_FRAMES.md) prescribes every column and allows joint error including borrowed return. Here only the state column is prescribed and borrowed return is exact. The [source map](PROVENANCE.md) traces shared constructions and identifies the external premise of the separate [six-layer bound](paper/09-discussion.md#95-a-conditional-lower-bound-for-typical-states). Cite the revision you use.

[Citation metadata](CITATION.cff) · [MIT license](LICENSE)
