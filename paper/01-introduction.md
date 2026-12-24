# 1. Introduction

Suppose a quantum computer can lend a register to a state preparation circuit but its contents must survive. The register may even be entangled with a computation elsewhere. How much would it help to replace these wires by the same number of qubits initialized to zero?

In measurement-free Clifford+T state preparation, **initialization leaves both optimal worst-case gate counts unchanged in order, yet can save an unbounded factor in T-depth**. Both comparisons give the circuits the same workspace budget. Our borrowed constructions return the entire register exactly on every input.

Consider first a fixed error of $`1/64`$. A single T layer can prepare $`m`$ CCZ states in parallel precisely when at least $`m`$ helpers start at zero. Even an unlimited supply of borrowed qubits cannot replace the last missing zero. A second T layer suffices with no helpers at all.

The difference grows for superpositions whose signs are set by a random cubic polynomial. Almost every such state costs one layer with initialized helpers and exactly four with borrowed helpers. If both circuits must also minimize the Hadamard count and then the T-count, the same state costs one layer versus $`\Theta(n)`$ layers. [Theorems 7–9](02-results.md#28-initialization-at-fixed-accuracy) separate these claims. The linear gap persists under small increases in both budgets.

A different experiment keeps the state fixed and increases the precision. Take

```math
|\psi_*\rangle=\sqrt{2/3}|0\rangle+\sqrt{1/3}|1\rangle .
```

At error $`2^{-k}`$, give both circuits a sufficiently large linear number of auxiliary wires. With T-count and total size linear in $`k`$, a borrowed circuit needs $`\Theta(k)`$ T layers. Initialized wires allow $`O(\log k)`$ layers by a comparison tree, or $`O(\sqrt{\log k})`$ using [Folkertsma and Speelman](../REFERENCES.md#fs) and a separate construction to keep size linear.

Why does the initial state of the wires matter? The desired Z expectation is $`1/3`$. In the Pauli representation, Clifford+T circuits have entries of the form $`(u+v\sqrt2)/2^j`$ for integers $`u,v,j`$. Getting close to one third forces a large denominator. At first sight a wide T layer could provide it. But preserving the borrowed system also preserves a whole matrix of correlations with a reference. Its determinant witnesses how little one parallel layer can do per preserved correlation. [Theorem 6](02-results.md#27-the-cost-of-initialization) makes this precise even for approximate joint return on a single entangled input.

The same test works for a typical target. Instead of fixing the expectation to one third, we ask how many values could occur at low depth and T-count. A [shifted resultant](13-lower-bounds.md#135-approximate-return-for-typical-targets) forces an eigenvalue close to the target expectation to repeat many times. Its minimal polynomial then has degree at most four and small coefficients. Applying this to the Z observables leaves too few possible probability distributions to approximate most states.

At fixed accuracy and square-root borrowed width, [Hopf Frame Compilation](../REFERENCES.md#hopf-frame-compilation) also achieves sublogarithmic T-depth without initialized helpers. Its later frame construction prescribes every column and includes borrowed return in the operator error. Here only the state column is prescribed. We use the initial zeros of the outputs twice and return the borrowed register exactly on every input. Both proofs use [signed-clock lookup](../PROVENANCE.md#correspondence).

## 1.1. The resource question

Write $`N=2^n`$ for the number of amplitudes. [Gosset, Kothari and Wu](../REFERENCES.md#gkw) give the optimal T-count $`\Theta(k+\sqrt{Nk})`$ with ancillary space. They ask how T-count trades against workspace, whether it can coexist with optimal total gate count at fixed accuracy, and how small T-depth can be. [Theorem 5](02-results.md#26-precision-and-workspace) determines both worst-case count orders at all widths and integer precisions $`k\ge6`$. Even a circuit allowed to discard initialized work cannot asymptotically improve either worst-case count. One circuit with arbitrary borrowed inputs attains both. The lower bounds hold simultaneously across workspace budgets for a common set of Haar-typical targets.

Two comparisons delimit this result. [Rosenthal](../REFERENCES.md#counting-and-arithmetic) obtains optimal total size for a suitable finite basis in the precision range of that theorem. [Yamazaki, Akibue and Sano](../REFERENCES.md#controlled-preparation) attain the square-root T-count scale for multiplexed rotations by combining clean and dirty auxiliaries. Here we eliminate initialized helpers while retaining both counts and controlling native T-depth.

At fixed error $`1/64`$ and $`O(\sqrt N)`$ borrowed wires we get $`2^{O(\sqrt{\log\log(n+4)})}`$ T layers with $`O(\sqrt N)`$ T gates and $`O(N/n)`$ total gates. With clean wires, [§9.1](09-discussion.md#91-what-changes-with-initialized-workspace) gives constant T-depth. Whether constant T-depth suffices for every state with borrowed work at these counts remains open. The linear separation for cubic phases constrains the Hadamard count and the excess T-count over a target-specific minimum.

At smaller physical width $`q`$, a typical target at fixed error requires $`\Omega(N/q)`$ T gates and hence $`\Omega(N/q^2)`$ T layers. We match that depth up to an additive $`2^{O(\sqrt{\log\log(n+4)})}`$ term. For example, at width $`\sqrt N/(\log n)^{1/4}`$ the optimal worst-case T-depth is $`\Theta(\sqrt{\log n})`$.

## 1.2. How the construction works

**Control precision without repeating scalar lookups.** [Section 10](10-precision.md) bounds the number of rotation tables by a constant independent of precision. Each entry becomes a word of $`O(k)`$ elementary letters. Reading the table one letter at a time at large width would cost $`O(k\sqrt N)`$ T gates. Instead we [read many bits together](12-word-lookup.md) and realize each selected word exactly on a subspace where eight temporary qubits are zero. [Conjugating a controlled X](11-rotations.md#117-exact-amplification-and-return-of-the-key) confines the operation to that subspace. Translating it through all 256 values removes the need to initialize the eight wires.

The earlier fixed-error construction gives a separate concrete route with an executable preprocessing example. Both routes use the same exact Boolean operations.

**Use the output twice.** First prepare a real vector whose entries are the norms of the target's complex blocks. Ten output wires index an equal-weight average of sign-modulated Walsh columns. A single amplification step moves this average close to the desired real vector with those ten wires close to zero. The same wires then hold the complex amplitudes within each block. We bound the error on the entire vector throughout. This reduces state preparation at fixed accuracy to a constant number of coherent Boolean lookups.

**Read changes in unknown clocks.** An indicator has one output bit per address. To toggle a particular row we count how many positions differ from that row. A separate clock per position makes the count parallel, but the clocks have unrelated unknown eigenvalues. The signed cycle forces their eigenlabels to be odd modulo a power of two. We extract ratios of these odd labels, align the phases and compare two readings of an arbitrary counter. Equality of the readings detects a match independently of both the initial counter value and the clock labels. The clocks factor out exactly at the end.

**Pay for initialization and gates.** Short relative readout temporarily needs initialized qubits. We use a reversible permutation of registers to perform its completed XOR with only arbitrary inputs. A direct construction already gives sublogarithmic T-depth. A recursion on smaller indicators gives the stronger exponent. Finally we split the address in two and group repeated binary patterns in a rectangular CNOT network. This last step preserves the T layers while reducing the total gate count.

**Adapt to the width.** With smaller banks we select a block of the truth table at a time. One pair of indicators serves the entire traversal. With no external wires we first set aside two outputs. They supply the target and helper of a sign operation on the other outputs. They then receive their final amplitudes. Splitting the last rotation into a mean and a difference frees one of the two wires for each lookup. [Section 8](08-counts.md#85-selecting-a-block-of-a-truth-table) gives the construction and the counting argument.

**Generate the circuit from the amplitudes.** A deterministic choice of Walsh signs and a fixed set of single-qubit words turn the input amplitudes into explicit truth tables. [Theorem 4](02-results.md#25-deterministic-classical-preprocessing) bounds the entire classical computation, including the clock choices and the native schedule, by $`N\,\mathrm{poly}(\log N)`$ bit operations on an explicit amplitude table.

[Section 2](02-results.md) collects the statements. Sections 3–9 develop the fixed-error case and the common lookup machinery. Sections 10–15 give the precision bounds, one-qubit separation and coherent loading corollary. [Sections 16](16-fixed-depth.md) and [17](17-gate-budgets.md) prove the fixed-accuracy separations independently of the precision construction. Readers interested primarily in exact reversible operations can begin with [Theorem 2](02-results.md) and continue to [Section 4](04-lookup.md).

[Next · Computational model and main results](02-results.md)
