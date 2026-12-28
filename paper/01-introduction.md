# 1. Introduction

Suppose a quantum computer can lend a register to a state preparation circuit but its contents must survive. The register may even be entangled with a computation elsewhere. How much would it help to replace these wires by the same number of qubits initialized to zero?

In measurement-free Clifford+T state preparation, **initialization leaves both optimal worst-case gate counts unchanged in order, yet can save an unbounded factor in T-depth**. Both comparisons give the circuits the same workspace budget. Our borrowed constructions return the entire register exactly on every input.

Fix the one-qubit target

```math
|\psi_*\rangle=\sqrt{2/3}|0\rangle+\sqrt{1/3}|1\rangle .
```

At error $`2^{-k}`$, allow linear T-count, total size and auxiliary space in $`k`$, with sufficiently large constants. Borrowed circuits need $`\Theta(k)`$ T layers. With initialized wires, [a comparison tree](14-initialization.md#142-clean-implementation-of-a-rotation-table) takes $`O(\log k)`$ layers. Applying [Folkertsma and Speelman](../REFERENCES.md#fs) to successively larger groups reduces this to $`O(\sqrt{\log k})`$ while keeping size linear.

Why does the initial state of the wires matter? The desired Z expectation is $`1/3`$. In the Pauli representation, Clifford+T circuits have entries of the form $`(u+v\sqrt2)/2^j`$ for integers $`u,v,j`$. Getting close to one third forces a large denominator. At first sight a wide T layer could provide it. But preserving the borrowed system also preserves a whole matrix of correlations with a reference. Its determinant witnesses how little one parallel layer can do per preserved correlation. [Theorem 6](02-results.md#27-the-cost-of-initialization) makes this precise even for approximate joint return on a single entangled input.

The same test works for a typical target. Instead of fixing the expectation to one third, we ask how many values could occur at low depth and T-count. A [shifted resultant](13-lower-bounds.md#135-approximate-return-for-typical-targets) forces an eigenvalue close to the target expectation to repeat many times. Its minimal polynomial then has degree at most four and small coefficients. Applying this to the Z observables leaves too few possible probability distributions to approximate most states.

**How much does initialization save at fixed accuracy?** At error $`1/64`$, one T layer suffices for $`m`$ CCZ states exactly when at least $`m`$ helpers start at zero, regardless of borrowing. A second layer removes that requirement. For almost every homogeneous cubic phase state, one layer suffices with initialized helpers. With a jointly maximally mixed register, three layers are necessary even if we discard the register. Three also suffice to return it exactly in product with the output.

What if that register is entangled with an inaccessible reference? Testing the output and the original Bell pairs together raises the minimum to four. [Two complementary product bases](16-fixed-depth.md#1611-complementary-bases) reveal the same gap without an entangled input. Minimizing Hadamards and then T-count raises the borrowed minimum to $`\Theta(n)`$. [Theorems 7–9](02-results.md#28-initialization-at-fixed-accuracy) specify the tests and how much slack the linear separation tolerates.

## 1.1. The resource question

Write $`N=2^n`$ for the number of amplitudes. [Gosset, Kothari and Wu](../REFERENCES.md#gkw) give the optimal T-count $`\Theta(k+\sqrt{Nk})`$ with ancillary space. They ask how T-count trades against workspace, whether it can coexist with optimal total gate count at fixed accuracy, and how small T-depth can be. [Theorem 5](02-results.md#26-precision-and-workspace) determines both worst-case count orders at all widths and integer precisions $`k\ge6`$. Even a circuit allowed to discard initialized work cannot asymptotically improve either worst-case count. One circuit with arbitrary borrowed inputs attains both. The lower bounds hold simultaneously across workspace budgets for a common set of Haar-typical targets.

Two comparisons delimit this result. [Rosenthal](../REFERENCES.md#counting-and-arithmetic) obtains optimal total size for a suitable finite basis in the precision range of that theorem. [Yamazaki, Akibue and Sano](../REFERENCES.md#controlled-preparation) attain the square-root T-count scale for multiplexed rotations by combining clean and dirty auxiliaries. Here we eliminate initialized helpers while retaining both counts and controlling native T-depth.

At error $`1/64`$ and physical width $`q\le\sqrt N`$, a typical target requires $`\Omega(N/q^2)`$ T layers. [Theorem 3](02-results.md#24-the-workspace-tradeoff) prepares every target in $`O(N/q^2)+2^{O(\sqrt{\log\log(n+4)})}`$ layers. At square-root width [initialized wires](09-discussion.md#91-what-changes-with-initialized-workspace) permit constant T-depth with both optimal counts. Whether [borrowing can match this](09-discussion.md#94-what-remains-open) remains open. The linear separation applies under tighter, target-specific gate budgets.

## 1.2. How the construction works

**Use the output twice.** In the fixed-error construction for large states, ten outputs index an equal-weight average of sign-modulated Walsh columns. One amplification step approximates the vector of block norms tensored with ten zeros. The same ten wires then carry the complex amplitudes within each block. Bounding the error on the whole register reduces preparation to a constant number of Boolean lookups. [Theorem 4](02-results.md#25-deterministic-classical-preprocessing) gives a deterministic compiler from amplitudes to native gates. The [reference code](../VERIFICATION.md#generating-a-circuit) implements the reduction.

**Read changes in unknown clocks.** An indicator has one output bit per address. To toggle a particular row we count how many positions differ from that row. A separate clock per position makes the count parallel, but the clocks have unrelated unknown eigenvalues. The signed cycle forces their eigenlabels to be odd modulo a power of two. We extract ratios of these odd labels, align the phases and compare two readings of an arbitrary counter. Equality of the readings detects a match independently of both the initial counter value and the clock labels. The clocks factor out exactly at the end.

[Reversible routing](06-routing.md) removes the temporary zeros in the readout. [Recursion](07-depth.md) on smaller indicators reduces the depth, and [grouping repeated binary patterns](08-counts.md#81-a-rectangular-cnot-construction) saves Clifford gates. This [signed-clock construction](../PROVENANCE.md#correspondence) is shared with [Hopf Frame Compilation](../REFERENCES.md#hopf-frame-compilation). Its fast frame compiler prescribes every column with joint operator error. Here we prescribe one column and require exact borrowed return.

**Adapt to the width.** With smaller banks we [visit blocks](08-counts.md#85-selecting-a-block-of-a-truth-table) of the truth table using one pair of indicators. With no external wires, two outputs serve as target and helper for sign operations before receiving their final amplitudes. Splitting the last rotations into half-sums and half-differences frees one wire for each lookup.

**Control precision.** [Two filters](10-precision.md) keep the number of rotation tables constant as precision grows. Each entry becomes a word of $`O(k)`$ letters. Reading one letter at a time at large width would cost $`O(k\sqrt N)`$ T gates. Instead we [read many bits together](12-word-lookup.md) and realize each selected word exactly on the subspace where eight temporary qubits are zero. [Conjugating a controlled X](11-rotations.md#117-exact-amplification-and-return-of-the-key) confines the operation to that subspace. Translating it through all 256 values removes the need to initialize those wires.

For exact reversible lookup, start at [Section 4](04-lookup.md). The [fixed-accuracy separations](16-fixed-depth.md) and [shared gate budgets](17-gate-budgets.md) can be read independently of the precision construction.

[Next · Computational model and main results](02-results.md)
