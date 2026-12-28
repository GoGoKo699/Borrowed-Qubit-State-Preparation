# 2. Computational model and main results

[Precision and workspace · Theorem 5](#26-precision-and-workspace) · [Growing precision · Theorem 6](#27-the-cost-of-initialization) · [Fixed accuracy · Theorems 7–9](#28-initialization-at-fixed-accuracy)

## 2.1. The circuit model

Write $`N=2^n`$ for $`n\ge 1`$. All logarithms are base two unless explicitly indicated. We use measurement-free circuits over H, S, CNOT, T and T-dagger, with all-to-all connectivity. Count T and T-dagger together as $`T`$, and count the elementary Clifford gates as $`G`$. For example, $`Z=S^2`$ and $`X=HZH`$ cost a constant number of gates. A native T layer consists of T or T-dagger gates on **distinct physical qubits**. Write $`D_T`$ for the number of sequential such layers. Clifford circuits of arbitrary depth may separate them. Their gates count in $`G`$.

The borrowed construction uses two kinds of qubits.

* The $`n`$ **output** wires start in $`|0^n\rangle`$. Their initial zeros can be used during the computation.
* The $`b`$ **borrowed** wires may have any joint state, even entangled with an inaccessible reference. We require an operator identity on the whole space. If $`I_b`$ denotes the identity on all $`b`$ borrowed wires, the implemented operator must be $`U\otimes I_b`$. This identity also specifies the action on inputs entangled across the output and borrowed wires, although state preparation itself starts with the output register in its all-zero state.

There are **no further initialized wires** in this construction.
[Section 6](06-routing.md) removes the temporary zeros in the clock
calculation and [§11.7](11-rotations.md#117-exact-amplification-and-return-of-the-key)
removes the zero key in rotation synthesis. For comparison,
[Section 14](14-initialization.md) explicitly supplies initialized helpers.
The lower bounds below specify which wires may be discarded.
[Theorem 8](#28-initialization-at-fixed-accuracy) also considers a
separate task in which only a jointly maximally mixed register is supplied
and no reference is tested.

Every table, controlled operation and inverse is implemented and charged. No measurement, postselection, reset, supplied oracle, special input state or hardware memory access is available. The circuit depends on the target. Theorem 4 bounds the classical cost of generating it from a finite amplitude table.

Matrix products act right to left. Comma-separated gate lists run chronologically. An adjoint always reverses the actual word and takes each gate's adjoint. Cost bounds apply in both directions up to absolute constants. When an argument uses **volume**, it bounds T-count, Clifford count and simultaneous workspace separately.

## 2.2. The state preparation theorem

Use a sufficiently large absolute constant $`C`$ in the nondecreasing bound

```math
d(p)=2^{C\sqrt{\log_2\log_2(p+4)}}.
```

As $`p`$ tends to infinity, $`d(p)=(\log p)^{o(1)}=o(\log p)`$.

**Theorem 1.** For every complex unit vector $`|\psi\rangle`$ on $`n`$ qubits there are a unitary $`U`$ on those qubits and a native circuit $`V`$ with no initialized ancillas such that

```math
\begin{aligned}
V&=U\otimes I_b,\\
\|U|0^n\rangle-|\psi\rangle\|_2&<1/64,\\
b,\ T&=O(\sqrt N),\\
G+T&=O(N/n),\\
D_T&=O(d(n)).
\end{aligned}
```

Both count orders are optimal in the worst case at this fixed accuracy. Only one column of $`U`$ is prescribed. The norm compares actual vectors, including phase. The error is confined to state preparation. Workspace return is exact, including under tensoring with an identity on any reference.

[Section 3](03-state-preparation.md) proves the reduction to Boolean XOR. [Section 8](08-counts.md) adds the simultaneous counts and the lower bounds.

## 2.3. The exact lookup theorem

**Theorem 2.** For every $`p\ge 1`$ and every $`f:\{0,1\}^p\to\{0,1\}`$, an exact circuit with no initialized ancillas implements

```math
|x,y,w\rangle\longmapsto
|x,y\oplus f(x),w\rangle
```

on all basis vectors with phase one. Here $`y`$ is an arbitrary target bit and $`w`$ is the entire borrowed bank. With $`M=2^p`$ the same word has

```math
\begin{aligned}
T,\ b&=O(\sqrt M),\\
G&=O(M/(p+1)),\\
D_T&=O(d(p)).
\end{aligned}
```

For $`p=0`$ use a fixed X or identity. Since the equality holds on a basis it also holds coherently with arbitrary additional systems. In particular the query can act on a wire that already carries a phase or an amplitude needed by the caller.

**Proof dependencies.** [Section 4](04-lookup.md) reduces Theorem 2 to an exact indicator and a binary linear map. [Section 5](05-clocks.md) builds arithmetic and short relative readout directly from elementary gates. [Section 6](06-routing.md) removes temporary clean work. [Section 7](07-depth.md) uses those operations to construct the indicator, first directly and then by recursion on strictly smaller inputs. [Section 8](08-counts.md) synthesizes the binary linear map. The direct construction already gives sublogarithmic T-depth, even if the recursive improvement is omitted.

## 2.4. The workspace tradeoff

Let $`B\ge 0`$ be an integer budget for borrowed wires. The $`n`$ outputs
also count toward physical width. Define

```math
\begin{aligned}
W&=\min\{n+B,\sqrt N\},\\
L&=\log_2(W+2).
\end{aligned}
```

The cap at $`\sqrt N`$ marks the scale where both count bounds stop
improving. It places no restriction on the supplied budget.

**Theorem 3.** For every target in Theorem 1 and every budget $`B`$,
one circuit satisfies the same vector error and exact workspace return
with $`b\le B`$, no initialized ancillas, and

```math
\begin{aligned}
T&=O(N/W),\\
G+T&=O(N/L),\\
D_T&=O(N/W^2+d(n)).
\end{aligned}
```

Conversely, with probability at least $`1-2^{-\Omega(N)}`$ over a
Haar-random target, the following lower bounds hold for that **same
target**, simultaneously for every budget and every circuit meeting
the preparation guarantee.

```math
\begin{aligned}
T&=\Omega(N/W),\\
G+T&=\Omega(N/L),\\
D_T&=\Omega(N/W^2).
\end{aligned}
```

All constants are independent of $`n`$ and $`B`$. Both counts are
worst-case optimal at every budget. In particular, achieving
$`T=O(\sqrt N)`$ for all targets forces $`B=\Omega(\sqrt N)`$, since
$`n=o(\sqrt N)`$. T-depth is also worst-case
optimal whenever $`N/W^2=\Omega(d(n))`$. The additive $`d(n)`$ in the
upper bound is the cost of the indicator construction. Optimal
T-depth at square-root width remains open.

To compare three budgets, put $`R=\sqrt N`$ and
$`u=(\log_2 n)^{1/4}`$. Round nonintegral budgets down. Each
column gives worst-case bounds achieved together.

| $`B`$ | $`0`$ | $`R/u`$ | $`R`$ |
| --- | --- | --- | --- |
| $`T`$ | $`\Theta(\frac{N}{n})`$ | $`\Theta(Ru)`$ | $`\Theta(R)`$ |
| $`G+T`$ | $`\Theta(\frac{N}{\log n})`$ | $`\Theta(\frac{N}{n})`$ | $`\Theta(\frac{N}{n})`$ |
| $`D_T`$ | $`\Theta(\frac{N}{n^2})`$ | $`\Theta(u^2)`$ | $`O(d(n))`$ |

The depth $`\Theta(u^2)=\Theta(\sqrt{\log n})`$ in the middle column follows because $`d(n)=(\log n)^{o(1)}`$. A growing
T-depth can therefore be both **sublogarithmic and optimal** under
a specified width limit. The price of that limit is visible in the
T-count.

[Section 8](08-counts.md#85-selecting-a-block-of-a-truth-table)
proves the upper bound by selecting small blocks of a truth table.
At zero budget two outputs serve temporarily as the only extra wires
for the other outputs. The lower bound counts the information a
circuit can encode in its choice of Cliffords and T gates.

## 2.5. Deterministic classical preprocessing

**Theorem 4.** Suppose each real and imaginary part of a unit target
is supplied as a signed dyadic with $`n+15`$ fractional bits and error
at most $`2^{-n-15}`$ per component. Given this table and a workspace
budget $`B`$, a deterministic classical algorithm outputs the native
gate list and T-layer schedule of Theorem 3 in

```math
N\,\mathrm{poly}(n)
```

bit operations. The budget is supplied as
$`\min\{B,\lceil\sqrt N\rceil\}`$, since larger budgets give
the same bounds. Taking the cap gives all bounds of Theorem 1.
Given a Boolean truth table of size $`M=2^p`$, the exact query of
Theorem 2 can likewise be generated in $`M\,\mathrm{poly}(p+1)`$
bit operations.

The time is measured on a random-access machine charging for the
bits in addresses and operands. It includes the lookup circuits,
all numerical decisions and the output itself. The cost of obtaining
the supplied amplitudes from a different description is outside the
bound. The guarantee holds for every unit vector consistent with
the samples. In particular, no oracle for equality of real numbers
is needed.

[Section 3](03-state-preparation.md) constructs the tables by a
deterministic Walsh recursion and a fixed set of one-qubit rotations.
[Section 8.10](08-counts.md#810-generating-the-native-gate-list)
accounts for compiling them at each width. An [alternative input](12-word-lookup.md#an-optimal-length-input)
uses $`O(N)`$ bits in total.

## 2.6. Precision and workspace

We now allow the error to decrease with the size of the problem or even at a
fixed number of outputs. Write $`S=G+T`$ for total elementary gates. For
integers $`k\ge6`$, $`B\ge0`$ put

```math
\begin{aligned}
\epsilon&=2^{-k},\qquad A=Nk,\\
q&=n+B,\qquad W_k=\min\{q,\sqrt A\}.
\end{aligned}
```

**Theorem 5 (simultaneous counts).** Every complex unit vector $`\psi`$ on
$`n\ge1`$ qubits admits a measurement-free Clifford+T circuit on the outputs
and at most $`B`$ borrowed wires such that

```math
\begin{aligned}
V&=U\otimes I_b,\qquad b\le B,\\
\|U|0^n\rangle-\psi\|_2&<\epsilon .
\end{aligned}
```

The same circuit satisfies

```math
\begin{aligned}
T&=O(k+A/W_k),\\
S&=O(k+A/\log_2(W_k+2)),\\
D_T&=O(k+d(n)+A/q^2).
\end{aligned}
```

**Converse under approximate return.** Split the budget as $`B=a+b`$.
Initialize $`a`$ helpers to zero and discard them at the end. Test the
$`b`$ borrowed wires on just one input, half of a normalized maximally
entangled state with an inaccessible reference. Write $`\Phi_d`$ for
the joint projector with $`d=2^b`$, and $`\rho`$ for the final state of
the outputs, borrowed wires and reference. Require only

```math
 \tfrac12\|\rho-|\psi\rangle\langle\psi|\otimes\Phi_d\|_1\le\epsilon.
```

For a Haar-random target, with probability at least
$`1-2^{-\Omega(A)}`$, every circuit passing this test satisfies the
following bounds simultaneously over **all** budgets and splits.

```math
\begin{aligned}
T&=\Omega(k+A/W_k),\\
S&=\Omega(k+A/\log_2(W_k+2)),\\
D_T&=\Omega\!\left(1+A/q^2+
  \frac{k}{\sqrt{(n+a)q}}\right),\\
TD_T&=\Omega(k^2/(n+a)).
\end{aligned}
```

When $`a=B`$ the test concerns the output alone. Exact return for
every borrowed input on the preparation subspace, with output trace
distance at most $`\epsilon`$, also passes the test. A union over all
integers $`k\ge6`$ leaves one set of targets of probability
$`1-2^{-\Omega(N)}`$ as $`n`$ grows. All constants are absolute.

A circuit with initialized helpers can run the borrowed construction
and return those helpers exactly. Thus the **optimal worst-case orders**
of both counts agree for the two models. A particular target can require
far fewer gates.

For $`B=0`$ this gives matching worst-case T-depth $`\Theta(Nk/n^2)`$. For
$`q=\Theta(\sqrt{Nk})`$ and $`k\le N`$ it gives optimal worst-case T-count
$`\Theta(\sqrt{Nk})`$. At this width the depth upper bound is $`o(\log n)`$
whenever $`k=o(\log n)`$. The [constant-depth question](09-discussion.md#94-what-remains-open) for all targets at fixed error and square-root width remains open.

**Deterministic compilation.** Supply $`N`$ signed complex dyadic samples with
$`m=n+k+12`$ fractional bits, accurate to $`2^{-m}`$ in each real and
imaginary component. Use the budget cap of
[§12.5](12-word-lookup.md#125-finite-inputs-and-the-gate-list). In the bit
model of Theorem 4 a deterministic algorithm produces the borrowed circuit and
schedule in $`N\,2^{O(k)}\mathrm{poly}(n+k)`$ bit operations. For each fixed
$`c>0`$ and $`k\le cn`$, a shared synthesis table gives
$`N\,\mathrm{poly}_c(n)`$ time, with resource constants allowed to depend on
$`c`$ in this variant. Both Theorems 4 and 5 also accept
[shorter input descriptions](12-word-lookup.md#an-optimal-length-input)
of optimal worst-case length $`O(N)`$ and $`O(Nk)`$, respectively.

[Section 10](10-precision.md) bounds the number of rotation tables
independently of precision. [Section 11](11-rotations.md) implements the
chosen words with exact auxiliary return. [Section 12](12-word-lookup.md)
counts and generates the gates. [Section 13](13-lower-bounds.md) proves the
converse. [Section 15](15-loading.md) extends these bounds to a quantum
address selecting a table of states.

## 2.7. The cost of initialization

**Theorem 6 (depth separation).** For every precision use the same one-qubit target

```math
|\psi_*\rangle=\sqrt{2/3}|0\rangle+\sqrt{1/3}|1\rangle.
```

Use the same joint test as in Theorem 5 with one output and
$`\psi=\psi_*`$. For every $`k\ge6`$, independently of $`b`$,

```math
\begin{aligned}
T&\ge k-\log_2 24,\\
TD_T&\ge\frac{(k-\log_2 24)^2}{(1+a)\ln 4}.
\end{aligned}
```

The [determinant proof](13-lower-bounds.md#134-approximate-return-for-a-fixed-witness)
gives explicit constants for this one target at every precision. The
[typical-target proof](13-lower-bounds.md#135-approximate-return-for-typical-targets)
uses the same correlations and a counting argument.

Give each model $`\lceil Ck\rceil`$ auxiliary wires with $`C`$ sufficiently
large and impose $`T,S=O(k)`$. The two models have the same optimal count
orders $`\Theta(k)`$. With only borrowed wires the optimal T-depth is
$`\Theta(k)`$, even for the relaxed test. With initialized wires
[Section 14](14-initialization.md) gives $`O(\log(k+2))`$ by elementary
comparison trees and $`O(\sqrt{\log(k+2)})`$ via
[exact depth reduction](../REFERENCES.md#fs). Both clean circuits return all
helpers to zero exactly. The linear borrowed lower bound uses the T-count
constraint. Between the two endpoints, [§14.5](14-initialization.md#145-two-consequences)
bounds the depth for this state between $`\Omega(k/t)`$ and
$`O((k/t)\sqrt{\log(t+2)})`$ at the same counts, with
$`t=\min\{k,a+1\}`$.

For general $`n`$ and at least $`C(\sqrt{Nk}+k+n)`$ initialized helpers, the
faster construction attains the count orders of Theorem 5 at
$`O(\sqrt{\log(k+2)})`$ T-depth. This is an upper bound on clean T-depth. We
make no matching optimality claim for it.

## 2.8. Initialization at fixed accuracy

Fix the error at $`1/64`$ and vary the number of output qubits. The next
three results use the native layers of §2.1. Every upper bound here
prepares the target exactly and meets its stated return condition.
The lower bounds allow output trace distance $`1/64`$, hence also the vector error of
Theorem 1. We specify the return test separately in each case.

**Theorem 7 (one clean qubit per CCZ state).** Let
$`|C\rangle=\mathrm{CCZ}|+\rangle^{\otimes3}`$ and $`m\ge1`$.
For $`|C\rangle^{\otimes m}`$ with $`a`$ initialized helpers and any number
of borrowed wires, the minimum T-depth is

```math
D_T^{\min}=
\begin{cases}
1 & a\ge m,\\
2 & a\lt m .
\end{cases}
```

One layer requires at least $`4m`$ T gates. Both constructions use $`4m`$
T gates and linear total size. The lower bounds survive even if the borrowed
input is maximally mixed and **all** helpers are discarded.
[Proof in §16.1](16-fixed-depth.md#161-one-initialized-qubit-per-ccz-state).

For the next two results choose the coefficients independently and
uniformly in $`\mathbb F_2`$ and set

```math
\begin{aligned}
f(x)&=\bigoplus_{i\lt j\lt l} c_{ijl}x_ix_jx_l,\\
|f\rangle&=2^{-n/2}\sum_x(-1)^{f(x)}|x\rangle .
\end{aligned}
```

**Theorem 8 (one, three and four layers).** With probability
$`1-2^{-\Omega(n^3)}`$ over $`f`$, the following minima hold simultaneously.
Start the $`n`$ outputs at zero. In each row minimize over all finite
numbers of helpers of that kind alone, with no gate-count caps.

| Helpers | Systems tested at trace distance $`1/64`$ | Minimum T-depth |
| --- | --- | --- |
| Initialized to zero | Output alone | 1 |
| Jointly maximally mixed | Output alone, even discarding all helpers | 3 |
| Halves of Bell pairs | Output and all original pairs jointly | 4 |

The last two rows have identical physical inputs. In the third row the
reference halves are inaccessible and the [joint test](#26-precision-and-workspace)
uses just the prescribed zero input on the output register. For some
absolute $`\gamma\gt0`$, every circuit of T-depth at most three in that row
has joint target probability at most $`2^{-\gamma n}`$ on the same
typical set. See the [mixed-work bound](16-fixed-depth.md#167-two-layers-with-mixed-helpers)
and the [reference bound](16-fixed-depth.md#168-three-layers-with-a-reference).

[All three constructions](16-fixed-depth.md#162-parity-lists-for-cubic-phases)
are exact. They respectively restore all zeros, return the whole mixed
register in product with the target, and implement $`V=U\otimes I_b`$
on all inputs. Each uses $`O(n^2)`$ helpers and T gates and
$`O(n^3/\log n)`$ elementary gates. The total gate order is optimal for
typical cubics. Under **operator return** the one-versus-four comparison
has the sharper exceptional fraction $`2^{-\binom n3+O(n^2)}`$
by [§16.5](16-fixed-depth.md#165-packing-the-cubic-targets).

Both replacement depths are sharp across
[exact one-layer clean preparations](16-fixed-depth.md#166-the-cost-of-one-clean-layer).
If one layer of $`t`$ phase gates surrounded by Cliffords prepares
$`|\psi\rangle|0^a\rangle`$ exactly, three layers with $`3t`$ mixed
wires and $`7t`$ phase gates suffice with mixed return. Four layers
with $`4t`$ borrowed wires and $`15t`$ phase gates suffice with operator
return.

**Corollary (complementary bases).** Prepare a uniform helper string
in a uniformly chosen basis, all Z or all X. Use a fixed circuit given
neither choice. Test the target and require every helper to reproduce
its input bit in the chosen basis. For the same typical cubics the supremum
of mean success with at most three layers lies between $`1/2`$ and
$`(1+2^{-\gamma n})/2`$. Four layers attain one.
[Proof in §16.11](16-fixed-depth.md#1611-complementary-bases).

**Theorem 9 (depth under shared gate budgets).** Write $`h`$ for the
number of Hadamards and $`t`$ for the T-count of the scheduled circuit.
Let $`\tau=\tau(f)`$ be the minimum number of
[signed linear parities](16-fixed-depth.md#162-parity-lists-for-cubic-phases)
representing $`4f`$ modulo eight up to a diagonal Clifford. Compare only
initialized and reference-preserving borrowed helpers here. In both models
the smallest achievable $`h`$ is $`n`$, and at that minimum the smallest
$`t`$ is $`\tau`$. Initialized helpers must return to zero exactly.
The borrowed lower bounds need only the [joint test](#26-precision-and-workspace)
with $`a=0`$ and $`k=6`$.

Give both models the same nonnegative integer allowances

```math
h\le n+K,\qquad t\le\tau+s .
```

For $`K=o(n)`$ and $`s=o(n^2)`$, with probability $`1-2^{-\Omega(n^3)}`$,
$`\tau=\Theta(n^2)`$ and the respective minimum depths satisfy

```math
\begin{aligned}
D_{\mathrm{clean}}&=1,\\
D_{\mathrm{borrowed}}&=\Omega\!\left(\frac{n^2}{n(K+1)+s}\right),\\
D_{\mathrm{borrowed}}&=O(n).
\end{aligned}
```

In particular $`K=O(1)`$ and $`s=O(n)`$ give **one versus linear depth**.
A common auxiliary budget of $`\tau`$ suffices. The borrowed lower bound
allows unlimited width.

At $`h=n`$, every borrowed implementation with $`D_T\gt1`$ obeys

```math
t\ge\left\lceil\frac{D_T(\tau-n)}{D_T-1}\right\rceil .
```

At depth one, $`\tau\le n`$ is necessary. For $`\tau\ge n`$ and
$`t\le\tau+s`$, the depth is at least $`\lceil(\tau+s)/(n+s)\rceil`$.
[Section 17](17-gate-budgets.md) proves the bounds and gives a three-qubit
example attaining the two-layer price. Four layers at $`h=n`$ require
at least $`4(\tau-n)/3`$ T gates, a ratio of at least $`4/3-O(1/n)`$ to
$`\tau`$ for typical cubics. Whether this leading constant is attainable remains open.

[Next · State preparation without initialized ancillas](03-state-preparation.md)
