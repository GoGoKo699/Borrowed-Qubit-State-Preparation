# 2. Computational model and main results

## 2.1. The circuit model

Write $`N=2^n`$ for $`n\ge 1`$. All logarithms are base two unless explicitly indicated. We use measurement-free circuits over H, S, CNOT, T and T-dagger, with all-to-all connectivity. Count T and T-dagger together as $`T`$, and count the elementary Clifford gates as $`G`$. For example, $`Z=S^2`$ and $`X=HZH`$ cost a constant number of gates. A native T layer consists of T or T-dagger gates on **distinct physical qubits**. Write $`D_T`$ for the number of sequential such layers. Clifford circuits of arbitrary depth may separate them. Their gates count in $`G`$.

There are two kinds of qubits in the state preparation problem.

* The $`n`$ **output** wires start in $`|0^n\rangle`$. Their initial zeros can be used during the computation.
* The $`b`$ **borrowed** wires may have any joint state, even entangled with an inaccessible reference. We require an operator identity on the whole space. If $`I_b`$ denotes the identity on all $`b`$ borrowed wires, the implemented operator must be $`U\otimes I_b`$. This identity also specifies the action on inputs entangled across the output and borrowed wires, although state preparation itself starts with the output register in its all-zero state.

There are **no further initialized wires**. Intermediate lemmas sometimes assume clean inputs. [Section 6](06-routing.md) removes those assumptions before the lemmas are used in the final circuit. Every table, controlled operation and inverse is implemented and charged. No measurement, postselection, reset, supplied oracle, special input state or hardware memory access is available. The circuit depends on the target. Theorem 4 bounds the classical cost of generating it from a finite amplitude table.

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
accounts for compiling them at each width.

[Next · State preparation without initialized ancillas](03-state-preparation.md)
