# 14. What initialization buys

For a single fixed target, changing the initial state of the workspace can
change the number of T layers by an unbounded factor.
[Section 13](13-lower-bounds.md#134-approximate-return-for-a-fixed-witness)
gives the lower bound even if borrowed return is tested approximately. The
clean construction below returns its helpers **exactly** to zero on every
logical input.

## 14.1. One state at every precision

Take $`|\psi_*\rangle=\sqrt{2/3}|0\rangle+\sqrt{1/3}|1\rangle`$. The output
has Z expectation $`1/3`$. Give each circuit the same budget of
$`\lceil Ck\rceil`$ auxiliary wires for a sufficiently large constant $`C`$
and require error $`2^{-k}`$. Write $`a`$ for the number of initialized
auxiliaries and allow the remaining wires to be borrowed.

At $`a=0`$, [Theorem 6](02-results.md#27-the-cost-of-initialization) forces
$`D_T=\Omega(k)`$ whenever $`T=O(k)`$. A direct word for the Y rotation
through $`2\arcsin(1/\sqrt3)`$ achieves $`T,S,D_T=O(k)`$ without any helpers
by [§11.1](11-rotations.md#111-a-fixed-alphabet). If only the width is capped
and T-count is unrestricted, the product inequality and $`T\le qD_T`$ give the
weaker $`D_T=\Omega(\sqrt k)`$ at $`a=0`$, $`q=\Theta(k)`$.

With initialized auxiliaries, the same linear T-count and total size permit
$`O(\log(k+2))`$ depth by a comparison tree. A faster implementation gives
$`O(\sqrt{\log(k+2)})`$ T-depth. Both constructions below work for arbitrary
targets. For the single output there is no address and no dependence on the
indicator construction. Even the elementary comparison proves an unbounded
separation.

## 14.2. Clean implementation of a rotation table

For general $`n`$ allow at least $`C(\sqrt{Nk}+k+n)`$ initialized helpers.
Approximate each half rotation by its actual algebraic word of length
$`O(k)`$. Use the whole word in one chunk. Retain the centers, 32 lanes and
exact amplification of [Section 11](11-rotations.md), changing only how the
scalar is encoded.

For a signed scalar $`s\in[-1,1]`$ with $`b'=O(k)`$ fractional bits set

```math
r=(1-s)2^{b'}\in\{0,\ldots,2^{b'+1}\}.
```

Use a uniform label $`y`$ on $`b'+1`$ bits by applying Hadamards to zeros.
Load $`r`$ by a [word query](12-word-lookup.md#121-an-exact-word-query)
indexed by the address and the lane. Use $`b'+2`$ bits to include the top
endpoint. For the identity lanes set $`r=0`$. Apply phase $`-1`$ when $`y<r`$,
undo the load, then undo the Hadamards. The zero-to-zero amplitude is exactly

```math
1-2r/2^{b'+1}=s.
```

Zero-extend $`y`$ for the comparison. For each interval of bits record
equality $`E`$ and strict less-than $`L`$. Merge consecutive high and low
intervals by

```math
\begin{aligned}
E&=E_1 E_2,\\
L&=L_1\oplus E_1 L_2 .
\end{aligned}
```

The two less-than cases are disjoint. Compute into fresh zero bits, apply Z to
the final answer and reverse. Each merge costs a constant number of elementary
gates, so a balanced tree costs $`O(k)`$ gates and work in $`O(\log(k+2))`$
depth.

The amplification projector tests the lane, scale bit and label $`y`$ for
zero. The completed block restores the threshold, comparison and phase scratch
for every basis choice of address, lane, label and payload. The subspace with
that scratch zero is therefore invariant under the block and its adjoint. Work
within this subspace. The reflection uses a separate AND tree, phase and
reversal with fresh clean scratch. The block equals $`R_x/2`$ exactly, so
[§11.7](11-rotations.md#117-exact-amplification-and-return-of-the-key) gives
the residual $`R_x`$ with zero leakage. Append its center. Since the key
starts at zero, there is no need for translated copies. Conjugate X by the
completed word and append the other X as in §11.3.

At this width the word queries take a constant number of blocks, or the single
tall shear of §12.1. With the borrowed indicators they cost $`O(d(n))`$
T-depth. The whole circuit therefore already gives $`O(d(n)+\log(k+2))`$
T-depth at both optimal count orders. The construction for a single output
uses only constant-size addresses to select lanes.

## 14.3. Faster comparison at linear size

We use [Folkertsma and Speelman, Theorem 1.1](../REFERENCES.md#fs). A
bounded-arity Clifford+T computation on $`u`$ wires of ordinary depth
$`O(\log(u+2))`$ has an exact clean implementation at constant depth with
fanout using $`2^{O(\log^2(u+2))}`$ wires. Each fanout expands into one CNOT
per target, so elementary size stays within that order and T-depth stays
constant. We apply this to computations followed later by their actual
inverses. Any common phase cancels.

Applying the theorem to the entire comparison could exceed the linear size
budget. Instead start with $`m`$ one-bit summaries and increase the group size
as the number of summaries falls. At stage $`j=1,2,\ldots`$ perform $`R`$
rounds. In each round merge disjoint consecutive groups of at most $`2^j`$
summaries in parallel, using full groups except possibly the last. Store all
intermediate results for reversal. Stop when one summary remains.

A group uses $`O(2^j)`$ wires and ordinary depth $`O(j+1)`$ by a balanced
tree. Its flattened circuit has size and width at most $`2^{C_6(j+1)^2}`$ for
an absolute constant $`C_6`$. The number of summaries entering stage $`j`$ is

```math
\left\lceil m\,2^{-Rj(j-1)/2}\right\rceil.
```

While the stage is active this is at most twice the unrounded quantity. Choose
a fixed integer $`R>2C_6`$. Summing the group costs including stored wires and
reversal gives at most a constant times

```math
m R\sum_{j\ge1}
2^{C_6(j+1)^2-Rj(j-1)/2}=O(m).
```

Only $`O(\sqrt{\log(m+2)})`$ stages are needed. Each round has constant
T-depth. This proves the same depth order with linear size and width for both
the comparison and the zero test.

## 14.4. Removing the remaining address dependence

For every indicator of bank length $`H`$, split its address into two nearly
equal fields. Build the two lists of at most $`2\sqrt H`$ equalities each in
parallel on private clean copies of the controls. Applying the same depth
theorem to each balanced equality tree costs in total

```math
O(\sqrt H)\,2^{O(\log^2(\log(H+2)+2))}
=O(H)
```

gates and wires. The copies made by CNOT are included. Pairwise ANDs on
further coherent copies, XOR into the bank and reversal cost linear size and
width in constant T-depth, as in
[§9.1](09-discussion.md#91-what-changes-with-initialized-workspace). Use this
clean implementation throughout, including the center predicates and state
reflections. The number of word queries is constant. The workspace assumption
covers the $`O(k)`$ comparison bits and $`O(\sqrt{Nk})`$ bank allocations.
With $`W_k=\sqrt{Nk}`$ we obtain

```math
\begin{aligned}
T&=O(k+\sqrt{Nk}),\\
S&=O(k+Nk/\log(W_k+2)),\\
D_T&=O(\sqrt{\log(k+2)}).
\end{aligned}
```

If $`\log^2(k+2)\le c n`$ for sufficiently small absolute $`c>0`$, flatten the
whole comparison and zero test directly. The cost $`2^{O(\log^2(k+2))}`$ fits
$`O(\sqrt{Nk})`$. In this range the clean T-depth is constant.

## 14.5. Two consequences

**Partially initialized work.** For the fixed witness let $`t=\min(k,a+1)`$.
The product bound and $`D_T\ge1`$ give $`\Omega(k/t)`$ depth at linear
T-count. For bounded $`a`$ use a direct word. Otherwise split an actual word
for the single rotation into pieces of length at most a sufficiently small
constant times $`t`$. Use §§14.2–14.3 to implement each piece exactly on the
initialized sector, appending its own center and restoring all helpers before
the next piece. There is no external address. The pieces multiply to the
chosen word, so the synthesis error is charged only once. With $`O(k/t)`$
pieces,

```math
\begin{aligned}
T,S&=O(k),\\
D_T&=O((k/t)\sqrt{\log(t+2)}).
\end{aligned}
```

**Growing outputs.** Set $`k=N=2^n`$ and supply the same sufficiently large
$`\Theta(N)`$ physical width to both models. The optimal worst-case counts are
$`T=\Theta(N)`$ and $`S=\Theta(N^2/n)`$. Clean circuits achieve $`O(\sqrt n)`$
T-depth. For typical targets at $`T=O(N)`$, exact borrowed return forces
$`\Omega(N/n)`$ T-depth at any width by
[§13.5](13-lower-bounds.md#135-exact-return-and-a-column-of-the-density-matrix).
Even without a count cap the stated width forces $`\Omega(\sqrt{N/n})`$
T-depth. This example uses error $`2^{-2^n}`$. The fixed-error problem in
[§9.4](09-discussion.md#94-what-remains-open) remains open.

[Next · Coherent state loading](15-loading.md)
