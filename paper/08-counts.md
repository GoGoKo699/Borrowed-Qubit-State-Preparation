# 8. Simultaneously optimal gate counts

The depth proof leaves one potentially expensive operation in each Boolean query. It applies a binary matrix to a bank of arbitrary bits and XORs the result into a second bank. At an address length of $`p`$ bits, writing out the matrix as one CNOT per nonzero entry could take order $`2^p`$ gates. We save a factor of order $`p`$ by treating columns in blocks. Sections 8.1–8.4 finish Theorems 1 and 2 at square-root width. Sections 8.5–8.9 prove the tradeoff in Theorem 3. Section 8.10 completes the classical generation bound in Theorem 4.

## 8.1. A rectangular CNOT construction

Let $`D`$ have $`H`$ rows and $`J`$ columns. We implement the linear map

```math
(X,h)\longmapsto(X,h\oplus DX)
```

without any helper wires. The construction adapts the blocking idea of [Patel, Markov and Hayes](../REFERENCES.md#pmh). Put $`q=\max(H,J)`$ and $`u=\max(1,\lfloor(\log_2 q)/2\rfloor)`$. Split the columns into blocks of at most $`u`$ consecutive columns. For a given block, group the rows according to their pattern on that block. Ignore the all-zero pattern.

For each remaining group choose one representative row $`r`$. Every target in the group should receive the same parity of the current control block. Execute three steps.

1. XOR the original $`h_r`$ into all other target bits in that group.
2. XOR the selected control bits into $`h_r`$ to form the required parity on top of its old value.
3. Repeat step 1 using the new $`h_r`$.

For every nonrepresentative the old value of $`h_r`$ occurs twice and cancels. The representative itself has exactly the desired update. This works on arbitrary bank contents, including values left by earlier column blocks. Each block costs at most $`2H+u2^u=O(q)`$ CNOTs. There are $`\lceil J/u\rceil`$ blocks, so the cost is

```math
O\!\left(q+\frac{qJ}{\log_2(q+2)}\right).
```

Reversing the CNOT list has the same cost. This argument counts elementary gates and places no limit on the number of sequential CNOTs within a Clifford interval.

## 8.2. Completing the lookup proof

For the balanced split in [§4.3](04-lookup.md) we have $`HJ=M=2^p`$, $`q=\Theta(\sqrt M)`$ and $`\log_2(q+2)=\Theta(p+1)`$. Each rectangular map costs $`O(M/(p+1))`$ gates.

In the bilinear operation of §4.4, exactly four of the eight parity patterns require $`DX`$. Compute and undo the map for each of these four patterns. The remaining CNOTs and Hadamards cost $`O(H+1)`$ per pattern. The four evaluations together have at most 32 T layers outside the indicators. All phase gates act on distinct private bits within each layer. The rectangular map changes neither this schedule nor the T-count.

The four indicator visits have combined volume $`O(\sqrt M)`$ by [§7.3](07-depth.md). They have combined T-depth $`O(d(p))`$. The two arbitrary banks and the phase bits need $`H+J+H=O(\sqrt M)`$ wires, plus $`O(\sqrt M)`$ private indicator helpers. Since $`\sqrt M=O(M/(p+1))`$, the resulting query has

```math
\begin{aligned}
T,\ b&=O(\sqrt M),\\
G&=O(M/(p+1)),\\
D_T&=O(d(p)).
\end{aligned}
```

The address, both banks and every helper are restored. The four evaluations give exactly the required XOR on the target, so this completes Theorem 2.

## 8.3. One state preparation circuit

[Section 3](03-state-preparation.md) uses a constant number of scalar queries on at most $`n`$ bits, including those inside actual inverses. In the banked layout this means at most 376 queries. The fixed rotation words have constant cost. We reuse the borrowed pool only at completed boundaries. The function $`2^p/(p+1)`$ is nondecreasing for integer $`p\ge0`$. Summing the query costs, adding $`O(n)`$ elementary Clifford gates and $`O(1)`$ additional T gates, and including the separate borrowed sign target gives

```math
\begin{aligned}
T,\ b&=O(2^{n/2}),\\
G+T&=O(2^n/n),\\
D_T&=O(d(n)).
\end{aligned}
```

Every step used to reduce the count is exact. In particular the linear maps act only on the banks already allocated in §4. The same circuit therefore satisfies the vector error and exact factorization in Theorem 1.

## 8.4. Worst-case lower bounds

**T-count.** Fix all borrowed inputs to zero. The output then has the form $`U|0^n\rangle\otimes|0^b\rangle`$. For normalized vectors their trace distance is at most their Euclidean distance. Hence [Gosset, Kothari and Wu](../REFERENCES.md#gkw), Theorem 4.1, applies at fixed accuracy and gives $`T=\Omega(\sqrt N)`$. Specializing the borrowed input is valid because the circuit must work on every borrowed state.

**Total count.** A circuit of at most $`s`$ elementary gates touches at most $`2s`$ auxiliary wires. Label them by first use after specializing to zero. Over the fixed one- and two-qubit alphabet, the number of words of length at most $`s`$ is at most

```math
2^{O((s+1)\log_2(n+s+2))}.
```

One output vector within distance $`\eta=1/64`$ of a target must have squared overlap at least $`1-\eta^2`$ with it. For a fixed output and a Haar-uniform target in dimension $`N`$, this event has probability $`(\eta^2)^{N-1}`$. To see this, align the fixed output with the first coordinate. The squared overlap is distributed as $`E_1/\sum_{i=1}^N E_i`$ for independent mean-one exponential variables obtained by normalizing a complex Gaussian vector. Conditioning on $`E_2,\ldots,E_N`$ and integrating the exponential tail gives the stated probability.

Covering every target therefore requires $`(s+1)\log_2(n+s+2)=\Omega(N)`$. For $`s\le N`$ the logarithm is $`O(n)`$, and for $`s>N`$ the desired lower bound holds immediately. Thus $`s=\Omega(N/n)`$, even if the number of available borrowed wires is unrestricted.

## 8.5. Selecting a block of a truth table

We now prove [Theorem 3](02-results.md#24-the-workspace-tradeoff).
The two indicators in §4 use one bank each. To shrink the banks,
split the table into smaller blocks and visit the blocks sequentially.
The key is to compute the indicators only a constant number of times
**across the entire traversal**.

Split a $`p`$-bit address into $`(c,a,b)`$ with lengths $`r,s,s`$. Put

```math
H=2^s,\quad K=2^r,\quad M=2^p=KH^2.
```

Write $`D_t`$ for the $`H`$-by-$`H`$ matrix with entries $`f(t,a,b)`$.
For arbitrary $`H`$-bit banks $`Y,X`$ define $`L_t=Y^{\mathsf T}D_t X`$
over the binary field. We first add $`L_c`$ to the target bit $`z`$.

### One controlled block

Let $`P_t`$ be the circuit of [§4.4](04-lookup.md#44-implementing-the-bilinear-form)
adding $`L_t`$ into one arbitrary bit $`e`$. For a separate control $`h`$,
write $`C`$ for a Toffoli adding $`he`$ to $`z`$. Run chronologically

```math
P_t,\quad C,\quad P_t^\dagger,\quad C^\dagger .
```

The target gains $`h(e\oplus L_t)\oplus he=hL_t`$. The bit $`e`$ and
all private work return, including the Toffoli's private phase wire.
Both $`P_t`$ and the Toffoli are exact,
including their phases. By §§5.1 and 8.1 this controlled block costs
$`O(H)`$ T gates, $`O(H)`$ borrowed bits and $`O(H^2/\log(H+2))`$ total
gates in $`O(1)`$ T layers. We can reuse its work after every block.

### Two traversals remove the unknown controls

When $`r=0`$ use $`P_0`$ directly on $`z`$. Otherwise reserve $`r`$ arbitrary
bits with initial values $`w_1,\ldots,w_r`$. Traverse the binary tree of
block labels in depth-first order. On the edge choosing bit $`t_i`$ at
level $`i`$, put $`\lambda_i=[c_i=t_i]`$. Update the bit for that level so
that, along the current path, the stored values are

```math
\begin{aligned}
v_1&=w_1\oplus\lambda_1,\\
v_i&=w_i\oplus v_{i-1}\lambda_i
\qquad (2\le i\le r).
\end{aligned}
```

At level one use a CNOT, adding an X for a negative literal. Deeper
levels use Toffolis with possibly complemented address controls.
At leaf $`t`$ use the controlled block with $`h=v_r`$. Reverse each edge
update on leaving its subtree. Thus each bit has its original value
before the next update at that level.

Follow this traversal with the actual inverse of a traversal that
omits the level-one updates but still visits every leaf. Along a
given path the second recurrence starts at $`v'_1=w_1`$. Inductively

```math
v_i\oplus v'_i=\prod_{j=1}^i\lambda_j.
```

Every completed leaf preserves the address, banks and control bits.
The leaves commute as additions to $`z`$. The contribution from the two
visits to $`t`$ is therefore $`[c=t]L_t`$, even when $`r=1`$. Both traversals
restore the entire stack. This proves the selected map $`F_c`$ on all
basis inputs with phase one, hence also on arbitrary joint inputs.
The tree has $`2K-2`$ edges, so all selector operations together cost
$`O(K)`$ gates.

### Reuse the indicators

Let $`A`$ add $`e_a`$ into $`Y`$ and let $`J`$ add $`e_b`$ into $`X`$ by
[§7.3](07-depth.md#73-normalizing-the-indicator-with-three-blocks).
Use the [four-corner identity](04-lookup.md#41-four-evaluations-cancel-the-unknown-banks)
with $`F_c`$ as the bilinear operation. Run the following sequence in
chronological order, continuing on the second line.

```math
\begin{aligned}
&F_c,\ A,\ F_c^\dagger,\ J,\\
&F_c,\ A^\dagger,\ F_c^\dagger,\ J^\dagger .
\end{aligned}
```

The target gains $`e_a^{\mathsf T}D_c e_b=f(c,a,b)`$. The two indicator
banks, selectors and helpers return exactly. There are four indicator
visits in total. With an absolute constant $`a_0`$ large enough to
include the two banks, helper pools and a separate sign target for
§3.1, the bounds are

```math
\begin{aligned}
\text{borrowed bits}&\le a_0 H+p,\\
T&=O(KH),\\
G+T&=O(KH^2/\log(H+2)),\\
D_T&=O(K+d(s)).
\end{aligned}
```

In particular, the indicator cost is additive in the depth estimate.
The selected bilinear circuit contains no calls to the indicators.

## 8.6. Fitting a specified budget

First suppose $`B\ge C_0(n+2)`$ for a fixed integer $`C_0\ge 4a_0+4`$.
For a query on $`2\le p\le n`$ bits take $`H`$ to be the largest power
of two at most

```math
\min\{\sqrt M,\ B/(2a_0)\}.
```

Now $`a_0H+p\le B`$ and $`K=M/H^2`$ is an integer. In particular, an
odd $`p`$ can leave two blocks even when space is plentiful. Queries on
zero or one address bit are affine and need no work beyond the caller's
target.

* If the budget sets the minimum, $`H=\Theta(B)`$. The query uses
  $`O(M/B)`$ T gates, $`O(M/\log(B+2))`$ total gates and
  $`O(M/B^2+d(p))`$ T-depth.
* If $`\sqrt M`$ sets the minimum, $`K\le2`$. The costs are
  $`O(\sqrt M)`$ T gates, $`O(M/(p+1))`$ total gates and $`O(d(p))`$
  T-depth.

Recall $`W=\min\{n+B,\sqrt N\}`$ and $`L=\log_2(W+2)`$. In this range
$`W=O(B)`$ and $`L=O(\log(B+2))`$. In the second case use $`W\le\sqrt N`$,
$`L=O(n+1)`$ and $`M/(p+1)\le N/(n+1)`$. In either case the costs per
query are bounded by $`O(N/W)`$, $`O(N/L)`$ and $`O(N/W^2+d(n))`$,
respectively. Applying [§3.5](03-state-preparation.md#35-selection-and-resource-accounting)
and reusing the same pool proves the upper bounds for these budgets.

We also need the query estimate in isolation. On $`\ell`$ address bits
with a budget of $`C_0(\ell+2)`$ borrowed bits, the exact XOR costs

```math
\begin{aligned}
T&=O(2^\ell/\ell),\\
G+T&=O(2^\ell/\log(\ell+2)),\\
D_T&=O(2^\ell/\ell^2).
\end{aligned}
```

Here $`\ell\ge1`$. For large $`\ell`$ the budget sets the minimum and
$`d(\ell)=o(2^\ell/\ell^2)`$. The remaining finite cases fit by
enlarging the constants. This estimate uses only §8.5 and the bank
allocation, independently of any smaller-workspace construction.

## 8.7. Exact lookup with one borrowed bit

Consider a $`p`$-bit address and an arbitrary target $`z`$. We will use
one further bit $`h`$ of unknown initial value. When a lookup uses only
part of the address, the other address wires can serve as its temporary
workspace. Their exact restoration is what permits the subsequent
control test.

### A conjunction with one spare wire

An X with $`m`$ controls can be implemented with one arbitrary extra
wire in $`O((m+1)^2)`$ elementary gates. We use the splitting identity of
[Barenco et al.](../REFERENCES.md#barenco). For at most two controls
use X, CNOT or the exact Toffoli of §5.1, which may use the spare wire.
For $`m\ge3`$ divide the controls into groups of sizes
$`\lceil(m+1)/2\rceil`$ and $`\lfloor(m-1)/2\rfloor`$. Denote the two
conjunctions by $`a`$ and $`b`$. Toggle the spare bit $`e`$ by $`a`$, toggle
the target by $`eb`$, then undo the first and second operations in
that order. The net change is $`ab`$.

The first subcall may borrow the target and the second may borrow
one member of the first group. Each subcall is exact on all inputs
and returns its own spare bit. There are four calls, each with
number of controls minus one at most $`\lceil(m-1)/2\rceil`$.
This gives the quadratic bound by a recursion of height at most
$`\lceil\log_2(m-1)\rceil`$. Complemented controls can be handled by
X gates around the whole operation.

### Alternating the roles of the address fields

For large $`p`$ split the address into $`(c,u)`$ with
$`\ell=\lfloor p/(2C_0+2)\rfloor`$ low bits $`u`$. Then $`\ell=\Theta(p)`$
and $`p-\ell\ge C_0(\ell+2)`$. For every high label $`t`$ use two words.

* $`A_t`$ adds $`f(t,u)`$ to $`h`$ by the last estimate of §8.6. The label
  $`t`$ is a circuit constant. All $`p-\ell`$ wires of $`c`$ are available
  as borrowed work and are restored.
* $`C_t`$ adds $`h[c=t]`$ to $`z`$ by the conjunction above. One wire of
  $`u`$ serves as the spare bit and is restored.

Run $`A_t,C_t,A_t^\dagger,C_t^\dagger`$ in chronological order.
The bit $`h`$ returns and $`z`$ gains

```math
\begin{aligned}
&(h\oplus f(t,u))[c=t]\oplus h[c=t]\\
&\qquad = f(t,u)[c=t].
\end{aligned}
```

Exactly one label contributes. At no point does a test rely on
address bits still in use as scratch. Thus the completed query is
the required exact XOR with only one external borrowed bit, including
on entangled inputs. For bounded $`p`$ use one conjunction per marked
address with $`h`$ as the spare bit.

There are $`2^{p-\ell}`$ high labels. Their conjunctions together
cost $`O(p^2 2^{p-\ell})=o(2^p/p^2)`$ gates and at most that much
T-depth. Multiplying the low-query bounds by the number of labels
gives, for all $`p\ge1`$,

```math
\begin{aligned}
T&=O(2^p/p),\\
G+T&=O(2^p/\log(p+2)),\\
D_T&=O(2^p/p^2).
\end{aligned}
```

The construction borrows address wires internally and promises
their restoration at the end. It does not promise that the address
stays unchanged throughout the query.

## 8.8. State preparation on the output wires alone

Use the [output-only layout of Section 3](03-state-preparation.md)
with $`s=\min(n,12)`$. For every nonconstant lookup use §8.7.
We check the physical wires at the two places where all outputs
might otherwise be occupied.

**Signs.** When $`n>12`$ the prefix has $`n-12`$ bits. Together with
the ten index bits this leaves two outputs. Use them as the target
and helper of each sign, including both reflections and the inverse
of $`A`$. The completed operations act as identity on this pair even
for arbitrary joint inputs. Starting at zero, the two wires are
therefore still at zero after amplification. For $`n\le12`$ the
rotation tree begins directly on $`|0^n\rangle`$.

**Rotations.** Until the last output bit, use that bit as the
lookup helper. For rotations targeting the last bit, use the
[half-sum and half-difference construction](03-state-preparation.md#34-writing-complex-suffixes-with-the-correct-phase).
Its two tables for each angle omit the penultimate wire from the
address, freeing that wire as the helper. It is restored before
each CNOT that uses it as a control. This works even after the
two wires have become entangled. At $`n=1`$ use unconditional gates.

Thus [§3.5](03-state-preparation.md#35-selection-and-resource-accounting)
already includes every approximation. There are at most 526 queries
on at most $`n`$ bits. Each bound in §8.7 increases eventually with
the address length, so their sum and the remaining $`O(n)`$ Clifford
and $`O(1)`$ T gates give

```math
\begin{aligned}
T&=O(N/n),\\
G+T&=O(N/\log(n+2)),\\
D_T&=O(N/n^2).
\end{aligned}
```

No external qubit is used. For every $`B<C_0(n+2)`$ we have
$`W=\Theta(n)`$ asymptotically, and can leave all supplied qubits
untouched. This completes the upper bound of Theorem 3. The exact
general XOR of §8.7 still uses one helper. The state preparation
argument supplies that helper from among the outputs.

## 8.9. A common hard target across budgets

We count possible output rays for the two gate bounds separately.
By §8.4 any one ray covers at most $`2^{-12(N-1)}`$ of the unit
sphere at our vector error. Ignoring a global phase only enlarges
the set it can cover. A union of $`2^{cN}`$ such sets with, for
example, $`c\le6`$ therefore has exponentially small Haar measure.

### Up to square-root width

Fix $`q=n+B\le\sqrt N`$. Pad smaller circuits with idle wires and
set all borrowed inputs to zero. For total gates $`s`$, at most
$`5q^2`$ labels are available at each step. The number of words of
length at most $`s`$ is at most $`(5q^2)^{s+1}`$. Hence for
$`s\le c_1 N/\log_2(q+2)`$ with a sufficiently small fixed $`c_1>0`$
the number of output rays is at most $`2^{6N}`$ for large $`n`$.

For T-count we refine the Pauli count of
[Low, Kliuchnikov and Schaeffer](../REFERENCES.md#lks), §5.
Move all Cliffords to the left in the matrix product. Conjugation
by a Clifford takes a signed Hermitian Pauli to another such Pauli.
Up to a scalar phase every word with $`t`$ T or inverse T gates becomes

```math
\begin{aligned}
V&=C R(P_t)\cdots R(P_1),\\
R(P)&=\exp(-i\pi P/8).
\end{aligned}
```

A negative sign on $`P`$ covers an inverse rotation. Record the
$`t`$ signed Paulis, then only the following $`2n`$ images for the
terminal Clifford $`C`$,

```math
C^\dagger X_i C,\qquad C^\dagger Z_i C
\qquad (1\le i\le n).
```

These images determine the conjugate of every output Pauli, with
its phase. Together with the rotations they determine all its
expectations on the output of the circuit starting at $`|0^q\rangle`$.
Those expectations determine the reduced density matrix on the
outputs. Exact return makes it a pure ray. Thus we have no need to
record the Clifford action on the other generators.

Each of the $`t+2n`$ entries has at most $`2\cdot4^q`$ choices.
Summing the geometric series for up to $`t`$ rotations gives at most

```math
2^{1+(2q+1)(t+2n)}
```

rays. For $`t\le N/q`$ the exponent is at most $`(2+o(1))N`$
uniformly, since $`n\le q\le\sqrt N`$ and $`n\sqrt N=o(N)`$.
Finally a native T layer contains at most $`q`$ rotations on distinct
wires, so $`D_T\ge T/q`$. This gives the stated three lower bounds
for each such budget outside an exponentially small exceptional set.

### Arbitrarily many wires

For the total count, the relabeling argument in §8.4 already counts
all widths together. At $`s\le c_2 N/n`$ with sufficiently small
absolute $`c_2>0`$ it gives at most $`2^{6N}`$ possibilities.

For T-count we give a width-independent version of the preceding
record so that the exceptional set can also be chosen independently
of width. List its $`k=t+2n`$ signed Paulis in order as $`Q_1,\ldots,Q_k`$.
Writing each rotation as a linear combination of identity and its
Pauli shows that we need only the expectations on $`|0^q\rangle`$ of
ordered products of these entries. The following data suffice.

1. Record which pairs anticommute. This determines the sign from
   sorting any word and cancelling equal indices in pairs, since
   $`Q_j^2=I`$.
2. Let $`x_j`$ be the binary mask of sites where $`Q_j`$ has an X or Y.
   Record a basis of the kernel of $`a\mapsto\bigoplus_j a_jx_j`$.
   This basis consists of at most $`k`$ strings of length $`k`$, whatever
   the physical width.
3. For each kernel basis vector $`a`$ record the phase of the ordered
   product $`Q_1^{a_1}\cdots Q_k^{a_k}`$ on $`|0^q\rangle`$. It is one
   of $`1,-1,i,-i`$.

Outside the kernel the product flips at least one bit, so its
expectation vanishes. Inside the kernel, multiply the words for the
chosen basis vectors in a representation of $`a`$. They are diagonal
and their recorded phases multiply. Sorting this concatenated word
and cancelling pairs gives the desired ordered product up to a sign
specified by the first item. This recovers every required expectation,
including the phases of products that are not Hermitian.

There are $`O(k^2)`$ bits of data. Allowing up to $`t`$ rotations gives
at most $`2^{O((t+2n)^2)}`$ output rays over **all finite widths**.
Taking $`t\le c_3\sqrt N`$ with a sufficiently small absolute $`c_3>0`$
again gives at most $`2^{6N}`$ rays for large $`n`$. This argument gives
the fixed-error T-count lower bound directly in our model. The result
of [Gosset, Kothari and Wu](../REFERENCES.md#gkw) cited in §8.4
also treats accuracy dependence.

When $`n+B>\sqrt N`$ the capped width is $`W=\sqrt N`$,
$`\log_2(W+2)=\Theta(n)`$ and $`N/W^2=1`$. The unrestricted bounds
then give both counts. At least one T layer is necessary outside
the same exceptional set.

Take a union over the two counts, the at most $`\sqrt N`$ integer
widths in the first case and the single unrestricted case. Its
measure is $`2^{-\Omega(N)}`$. All lower bounds hold simultaneously
on the complement. This proves Theorem 3.

## 8.10. Generating the native gate list

We finish the proof of Theorem 4. [Section 3.5](03-state-preparation.md#35-selection-and-resource-accounting)
supplies a constant number of explicit scalar truth tables on at most
$`n`$ bits, together with $`O(n)`$ other gates. We show that replacing
the tables by scheduled elementary gates takes $`N\,\mathrm{poly}(n)`$
bit operations, including the choice of workspace. We charge memory
addresses and arithmetic operands by their bit lengths in a
random-access model. The input budget is capped at
$`\lceil\sqrt N\rceil`$. Ignoring further wires leaves $`W`$ unchanged.

### Exact clock decisions

In [§5.2](05-clocks.md#52-short-relative-extraction), let $`Q=2^r`$
be the short modulus, $`m=128(r+1)`$ and $`L_0=\max(4,Q)`$.
Write $`\xi=e^{2\pi i/L_0}`$. Multiply each comparison of squared
distances, including the separation test, by four. Its difference is
an algebraic integer $`\alpha`$ expressed as a sum of powers of $`\xi`$
with integer coefficients of total absolute value at most $`32m`$.
Indeed, twice a mean is a sum of two roots of unity. Each scaled
squared difference thus has coefficient ℓ₁ norm at most sixteen.

Reduce modulo the cyclotomic polynomial $`X^{L_0/2}+1`$ to detect
equality, including decoder ties. Otherwise the field norm is a
nonzero integer and every conjugate has modulus at most $`32m`$. Hence

```math
|\alpha|\ge (32m)^{-(L_0/2-1)}.
```

Certified approximations of the powers to
$`O(L_0\log(m+2))`$ fractional bits therefore decide the sign in
$`\mathrm{poly}(L_0,m)`$ bit operations. For example, use the
convergent arctangent series in Machin's formula for $`\pi`$ and Taylor
bounds on the bounded angles reduced to one turn.

For a raw indicator on $`p`$ bits, put $`k=\lceil\log_2(p+1)\rceil`$.
We have $`r\le k`$ and $`L_0=O(p+1)`$. Test at most $`(2Q)^m`$ probe
lists against all label pairs, costing $`2^{O(k^2)}`$ bit operations.
Decode all sign records by the same comparisons. Compute the
calibration probability by summing the rationally weighted products
of §5.2 in the same ring. There are at most $`Q^2 2^{2m}`$ terms.
After clearing the common denominator, each product has coefficient
ℓ₁ norm at most $`4^{2m}`$, so even the accumulated coefficients have
$`O(k)`$ bits. The dyadic branch weights then follow by exact integer
arithmetic.

### Compiling the indicators

The direct tables of §5.1 have explicit arithmetic entries. In §7.1
one can evaluate each function on $`h=O(k^2)`$ bits and form its
multilinear coefficients by summing over subsets, using at most
$`3^h`$ summands over all coefficients. For each input of a routing
table in §6.3, enumerate the labels, the candidate shifts and the
slots to find the prescribed permutation. Their indices have $`O(k)`$
bits. With the arity bound $`a_*`$ of §7.2 the table construction thus
costs $`2^{O(a_*+k)}`$ bit operations.

Let $`R(p)`$ count the work to build a raw indicator in local wire
coordinates. With the direct base cases of §7.2, the same count of
rows, slots and child calls as there gives

```math
\begin{aligned}
R(p)&\le 2^{p+O(k^2+a_*+1)}\\
&\quad{}\times(1+\max_{j\le a_*}R(j)).
\end{aligned}
```

Polynomial factors in $`p`$ for local indices and arithmetic fit in
the exponent. Since $`k^2+a_*=o(p)`$, the volume induction of §7.2
gives $`R(p)=O(2^{2p})`$. The three blocks of §7.3 therefore cost

```math
\mathrm{poly}(p+1)
\big(2^p+2^{2\lceil p/3\rceil}\big)
=2^p\,\mathrm{poly}(p+1).
```

### Choosing the banks and emitting the circuit

For each column block in §8.1, sort the rows by pattern and scan
each group once. Across all matrices of §8.5 this costs
$`KH^2\,\mathrm{poly}(n)`$ bit operations. Since $`KH^2=2^p`$,
the traversal and four indicator visits fit the same time bound.
The balanced construction of Theorem 2 likewise costs
$`2^p\,\mathrm{poly}(p+1)`$ on a supplied truth table.

No numerical value of $`a_0`$ or $`C_0`$ is needed. For
$`B\ge4(n+2)`$, try §8.5 with $`s`$ descending from $`\lfloor p/2\rfloor`$
until the actual layout fits, counting the caller's sign bit.
At $`s=0`$ the indicators are X gates. The two one-bit banks, the
bit $`e`$, two phase helpers and a sign bit need at most six wires
beyond the $`p`$ selectors. By §8.5 the largest feasible $`H`$ has order
$`\min(\sqrt M,B)`$, as a sufficiently small constant fraction of
this minimum rounded down to a power of two always fits for large
$`n`$. This gives the bounds of §8.6 with at most $`O(n)`$ trials.

For smaller budgets use §8.8. To implement §8.7 when $`p\ge16`$,
take $`\ell=\lfloor p/8\rfloor`$ and apply the same descending search
on the low field with the $`p-\ell`$ high wires. Since
$`p-\ell\ge\ell+6`$, at least $`s=0`$ fits. Asymptotically the chosen
$`H`$ has order $`\ell`$. This preserves the bounds of §8.7.
Each of the $`2^{p-\ell}`$ labels costs
$`2^\ell\,\mathrm{poly}(n)`$ bit operations including its conjunction.
For $`p<16`$ use the direct conjunctions. In particular the two
reserved outputs in §8.8 suffice even at $`B=0`$.

Assign private wire intervals by summing concurrent allocations and
reusing returned scratch between sequential operations. For each
subword record its T-depth, adding depths in series and taking the
maximum in parallel. Assign the resulting layer offsets to its gates,
reversing and adjointing the actual words for inverse calls. A stable
sort by T layer and intervening Clifford interval preserves the
required order on shared controls. This needs no array indexed by
both time and wire. All final indices have $`O(n+1)`$ bits.
The polynomial overhead for addressing, sorting and writing out the
gates keeps the total at $`N\,\mathrm{poly}(n)`$ bit operations.
Taking $`B=\lceil\sqrt N\rceil`$ gives the circuit of Theorem 1.
Varying the budget covers Theorem 3.

[Next · Discussion](09-discussion.md)
