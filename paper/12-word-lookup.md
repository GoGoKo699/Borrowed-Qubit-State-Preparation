# 12. Word lookup and classical compilation

[Section 11](11-rotations.md) reduces a chunk of a rotation word to a
constant number of table calls. The mask of a chunk has many bits.
To write them together we stack the matrices for all output bits
before synthesizing a single linear map. This extends the
[parallel bilinear query](../PROVENANCE.md#precision-and-initialization)
using the rectangular gate count of §8.1.

## 12.1. An exact word query

Let $`f`$ have $`M=2^p`$ rows of $`u\ge1`$ bits each.
The address and the $`u`$-bit target are separate from a pool of $`b`$
borrowed helpers. For a sufficiently large absolute constant $`c_0`$
assume

```math
b\ge c_0(p+2),\qquad u\le b/c_0.
```

Write $`S=G+T`$ and $`L=\log_2(2+\min\{b,\sqrt{Mu}\})`$.
The exact map

```math
|x,z,w\rangle\longmapsto
|x,z\oplus f(x),w\rangle
```

has a circuit with phase one and simultaneous costs

```math
\begin{aligned}
T&=O(\sqrt{Mu}+Mu/b),\\
S&=O(u+Mu/L),\\
D_T&=O(d(p)+Mu/b^2).
\end{aligned}
```

We use the [indicator of §7.3](07-depth.md#73-normalizing-the-indicator-with-three-blocks)
on $`a`$ bits. It adds a one-hot vector to an arbitrary bank with
$`O(2^a)`$ gates and work in $`O(d(a))`$ T layers. Only the depth
estimate needs the full indicator construction. For the counts,
split the address into two nearly equal parts. At each of the
[four corners](04-lookup.md#41-four-evaluations-cancel-the-unknown-banks)
add all pairwise products of the two banks to distinct targets by
exact Toffolis. The shifts are the two smaller indicators. Each
pair of shifts contributes one product of indicator entries, giving
the full indicator. The recurrence for gates and work has two calls
on each half and $`O(2^a)`$ further cost, hence is $`O(2^a)`$ by
induction with direct bases at $`a=0,1`$.

### More output bits than rows

Let $`U`$ be the least power of two at least $`u`$, so
$`u\le U<2u`$. If $`U>M`$, then $`u>M`$ since $`M`$ is a power of two.
Use an arbitrary bank $`X`$ of length $`M`$ and form the $`u`$-by-$`M`$
matrix $`D`$ with columns $`f(x)`$. Let $`A`$ add $`e_x`$ to $`X`$ and
let $`P`$ add $`DX`$ to $`z`$. Run

```math
P,\quad A,\quad P^\dagger,\quad A^\dagger .
```

The bank returns and the target receives $`DX\oplus D(X\oplus e_x)=f(x)`$.
The two indicators cost $`O(M)`$ gates and work in $`O(d(p))`$ T layers.
[Section 8.1](08-counts.md#81-a-rectangular-cnot-construction)
implements the tall linear map without helpers in

```math
O\!\left(u+\frac{Mu}{\log_2(u+2)}\right)
```

CNOTs. The additive $`u`$ pays even for a single input column.
Since $`M<\sqrt{Mu}<u`$, these costs fit the claim, including
the helper allocation.

## 12.2. Stacking the output matrices

Suppose $`U\le M`$. The construction below uses at most $`a_0J+p`$
helpers for an absolute integer $`a_0`$. Take the largest power
of two $`J`$ at most $`\min\{\sqrt{MU},b/(2a_0)\}`$. For
$`c_0\ge4a_0+4`$ we have $`J\ge U`$ and $`a_0J+p\le b`$. Put

```math
\begin{aligned}
H&=J/U,\\
K&=M/(HJ)=MU/J^2.
\end{aligned}
```

All three dimensions $`K,H,J`$ are integral powers of two.
Split the address as $`(c,a,b')`$ indexing a block, row and column
respectively. For block $`t`$ and output $`j`$ let $`D_{t,j}`$ be
the $`H`$-by-$`J`$ matrix of that bit. Stack these matrices vertically.
The result has $`uH\le J`$ rows and $`J`$ columns.

On arbitrary banks $`Y,X`$ of lengths $`H,J`$ define a vector over
the binary field by

```math
L_t(Y,X)_j=Y^{\mathsf T}D_{t,j}X.
```

Let $`P_t`$ add this vector to a word $`z`$. Conjugating by Hadamards
on all targets turns the addition into a product of signs, one for
each pair $`(j,i)`$, with exponents

```math
z_j Y_i (D_{t,j}X)_i .
```

Use a private arbitrary bit $`r`$ for each pair. For the three
factors $`x_1,x_2,x_3`$ the
[cubic identity](05-clocks.md#51-elementary-tools-with-borrowed-work)
gives

```math
\begin{aligned}
&\sum_{E\subseteq\{1,2,3\}}(-1)^{|E|}
  \left(r\oplus\bigoplus_{a\in E}x_a\right)\\
&\qquad=-4(-1)^r x_1x_2x_3\\
&\qquad\equiv4x_1x_2x_3\pmod 8 .
\end{aligned}
```

For each subset compute all its parities into the private bits,
apply T for even cardinality or T-dagger for odd cardinality,
then reverse the parity circuit. All physical T targets in this
layer are distinct. The shared inputs occur only in Clifford
intervals. Whenever the third factor occurs, one rectangular map
from $`X`$ into the private bits supplies all its entries.
By §8.1 this costs $`O(J^2/\log_2(J+2))`$ gates including reversal.
The remaining parities and Hadamards cost $`O(J)`$ gates. We obtain
$`P_t`$ in eight T layers with $`O(J)`$ T gates and private bits.

## 12.3. Selecting the block once per corner

We need the addition $`F_c`$ of $`L_c(Y,X)`$ at the input block
label. If $`K=1`$ use $`P_0`$ directly. Otherwise follow the
[two traversals of §8.5](08-counts.md#two-traversals-remove-the-unknown-controls).

At a leaf with selector bit $`h`$, run $`P_t`$ on a separate
arbitrary word $`e`$ and let $`C`$ add $`he`$ into $`z`$. Execute

```math
P_t,\quad C,\quad P_t^\dagger,\quad C^\dagger .
```

The old $`e`$ cancels and $`z`$ gains $`hL_t(Y,X)`$. Only $`C`$
needs the extra control. Its $`u`$ Toffolis share $`h`$ and use
one private phase bit per output as above. Thus each leaf still
costs $`O(1)`$ T layers and $`O(J)`$ work.

Each leaf preserves the address, both banks and the selector stack.
The word additions therefore commute, and the same selector controls
all $`u`$ bits. At leaf $`t`$, the two selector values of §8.5 satisfy
$`v_r\oplus v'_r=[c=t]`$ for $`r=\log_2 K`$. The two visits together
add $`[c=t]L_t(Y,X)`$ to $`z`$. The traversals restore all $`r`$ stack
bits and cost $`O(K)`$ gates for the edge updates.

Let $`A`$ toggle $`Y`$ by $`e_a`$ and $`B'`$ toggle $`X`$ by $`e_{b'}`$.
Run chronologically

```math
\begin{aligned}
&F_c,\ A,\ F_c^\dagger,\ B',\\
&F_c,\ A^\dagger,\ F_c^\dagger,\ (B')^\dagger .
\end{aligned}
```

For every $`j`$ the four corners add $`e_a^{\mathsf T}D_{c,j}e_{b'}`$.
There are **four indicator visits in total** across all blocks
and output bits. Both banks and all helpers return with phase one.
The two banks, indicator work, temporary word and private phase
bits fit in $`a_0J`$ wires for fixed $`a_0`$, plus at most $`p`$
stack bits. The indicator cost is additive in depth. Altogether

```math
\begin{aligned}
T&=O(KJ),\\
S&=O(KJ^2/\log_2(J+2)),\\
D_T&=O(K+d(p)).
\end{aligned}
```

Substituting $`K=MU/J^2`$ and
$`J=\Theta(\min\{\sqrt{Mu},b\})`$ proves the bounds in §12.1.

## 12.4. Fitting the rotation words at every width

Return to $`N=2^n`$, $`q=n+B`$ and $`W_k=\min\{q,\sqrt{Nk}\}`$. We
prove the upper bounds of [Theorem 5](02-results.md#26-precision-and-workspace)
on one circuit.

**Few borrowed wires.** For $`B<C_0(n+2)`$
[§11.2](11-rotations.md#112-one-letter-at-a-time) gives all three
estimates directly. The [one-helper lookup](08-counts.md#87-exact-lookup-with-one-borrowed-bit)
and the output allocation of [Section 10](10-precision.md) suffice
even at $`B=0`$.

**Allocating a query.** For $`B\ge C_0(n+2)`$ we have
$`q=\Theta(B)`$. Reserve $`b=\lfloor B/2\rfloor`$ wires for the
query pool. Take a chunk capacity in letters of

```math
w=\min\{k,\lfloor B/C_1\rfloor\}.
```

A chunk of at most $`w`$ letters uses a core of $`O(w)`$ bits and
a constant number of key bits and other helpers. Pad the tables to
a common $`p=n+O(1)`$ address length covering all lane bits, with
$`M=\Theta(N)`$ rows. Repeat each row for every value of any added
address bits. These bits can be arbitrary returned wires. Pad all
outputs to a common $`u=\Theta(w)`$ by adding zero columns with
separate arbitrary targets. Use this same word query for the short
center predicates and for signs. In particular their cost also
benefits from a large pool.

Outside the pool allow space for the core, key, spare, padded
targets and additional address bits, keeping the query address,
target and helpers disjoint. The mask target is the core itself.
All other allocations outside the outputs and the pool together
cost at most $`C_2(w+1)+n`$ wires for an absolute $`C_2`$.
Choose $`C_1`$ large enough for this linear cost and $`u\le b/c_0`$
and then $`C_0`$ large enough for the constant costs and
$`b\ge c_0(p+2)`$. Reuse the pool at completed query boundaries.

**Summing the calls.** There are $`O(k/w)`$ chunks and table
calls, including inverse visits, amplification and all translated
key sectors. Each chunk has $`O(w)`$ further gates. Including the
address Hadamards gives $`O(n+k)`$ local gates with $`O(k)`$ T
gates and T-depth. The $`O(n)`$ term fits the total count since
$`W_k\le\sqrt{Nk}`$.

If $`w=k`$ there are constantly many calls. In §12.1 we have
$`L=\Theta(\log_2(W_k+2))`$ and $`d(p)=O(d(n))`$. Also

```math
\sqrt{Nk}+Nk/B=\Theta(Nk/W_k).
```

If $`w<k`$, then $`w=\Theta(B)`$ and $`k=\Omega(B)`$. Summing
the T-count and depth over $`O(k/B)`$ calls gives

```math
\begin{aligned}
T&=O(k\sqrt{N/B}+Nk/B)\\
 &=O(k+Nk/B),\\
D_T&=O(k\,d(n)/B+Nk/B^2)\\
 &=O(k+Nk/B^2).
\end{aligned}
```

We used $`\sqrt{x}\le 1+x`$ for $`x\ge0`$ and $`d(n)=O(B)`$.
In this case $`\min\{B,\sqrt{NB}\}`$ lies between $`\sqrt B`$
and $`B`$, so $`L=\Theta(\log_2(B+2))`$. The $`u`$ summands in
§12.1 total $`O(k)`$. The others total $`O(Nk/\log_2(B+2))`$,
which suffices since $`W_k\le q=O(B)`$.

Combining the cases gives

```math
\begin{aligned}
T&=O(k+Nk/W_k),\\
S&=O(k+Nk/\log_2(W_k+2)),\\
D_T&=O(k+d(n)+Nk/q^2).
\end{aligned}
```

These bounds include $`k>N`$. The exact word queries preserve
the return guarantee and introduce no further approximation.

## 12.5. Finite inputs and the gate list

We charge the bits of operands and addresses on a random-access
machine. Take the $`N`$ signed dyadic pairs of §10, with
$`m=n+k+12`$ fractional bits and error at most $`2^{-m}`$ per
real component. Supply the binary budget capped at

```math
\left\lceil C_4(n+\sqrt{Nk}+k)\right\rceil
```

for a sufficiently large fixed $`C_4`$. Beyond the cap both widths
give $`W_k=\sqrt{Nk}`$ and $`Nk/q^2\le1`$. Unused wires stay idle.

**Angles and centers.** The Walsh and rounding steps of §10
take $`N\,\mathrm{poly}(n+k)`$ bit operations. When $`t_i>0`$
form $`t_i/v_i`$ exactly before evaluating the second filter.
Both quantities have $`O(n+k)`$ bits, even for a tiny nonzero
entry. Use interval arithmetic to approximate each desired rotation
or half rotation within the numerical tolerance $`2^{-k-18}`$
of §11. For $`x\in[-1,1]`$ use

```math
\arccos x=\mathrm{atan2}(\sqrt{1-x^2},x).
```

Clamp the approximated argument to the interval and the radicand
at zero. Twice the requested fractional precision plus guard bits
suffices at the endpoints by the square-root error bound. For phases
and tree angles test zeros and quadrants exactly on the input
integers. Divide the smaller magnitude by the larger before evaluating
an arctangent, using squared comparisons for subtree norms. Range
reduction and convergent series on bounded intervals give polynomial
bit cost. Round the four real quaternion coordinates to within a
quarter of the tolerance in Euclidean norm, then normalize. This
at most doubles the error and supplies an exact algebraic unitary
for word synthesis.

Use half-open boxes in §11, including the final endpoint. For
a chunk matrix $`D_x`$ test coordinates in both embeddings by
exact comparisons in $`\mathbb Q(\sqrt2)`$. The optional identity
test uses $`2-\mathrm{Tr}(D_x)<1/64^2`$ in **each** embedding.
For a unitary in $`\mathrm{SU}(2)`$ the left side is its squared
operator distance to identity. Searching words in order of length
for an encountered box terminates by the input word. Finitely
many boxes give an absolute bound on the shortest lengths.
Multiplying actual letters, computing coefficients and writing
masks take polynomial time in $`n+k`$ per row.

**Choosing a layout.** [Section 8.10](08-counts.md#810-generating-the-native-gate-list)
generates the indicators, groups matrix rows, assigns private wires
and schedules Clifford intervals and T layers. For a fixed split
the stacked matrices have $`KuHJ=Mu`$ entries altogether.
The tall case has one matrix with $`Mu`$ entries. Its row grouping
also takes $`Mu\,\mathrm{poly}(n+k)`$ bit operations. The indicator
banks, tree visits and emitted gates fit this time bound per query.

One may use actual wire counts to choose the layout. For
$`B\ge4(n+2)`$ try integer capacities from $`\min(k,B)`$ down to
one. For each, use a common table shape as above and charge the
largest concurrent allocation, including all padding. Keep the pool
separate. For $`U\le M`$ try powers of two from the largest at most
$`\sqrt{MU}`$ down to $`U`$. For $`U>M`$ test the full indicator.
Stop at the first feasible capacity and largest feasible bank.
Use the scalar construction for smaller budgets or if no trial fits.

To see why this search suffices, the selector stack needs at most
$`p\le n+O(1)`$ pool bits. The extra address bits need at most
$`n+O(1)`$ bits outside the pool. Thus for large $`B\ge4(n+2)`$
a fixed fraction of each half remains. The allocation estimates
above fit any $`w`$ up to a sufficiently small fixed multiple of
$`B`$ with $`w\le k`$. Hence either $`w=k`$ or $`w=\Theta(B)`$.
In the stacked case a sufficiently small fixed fraction of
$`\min\{\sqrt{MU},B\}`$ rounded down to a power of two fits whenever
it is at least $`U`$. Otherwise any feasible $`J\ge U`$ already
has the required order. The remaining bounded cases are absorbed
by absolute constants. This proves the same estimates without
requiring numerical values of the allocation constants.

The number of trials is polynomial in $`n+k`$, including the
possible bank sizes. Use actual reversed and adjointed gate lists
for inverse visits. Each address and layer index has $`O(n+k)`$
bits. Together with the scalar schedule of §8.10 this gives
$`N\,\mathrm{poly}(n+k)`$ bit operations outside the synthesis of
the one-qubit words.

### An optimal-length input

The working precision need not be the storage cost per amplitude.
Take $`t=15`$ for Theorem 4 or $`t=k+12`$ for Theorem 5, and set
$`h=\lceil(n+1)/2\rceil`$. Supply the $`2N`$ real coordinates as
integers $`z_i`$ in units of $`2^{-h-t}`$, accurate to one such unit.
The decoded vector $`y`$ satisfies $`\|y-\psi\|_2\le2^{-t}`$.

For each integer write its sign, the low $`t`$ bits of its magnitude
and the remaining quotient in unary with a terminator. Even a target
concentrated on a few coordinates fits the bound, since

```math
 \sum_i\lfloor |z_i|/2^t\rfloor
 \le 2^h\sum_i|y_i|
 \le 2^h\sqrt{2N}(1+2^{-t})=O(N).
```

To use the existing compiler, target $`y/\|y\|_2`$. On its usual grid
with $`n+t`$ fractional bits supply the signed integers

```math
 \mathrm{sgn}(z_i)
 \left\lfloor\sqrt{\frac{2^{2(n+t)}z_i^2}{\sum_j z_j^2}}\right\rfloor .
```

Integer division followed by integer square root suffices. Each sample
meets the original component guarantee for this normalized target.
The additional vector error is at most $`2^{1-t}`$. In
[§3.5](03-state-preparation.md#35-selection-and-resource-accounting) the resulting bound is
$`(631+4)/65536<1/64`$. In [§10.5](10-precision.md#105-error-on-the-full-register)
the three original terms sum to at most
$`(2^{-10}+2^{-8})2^{-k}`$, leaving room for $`2^{-k-11}`$.

Thus $`O(N)`$ or $`O(Nk)`$ input bits suffice, respectively, with
$`N\,\mathrm{poly}(n+t)`$ decoding time. The [cap bound](13-lower-bounds.md#131-counting-at-every-width)
requires $`\Omega(Nk)`$ bits in the worst case for any description
selecting a circuit at error $`2^{-k}`$. Take $`k=6`$ for fixed error.

## 12.6. Deterministic synthesis time

For each evaluated rotation enumerate alphabet words in increasing
length. At operator tolerance $`\tau=2^{-k-18}`$ estimate each
distance within $`\tau/8`$ and accept an estimate below $`\tau/2`$.
Every accepted word suffices and every word within $`\tau/4`$
passes. The covering result of §11.1 ensures termination at length
$`O(k)`$. The letter matrices are exact algebraic matrices. The
resulting unconditional bit bound for the whole compilation is

```math
N\,2^{O(k)}\mathrm{poly}(n+k).
```

For every fixed $`c>0`$ and $`6\le k\le cn`$ we can
achieve $`N\,\mathrm{poly}_c(n)`$ bit operations by sharing one
table of words across all addresses. The word length in this
refinement is $`O_c(k)`$. We give the details because searching
independently at all addresses would already exceed the time
bound for some precisions in this range.

### A shared net

Represent a matrix in $`\mathrm{SU}(2)`$ by its real unit quaternion.
Euclidean distance of the quaternions equals operator distance
of the matrices. Indeed the difference matrix $`D`$ satisfies
$`D^\dagger D=\|v\|^2 I`$ for the coordinate difference $`v`$.
At precision $`s`$
use a grid of mesh $`2^{-s-6}`$ in $`[-1,1]^4`$. For each nonzero
grid point normalize it and search as above for a word within
$`2^{-s-2}`$ of its direction. This gives a table of $`2^{O(s)}`$
words of length $`O(s)`$ at cost at most
$`2^{C_5s}\mathrm{poly}(s)`$ bit operations. To query the table,
approximate each coordinate within half a mesh and round to a
nearest grid coordinate. The resulting point is within two meshes
of the input, hence nonzero. Normalizing it at most doubles that
distance. Including the stored word error gives less than $`2^{-s}`$.

Try $`s=1,2,\ldots,k+18`$ in order under one cumulative budget of
$`N`$ bit operations for building the nets. Keep the last completed
one. For some fixed $`\gamma>0`$ with $`C_5\gamma<1`$ the geometric
sum with polynomial factors guarantees at least

```math
s=\min\{k+18,\lfloor\gamma n\rfloor\}
```

for sufficiently large $`n`$. This rule needs no covering constant.
If the target precision is reached, use that net directly.
If fewer than 32 bits are available and more are needed, use
direct search. In this latter case $`n`$ is bounded and so is
$`k\le cn`$ for fixed $`c`$. Otherwise the starting precision is
at least 32 and of order $`n`$.

### A bounded number of refinements

Use the balanced commutator step of
[Solovay–Kitaev synthesis](../REFERENCES.md#rotation-synthesis).
Suppose the current procedure gives a word $`U_0`$ for any
$`U\in\mathrm{SU}(2)`$ within $`\delta=2^{-\ell}`$ for
$`\ell\ge32`$. Write

```math
\begin{aligned}
UU_0^\dagger&=rI+i v\cdot\sigma,\\
\sigma&=(X,Y,Z).
\end{aligned}
```

Then $`\|v\|\le\delta`$ and $`1-r\le\delta^2/2`$.
Round $`v`$ to a dyadic vector $`y`$ within
$`\delta^{3/2}/8`$. If $`\|y\|\le\delta^{3/2}/2`$, tested by
squaring, keep $`U_0`$. Its error is already $`O(\delta^{3/2})`$.

Otherwise choose a unit vector $`e`$ perpendicular to $`y`$ by
crossing with the coordinate axis of least absolute component
and normalizing. Set $`t=\sqrt{\|y\|/2}`$ and define

```math
\begin{aligned}
B&=t\,e\cdot\sigma,\\
C&=t\,(e\times y/\|y\|)\cdot\sigma.
\end{aligned}
```

The Pauli product rule gives $`[iB,iC]=i y\cdot\sigma`$ and
$`t\le\sqrt\delta`$. With $`V=e^{iB}`$ and $`W=e^{iC}`$ the
commutator $`VWV^\dagger W^\dagger`$ equals
$`I+i y\cdot\sigma`$ through degree two in $`B,C`$. The remaining
terms have norm at most

```math
(4t)^3e^{4t}/6\le30\delta^{3/2}.
```

Replace $`V,W`$ by words of the current accuracy $`\delta`$ and
use their actual inverses. To bound the change use

```math
\begin{aligned}
&VWV^\dagger W^\dagger-I\\
&\qquad=[V-I,W-I]V^\dagger W^\dagger .
\end{aligned}
```

Both differences inside the bracket have norm at most
$`\sqrt\delta`$. Replacing both changes the bracket by at most
$`4\delta^{3/2}+2\delta^2`$. Changing the final inverse product
costs at most another $`4\delta^2`$ after multiplication by the
original bracket. Thus left multiplying $`U_0`$ by the new
commutator gives error at most $`64\delta^{3/2}`$ including the
rounding of $`v`$ and the scalar error $`1-r`$. The same bound
covers the skipped correction.

One level multiplies the maximum length by at most five and
allows $`\ell\gets\lfloor3\ell/2\rfloor-6`$. This increases
$`\ell`$ by a factor of at least $`5/4`$ starting at 32.
From $`s=\Theta(n)`$ a number of levels depending only on $`c`$
and $`\gamma`$ suffices to reach $`k+18`$. Every nontrivial
normalization above has inverse length $`O(\delta^{-3/2})`$,
since the chosen cross product has length at least
$`\sqrt{2/3}\,\|y\|`$. Guard bits therefore cost only
$`\mathrm{poly}_c(n)`$ per address. The dyadic comparisons and
grid choices require no exact comparisons of transcendental
values. This proves the refined time bound. The costs here
concern the borrowed construction. [Section 14](14-initialization.md)
compares its quantum resources with initialized work.

[Next · Lower bounds and approximate return](13-lower-bounds.md)
