# 6. Removing initialized workspace

The relative XOR in [§5.3](05-clocks.md#53-windows-of-relative-digits) still needs a small register
initialized to zero. We can replace that register by several borrowed
registers. We arrange that **on one half of the input space the data
reach a slot with a known zero register**. Flipping one bit lets the
same circuit handle the other half. No measurement is needed.

We give two reversible ways to arrange this. A ternary tree already
suffices for sublogarithmic T-depth. A second construction uses five
table operations on a larger set of inputs. This fixed number of
operations makes the recursion in [§7](07-depth.md) possible.

## 6.1. Selective echo

Suppose a unitary $`V`$ uses a $`K`$-bit register called the *key*.
On the whole subspace with key zero its action, up to a constant phase, is

```math
 |0^K,d,t,z\rangle\longmapsto
 |0^K,d,t\oplus f(d),z\rangle .
```

Here $`d`$ labels an orthonormal basis of the data, $`t`$ is an
arbitrary computational target word, and $`z`$ denotes arbitrary private
work. The basis of the data need never be implemented by a circuit.
For our application it is the joint clock eigenbasis.

Add an arbitrary word $`y`$ of the same length as $`t`$. We call
the data and the two words $`t,y`$ the *payload* and write $`w`$ for
its width. The register $`z`$ stays separate. Extend $`V`$ by the
identity on $`y`$. Let $`C`$ XOR $`t`$ into $`y`$ only if the key
is zero. Run the following gates in chronological order.

```math
 C,\quad V,\quad C,\quad V^\dagger .
```

On key zero, the values copied into $`y`$ differ by $`f(d)`$.
The adjoint restores the original target and cancels any common phase.
The specified action maps the entire zero-key subspace **onto** itself.
Unitarity therefore preserves its orthogonal complement. Both copies
act as identity there, even if $`V`$ mixes nonzero keys with one another
or changes the data and private work. The actions of $`V`$ and its adjoint
then cancel. The resulting circuit preserves every key and
changes only $`y`$, adding $`f(d)`$ exactly on key zero.

**Two complementary subspaces.** Use multiple slots, each with its own
key, payload and private work. The actual data occupy a designated root
slot and the actual output word $`Y`$ is external to all slots.
Every other input is arbitrary. Suppose a reversible circuit $`J`$
changes coordinates on the keys and permutes whole payloads according
to those keys. Require just one implication for a designated bit $`b`$
of the original key register.

> If the original $`b`$ is zero, the root payload reaches a slot whose
> key after $`J`$ is zero.

Run $`J`$, the selective echo on all slots in parallel, and
$`J^\dagger`$. Call this operation $`W`$. Because every echo preserves
the new keys, the reverse routing restores the original payload
locations and the original keys. For $`b=0`$, the root copy word has
gained $`f(d)`$ for the actual input data. Other copy words can also
have changed. No assumption about the root copy on $`b=1`$ is needed.

Let $`E`$ copy the root $`y`$ into $`Y`$ by XOR only when $`b=0`$.
Execute

```math
 E,\quad W,\quad E,\quad W^\dagger .
```

If $`b=0`$, the difference of the copied values is $`f(d)`$. If
$`b=1`$, both copies are inactive. In both cases $`W^\dagger`$
undoes every internal change because the external target takes no
part in $`W`$. Repeat this entire sequence conjugated by X on $`b`$.
Exactly one sequence contributes for each original key. This proves
the unconditional XOR on a basis, hence on arbitrary superpositions,
including correlations between slots and with external references.

The copies within a slot use the direct tables of [§5.1](05-clocks.md)
with at most $`K+1`$ input bits per output. Each target has private
scratch. During these copies all shared key bits serve only as
unchanged CNOT controls. The external copies use the same technique
with a single key bit.

The two sequences together use eight visits to $`J`$ or its inverse
and eight parallel applications of $`V`$ or its inverse, independently
of the number of slots. For $`K=0`$ the first selective echo alone
suffices, using $`Y`$ in place of $`y`$.

## 6.2. Direct ternary routing

For $`K\ge1`$ take $`3^{K-1}`$ slots as leaves of a complete ternary
tree. We describe packing from the leaves to the root. The circuit
$`J`$ in §6.1 will be the **inverse** of this packing.

Each node receives three $`m`$-bit keys with $`m\ge2`$ and the
corresponding payloads. Exchange the left payload with the first
payload having a zero key. Do nothing if there is no such key or the
left key is already zero. Then apply the following disjoint
transpositions to the keys interpreted as unsigned integers, fixing
all unlisted triples.

```math
 \begin{aligned}
 (1,b,c)&\leftrightarrow(b,0,c) &&(b\ge2,\ c\ge1),\\
 (1,1,c)&\leftrightarrow(c,1,0) &&(c\ge2),\\
 (1,1,1)&\leftrightarrow(2,2,0).
 \end{aligned}
```

The left sides exhaust all triples of nonzero keys with first key one.
Every right side contains a zero and starts with a key at least two.
Consequently, whenever all three original keys are nonzero, the new
left key is at least two. Retain its high $`m-1`$ bits as the parent
key and its payload as the parent payload. All unused bits remain
in the circuit for reversal.

A zero parent key thus implies that some child key was zero and that
its payload was moved to the left. Induction up the tree shows that a
zero root bit certifies that the root payload came from a leaf with
zero key. Reversing the packing gives the required implication for
$`J`$ on every packed input. For $`K=1`$ the single leaf already
has this property.

**Implementing a node.** For the first family of transpositions, flip
the low bit of the second key when its higher bits are nonzero. This
changes $`(1,b)`$ to $`(1,b\oplus1)`$ for $`b\ge2`$ and fixes
$`(b,0)`$. In these coordinates the desired swap is

```math
 P(a,b)=(b\oplus1,a\oplus1)
```

restricted to the union of the transformed pairs with $`c\ge1`$.
Undo the initial low-bit operation afterwards. For the second family
use the first and third keys instead and require the middle key to be
one. For the last pair use translation by the bitwise XOR of the
triples, restricted to that pair.

In each case $`P`$ is an involution and the restriction predicate
$`H`$ is invariant under $`P`$. Toggle an arbitrary bit $`g`$ by
$`H`$, apply $`P`$ controlled by the new bit, undo the toggle and
apply $`P`$ controlled by the old bit. Invariance restores $`g`$,
and $`P^{g}P^{g\oplus H}=P^H`$. Controlled swaps and bit flips
implement the controlled affine maps. The predicate toggles use direct
tables on at most $`3m`$ inputs. Payload routing takes a constant
number of conditional swaps, each implemented by three conditional
XORs. Each XOR bit uses one source bit and the unchanged keys.
Parallel targets and distinct nodes have separate work.

Thus each level costs $`O(\log^2(m+2))`$ T-depth and each node uses
$`(w+1)2^{O(m)}`$ gates and wires. Write $`D_V`$ for the T-depth
of $`V`$ and $`B_V`$ for a common bound on its T-count, elementary
Clifford count and width, also allowing its actual inverse. Summing
over the tree and applying §6.1 gives the simultaneous bounds

```math
\begin{aligned}
&D_T=O\!\left(D_V+K\log^2(K+2)+1\right),\\
&T,\ G,\ b_{\rm borrowed}\le 2^{O(K+1)}(B_V+w+1).
\end{aligned}
```

For the entire relative XOR of [§5.3](05-clocks.md#53-windows-of-relative-digits),
choose window length $`s=\lceil\sqrt k\rceil`$. We have $`K=O(s)`$,
$`w=O(k)`$ and $`B_V=2^{O(k)}`$. Removing all initialized inputs
once around the entire procedure, including its reverse, gives

```math
\begin{aligned}
D_T&=O\!\left(\sqrt k\log^4(k+2)\right),\\
T,\ G,\ b_{\rm borrowed}\ &\le 2^{O(k)} .
\end{aligned}
```

## 6.3. Shifted routing

The ternary circuit pays for $`K-1`$ levels of routing. We now replace
them by a fixed number of table operations. The tables will be large,
so we track the number of physical bits they read.

**Coordinates on the keys.** For $`K\ge1`$ put

```math
\begin{aligned}
&M=2^K,\qquad r=4K+2,\\
&L=2^{r+K-1}=2^{5K+1}.
\end{aligned}
```

Use $`L`$ slots indexed by binary strings $`i`$ of length $`r+K-1`$.
Define the binary $`K\times r`$ matrix $`A_i`$ by
$`(A_i)_{j,\ell}=i_{j+\ell}`$ for $`0\le j\lt K`$ and
$`0\le\ell\lt r`$. For every nonzero $`v\in\mathbb F_2^r`$,
$`A_i v`$ is uniform over the $`K`$-bit strings as $`i`$ ranges
over all slots. Indeed, if $`\ell`$ is the last nonzero position of
$`v`$, row $`j`$ contains a new rightmost variable $`i_{j+\ell}`$
with coefficient one. The map from $`i`$ to $`A_i v`$ therefore has
rank $`K`$.

Regard the $`KL`$ packed key bits as two registers $`h,\lambda`$ of
lengths $`KL-r,r`$. We use the invertible CNOT change of coordinates

```math
 (h,\lambda)\longmapsto (X_i)_i,\qquad
 X_i=B_i h\oplus A_i\lambda .
```

For an explicit choice of $`B_i`$, reserve bit zero in each slot
$`i=e_\ell`$, the unit vector at position $`\ell`$, for
$`0\le\ell\lt r`$. Place $`h`$ on the other positions with zero
contribution to the reserved ones. The reserved bits of $`X`$ then
give exactly $`\lambda_\ell`$. Given those bits, XORing their known
linear functions into the remaining positions recovers $`h`$. This
costs $`O((KL)^2)`$ CNOTs in either direction, including any wire
permutation. No bit is initialized in this change of basis.

**Avoiding the bad labels.** Fix $`h`$. Let $`S`$ be the set of
labels $`\lambda`$ for which every $`X_i`$ is nonzero. Put
$`m=|S|`$ and let $`n_y(i)`$ count the labels in $`S`$ with
$`A_i\lambda=y`$. For every $`i`$, the value $`B_i h`$ is missing
because it would give $`X_i=0`$.
This gives the inequality below. The equality follows by counting
ordered pairs in $`S`$. Identical labels always collide, and distinct
labels collide with probability $`1/M`$ by the rank calculation.

```math
\begin{aligned}
\frac{m^2}{M^2}&\le \mathbb E_i\sum_y(n_y(i)-m/M)^2\\
&=m+\frac{m(m-1)}M-\frac{m^2}M\\
&=m(1-1/M).
\end{aligned}
```

Hence $`m\le M(M-1)`$, including the empty case.
The difference set $`S\oplus S`$ has fewer than $`M^4`$ elements.
There are $`2^{r-1}=2M^4`$ vectors with first bit one. Choose a vector
$`(1,\Delta(h))`$ outside $`S\oplus S`$ by finite enumeration for
each $`h`$. This average over slots only proves existence. The circuit
uses fixed tables.

Before the CNOT change of coordinates write $`\lambda=(b,u)`$ and
perform the following two table XORs in order.

```math
 b\gets b\oplus[(0,u)\in S],\qquad
 u\gets u\oplus b\,\Delta(h).
```

The first table reads $`h,u`$ and the second reads $`h`$ and the
updated $`b`$. Both are reversible on every input. If the original
$`b`$ is zero and $`(0,u)`$ is good, the label stays fixed. If it is
bad, the new label $`(1,u\oplus\Delta(h))`$ is good by the choice
of difference. Thus every label with original $`b=0`$ gives at least
one zero key after the CNOT map. The index of that key can vary.

**Routing the payload.** Exchange the root payload with the first
zero-key payload. Use the identity when the root is selected or when
no key is zero. Three table XORs suffice. The first XORs the root
into the selected nonroot payload, the second XORs the current selected
nonroot payload into the root, and the third repeats the first.
Selection is part of each table. The first and third read only the keys
and root payload. The second reads only the keys and nonroot payloads.
All targets of a table are disjoint from its inputs. These are full
payload swaps, so they also transport data in the clock eigenbasis.

Together the two label updates, the CNOT map and the three payload
updates give $`J`$ for §6.1. The input and output lengths of each
of the five tables are bounded by

```math
 a_*=(K+w)L=(K+w)2^{5K+1}.
```

Crucially, the private work of $`V`$ never enters a table address.
A table with $`m`$ inputs and $`l`$ outputs uses two visits to an
exact $`m`$-bit indicator and at most $`2l2^m`$ CNOTs for the two
binary shears of [§5.1](05-clocks.md#a-direct-boolean-table).
One indicator bank serves the whole output word. The number of
sequential indicator visits for the resulting XOR is at most

```math
 2\cdot2\cdot2\cdot5\cdot2=80 .
```

The factors count the two original sectors, $`W`$ and its inverse,
$`J`$ and its inverse, five tables per $`J`$, and two visits per table.
The leaf and external copy tests still use the direct tables of §5.1.
Only these five routing tables per $`J`$ will call recursively
constructed indicators. The next section shows that their arities
can be made strictly smaller than the original address length.

[Next · Recursive depth reduction](07-depth.md)
