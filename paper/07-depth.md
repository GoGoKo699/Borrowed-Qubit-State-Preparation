# 7. Recursive depth reduction

**Indicator lemma.** For every address length $`p\ge0`$ there is an exact
circuit with no initialized helpers that acts on all inputs as

```math
 |x,Y,w\rangle\longmapsto |x,Y\oplus e_x,w\rangle .
```

Here $`e_x`$ is the unit vector at position $`x`$ in a bank of
$`2^p`$ bits and $`w`$ is all borrowed workspace. The same circuit
has bounds

```math
\begin{aligned}
T,\ G,\ b_{\rm borrowed}&=O(2^p),\\
D_T&=O(d(p)),\\
d(p)&=2^{C\sqrt{\log_2\log_2(p+4)}}
\end{aligned}
```

for a sufficiently large absolute constant $`C`$.

To test $`x=v`$ for one row $`v`$, we want to count mismatches.
We have a clock for each address bit, but each clock measures phase
in its own unknown units. The [relative XOR](06-routing.md) lets us
align those units. The counter also has an unknown starting value.
Comparing it with itself before and after the count eliminates that
second uncertainty.

## 7.1. Aligning the clocks and testing equality

For $`p\ge2`$ let $`k=\lceil\log_2(p+1)\rceil`$, $`Q=2^k`$,
$`q=Q/2`$ and $`\zeta=\exp(2\pi i/Q)`$. We use the
[clock conventions of §5](05-clocks.md). Let $`d_0`$ bound the
T-depth of the relative XOR with either an ordinary or a signed
numerator, after removing all initialized inputs, in either direction.

### Measuring each mismatch in the same units

Give row $`v`$ its own $`p`$ signed clocks. Work first on a joint
eigenvector with arbitrary odd labels $`\beta_1,\ldots,\beta_p`$.
Write $`j`$ for a computational label of a separate ordinary counter
and $`m_i=x_i\oplus v_i`$ for the mismatch bits. For $`i\ge2`$
give clock $`i`$ the parent $`\lfloor i/2\rfloor`$. The tree has
height at most $`k`$ and degree at most three. Color the outgoing
edges differently at each vertex, avoiding its incoming color.
Three colors suffice.

In one parallel step for each color, XOR the edge ratios

```math
 r_i=\beta_{\lfloor i/2\rfloor}\beta_i^{-1}\bmod Q
```

into distinct arbitrary words. The calls within one color use disjoint
clock pairs and private work. Each clock returns before another color
uses it, even if the call changes it internally. Include XORs of
the mismatch bits and $`j`$ into further arbitrary fields using CNOT
and X gates. The joint displacement $`E`$ has T-depth at most
$`3d_0`$.

The product $`R_i`$ of ratios along the path from the root to $`i`$
telescopes to $`\beta_1\beta_i^{-1}\bmod Q`$, with $`R_1=1`$.
Define

```math
 g_i=j m_i R_i\bmod Q .
```

Each bit of each $`g_i`$ is a Boolean function of at most
$`h=k^2+k+1`$ displacement bits. Use its multilinear expansion over
$`\mathbb F_2`$. There are at most $`pk2^h`$ monomial occurrences
across all outputs. Apply [§4.2](04-lookup.md#42-four-visits-evaluate-a-polynomial-of-a-shift) to the displacement
$`E`$ with the direct indicators of [§5.1](05-clocks.md) on the
monomial inputs. Four visits to $`E`$ or its adjoint serve every
monomial. This computes a joint XOR $`U`$ of all the $`g_i`$ into
arbitrary targets without reading a displaced field as if its old
value had been zero. It costs

```math
 D_T(U)\le12d_0+O(\log^2(k+2))
```

and $`2^{O(k^2)}`$ additional volume beyond the visits to $`E`$.
The displacement proof applies in each clock sector since all
operations between its completed visits act off the clocks.

### Turning the XOR into a phase

First turn the joint XOR into addition. Write
$`g_i=\sum_{r=0}^{k-1}2^r g_{ir}`$. For each pair $`(i,r)`$
allocate an arbitrary $`k`$-bit addend and an independent helper
of $`k-r`$ bits. Use the [increment of §5.1](05-clocks.md#increment-from-a-predicate-xor)
on bits $`r,\ldots,k-1`$ of that addend. Direct the simultaneous
outputs of $`U`$ to the low bits of all helpers. One visit to $`U`$
and one to $`U^\dagger`$ suffice. The resulting operation $`J_{\rm inc}`$
adds $`2^r g_{ir}`$ to each addend modulo $`Q`$ and restores the helpers.

For each $`i`$, sum its $`k`$ addends into a private arbitrary
exponent word $`A_i`$ modulo $`Q`$. Use a balanced adder tree,
add the root, and reverse the tree. Call this simultaneous operation
$`L`$. The faster private adder of §5.1 costs $`O(\log^3(k+2))`$
depth per level. The chronological sequence

```math
 B\colon\qquad L^\dagger,\quad J_{\rm inc},\quad L,\quad J_{\rm inc}^\dagger
```

subtracts the old sum and adds the shifted sum. It leaves just
$`A_i\gets A_i+g_i\bmod Q`$ for every $`i`$ and restores all
addends. Thus $`D_T(B)\le48d_0+O(\log^4(k+2))`$.

Next let $`W`$ apply the signed power $`T_{\rm clk}^{A_i}`$ to
each clock in parallel. To implement the wrap sign on a position
$`z`$, extend it by an arbitrary high bit $`a`$. Apply Z there, add
$`A_i`$ to the extended word modulo $`Q`$, apply Z again to the
high bit, and reverse the addition. The XOR of the old and new high
bits is $`\lfloor(z+A_i)/q\rfloor\bmod2`$, independently of $`a`$.
Now add $`A_i\bmod q`$ to $`z`$ modulo $`q`$. This is the exact
signed power. The private adders for different clocks are disjoint.

Apply the sequence

```math
 V\colon\qquad W^\dagger,\quad B,\quad W,\quad B^\dagger .
```

Each signed power acts by a phase in the chosen clock sector. The old
exponent contributions cancel, and the last adjoint restores every
exponent. The net phase is

```math
 \zeta^{\sum_i\beta_i g_i}
   =\zeta^{\beta_1 j m},
 \qquad m=\sum_i m_i=|x\oplus v|.
```

Every mismatch contributes the same multiple $`\beta_1`$.
The phase operation costs $`96d_0+O(\log^4(k+2))`$ T-depth.

### Comparing the counter to itself

Change the analysis basis of the counter to its ordinary Fourier
basis. The negative exponent in $`|\chi_c\rangle`$ means that the
positive phase just computed acts by

```math
 V\colon\quad |\chi_c\rangle\longmapsto
 |\chi_{c-\beta_1m}\rangle .
```

Let $`R`$ be the relative XOR of the ordinary counter label divided
by the signed root label into an arbitrary $`k`$-bit word $`z`$.
In chronological order use

```math
 R,\quad V,\quad R^\dagger,\quad V^\dagger .
```

This restores the counter and all signed clocks, XORing into $`z`$ the
displacement

```math
\begin{aligned}
F&=u\oplus((u-m)\bmod Q),\\
u&=c\beta_1^{-1}\bmod Q .
\end{aligned}
```

Its T-depth is at most $`194d_0+O(\log^4(k+2))`$. The displacement
itself can depend on the clock labels. For example, at $`Q=8`$ and
$`m=1`$ it is seven for $`u=0`$ and one for $`u=1`$. The test for
a **zero** displacement gives the same answer for all labels, since
$`0\le m\le p\lt Q`$.

Apply the [four-corner identity of §4.1](04-lookup.md#41-four-evaluations-cancel-the-unknown-banks) to two
arbitrary $`Q`$-bit banks with shifts $`e_z`$ and $`e_{z\oplus F}`$.
Use the ordinary binary inner product. The first shift is a direct
indicator. Conjugate the second indicator by the displacement and
its actual inverse. Four displacement visits over the corners suffice,
and the only output toggle is

```math
 e_z\cdot e_{z\oplus F}=[F=0]=[m=0]=[x=v] .
```

The word $`z`$, both banks, all clocks and all other work return.
Since the final action is identical on every joint clock eigenvector,
it holds on arbitrary entangled inputs with literal phase one.
This completes a row in at most $`776d_0+O(\log^4(k+2))`$ T layers.

### Running every row together

Give the $`2^p`$ rows distinct targets, counters, clocks and private
work. Only the address $`x`$ is shared. Its bits occur solely as CNOT
controls when XORing the mismatches into fields of $`E`$ or reversing
that step. The corresponding individual Clifford gates are counted
and may be serialized within their interlayers. All T targets in a
given layer are disjoint across rows. The result is the full indicator
with the same depth bound as one row. We call it the *raw indicator*
until we reduce its volume in §7.3.

## 7.2. Direct and recursive depth bounds

**Direct construction.** The [ternary scheme](06-routing.md#62-direct-ternary-routing)
with $`s=\lceil\sqrt k\rceil`$ gives
$`d_0=O(\sqrt k\log^4(k+2))`$. The path polynomials and their
private banks cost $`2^{O(k^2)}`$ volume per row, which also covers
the $`O(p)`$ clock calls of volume $`2^{O(k)}`$ apiece. Thus the raw
indicator already satisfies

```math
\begin{aligned}
D_T&=O(\sqrt k\log^4(k+2))=o(\log p),\\
\text{volume}&\le 2^{p+O(k^2)}.
\end{aligned}
```

**Recursive construction.** Use [shifted routing](06-routing.md#63-shifted-routing)
with

```math
\begin{aligned}
u(k)&=\sqrt{\log_2(k+2)},\\
s&=\max\{1,\lfloor k2^{-\lceil u(k)\rceil}\rfloor\}.
\end{aligned}
```

For either kind of relative XOR, the [window procedure](05-clocks.md)
uses $`K=O(s)`$ clean bits, $`w=O(k)`$ payload bits including the
copy word, and $`2^{O(k)}`$ volume. Its T-depth is
$`O((1+k/s)\log^4(k+2))`$. **Remove the initialized inputs once
around the complete procedure.** Only the five tables in each
unpacking operation in §6.3 and their adjoints use smaller raw
indicators. The windows themselves use the direct tables of §5.1.

Count $`K`$ and $`w`$ for both procedures before generating any
recursive calls. Take the larger bound $`a_*(p)`$ on their table
input and output lengths. For large $`k`$, $`\log k=o(s)`$, so

```math
\begin{aligned}
a_*(p)&=\max_{\rm types} (K+w)2^{5K+1}\\
&\le 2^{O(s+\log(k+2))}=p^{o(1)} .
\end{aligned}
```

For $`p=0,1`$ use the direct Clifford indicator. For $`p\ge2`$ use
the direct indicator of §5.1 whenever $`a_*(p)\gt p/4`$. This rule
forces strict descent on all recursive calls and affects only finitely
many input sizes. The window choice is computable by comparing integer
powers $`2^{j^2}`$ with $`k+2`$. All searches and table constructions
are finite.

Let $`D(p)`$ and $`V_0(p)`$ bound, respectively, the depth and
volume of a raw indicator or its actual inverse. For sufficiently large
$`p`$, absolute constants $`A,B`$ give

```math
\begin{aligned}
&D(p)\le A\bigl((1+k/s)\log^4(k+2)\\
&\qquad{}+\max_{j\le a_*}D(j)\bigr),\\
&V_0(p)\le 2^{p+B(k^2+a_*+1)}\\
&\qquad{}\times \left(1+\max_{j\le a_*}V_0(j)\right).
\end{aligned}
```

The coefficient on the recursive depth includes the factors
$`776`$ from §7.1 and $`80`$ from §6.3. Neither depends on the
number of slots or windows. The volume bound counts all $`2^p`$
rows. Within a row it covers $`2^{O(k^2)}`$ for path arithmetic,
$`2^{O(k)}`$ for all parallel slots and clock pairs apart from the
recursive operations, and $`2^{O(a_*+1)}`$ for the coordinate
changes, indicator banks and dense Clifford shears. It also charges
the private work of every concurrent child call.

For a child of arity $`j\le a_*`$, set
$`k'=\lceil\log_2(j+1)\rceil`$. The arity estimate gives
$`k'=O(k2^{-u(k)})`$, hence

```math
\begin{aligned}
u(k')^2&\le u(k)^2-u(k)+O(1),\\
u(k')&\le u(k)-1/4
\end{aligned}
```

for large enough $`k`$, by comparison with $`(u(k)-1/4)^2`$.
There are at most $`O(u(k)+1)`$ levels on any path. The local
depth at each is bounded by $`2^{O(u(k))}`$, since
$`k/s=O(2^{u(k)})`$ and $`\log^4(k+2)=u(k)^8`$.
Unrolling the depth recurrence contributes a further factor at most
$`(1+A)^{O(u(k)+1)}`$. This proves $`D(p)=O(d(p))`$.

For the volume, use strong induction with $`V_0(j)\le C_1 2^{2j}`$
and $`C_1\ge1`$. The recurrence yields

```math
 V_0(p)\le C_1 2^{p+B(k^2+a_*+1)+1+2a_*}
          \le C_1 2^{2p}
```

eventually, because $`k^2+a_*=o(p)`$. A single constant $`C_1`$
covers all remaining input sizes. This bound also holds for the
direct construction above.

## 7.3. Normalizing the indicator with three blocks

The raw volume bound is quadratic in the number of output bits.
To recover a linear bound, split the address into three consecutive
nonempty blocks of nearly equal length, with direct circuits for
$`p\lt3`$. We do this **once**, after completing the raw recursion.

Start from one arbitrary root bit. At each level reserve one arbitrary
bit for every prefix ending at that level. For the current block
$`x^{(i)}`$ of length $`b_i`$, let $`z_a`$ be a parent bit indexed by
prefix $`a`$, and let $`Y_{a,v}`$ denote the child indexed by that
prefix and a block value $`v`$. Use one common arbitrary bank $`Z`$
of $`2^{b_i}`$ bits. Let $`E_i`$ be the raw indicator on this block
into $`Z`$. Let $`B_i`$ simultaneously perform

```math
 Y_{a,v}\gets Y_{a,v}\oplus z_a Z_v .
```

Each child has a distinct target. The [cubic phase implementation](05-clocks.md#cubic-phases-and-shared-controls)
uses one private phase bit per child and constant T-depth even though
both sets of controls are shared. Run

```math
 B_i,\quad E_i,\quad B_i,\quad E_i^\dagger .
```

The two additions to a child differ by $`z_a[v=x^{(i)}]`$.
The old bank returns. A single indicator and its inverse serve the
entire level, irrespective of the number of parents.

Let $`F`$ apply the three levels from root to leaves. At fixed address
each level adds a linear function of its parents to its children.
It follows that the conjugated flip $`F X_{\rm root}F^\dagger`$
flips the root and exactly the selected prefix bit at each level.
Indeed the difference of the two inputs to $`F`$ starts at the root
alone and propagates to one child per level. XOR the leaves into
the external output bank before and after this conjugated flip, then
undo the flip. Every internal register returns and the external bank
changes by $`e_x`$ alone.

There are four traversals of $`F`$ or its inverse, hence eight raw
indicator visits per block. The total number of children over the
three levels is less than $`2^{p+1}`$. In each volume measure the
complete cost is therefore

```math
 O\!\left(2^p+2^{2\lceil p/3\rceil}\right)=O(2^p).
```

The three blocks contribute only a constant multiple of $`d(p)`$
to T-depth since this bound is nondecreasing. This proves the
indicator lemma with exact return on every input. Applied to the two address halves in [§4.3](04-lookup.md#43-from-two-indicators-to-one-arbitrary-truth-table),
it supplies the indicators for Boolean lookup. The remaining
elementary gate count is addressed in [§8](08-counts.md).

[Next · Simultaneously optimal gate counts](08-counts.md)
