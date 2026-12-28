# 16. Initialization at fixed accuracy

Fix the error at $`1/64`$ and let the number of outputs grow. A product
of CCZ states tests how many helpers must start at zero to finish in one
T layer. A general cubic phase tests how many T layers can replace
initialization. We prove [Theorems 7 and 8](02-results.md#28-initialization-at-fixed-accuracy)
using trace distance for the lower bounds. The constructions are exact.

For cubic phases, [§16.2](#162-parity-lists-for-cubic-phases) gives all
three schedules. Sections 16.3–16.6 give the sharper count for operator
return and convert any clean layer with exact zero return. To see why
the same physical input can cost either three or four layers, compare
[discarding the helpers](#167-two-layers-with-mixed-helpers) with
[testing their correlations](#168-three-layers-with-a-reference).
The [last test](#1611-complementary-bases) uses only product inputs.

## 16.1. One initialized qubit per CCZ state

Let $`|C\rangle=\mathrm{CCZ}|+\rangle^{\otimes3}`$ and
$`\omega=e^{i\pi/4}`$. Starting from three plus states, use

```math
\begin{aligned}
4xyz-2xy={}&z-(x\oplus z)\\
&-(y\oplus z)+(x\oplus y\oplus z).
\end{aligned}
```

The first three parities form a basis and their XOR is the fourth. With
one zero helper, compute all four by CNOTs, apply T, inverse T, inverse T
and T in parallel, then undo the computation. Without the helper apply
the first three phases in one layer, compute the fourth parity in place,
phase it in a second layer and undo the linear maps.

The resulting phase is $`i^{-xy}(-1)^{xyz}`$. Conditional on $`x,y`$,
applying H to the last wire gives the bit $`xy`$. An S on that wire
cancels $`i^{-xy}`$, then H restores the desired phase state. Running
$`m`$ copies in parallel costs $`4m`$ T gates and $`O(m)`$ elementary
gates in all. Compare the [four-T Toffoli construction](../REFERENCES.md#phase-polynomials-and-scheduling). Here one input state is prescribed for each block.

**One layer forces each block to be exact.** Allow $`a`$ initialized
helpers and $`b`$ maximally mixed borrowed wires. Discard all helpers at
the output. Purify the mixed inputs with Bell pairs on an untouched
reference. For a one-layer circuit $`C_2 D C_1`$, the state $`|s\rangle`$
just before $`D`$ is a pure stabilizer state. Pull an output Pauli back
through $`C_2`$ to $`P`$. The operator $`Q=D^\dagger P D`$ is a
Hermitian Clifford, so

```math
\langle s|Q|s\rangle
\in\{0\}\cup\{\pm2^{-j/2}:j\ge0\}.
```

Indeed, expanding two stabilizer projectors in Paulis and taking the
trace gives squared overlap zero if a common label has opposite signs.
Otherwise it gives $`2^{-j}`$ for intersection codimension $`j`$ in
either stabilizer label space.

The amplitudes of $`|C\rangle`$ have a single minus sign at $`111`$.
A nonzero binary shift changes exactly two signs, giving X expectation
$`1/2`$. Weighting the sign products by a nonconstant binary character
gives zero or $`\pm1/2`$ up to the Pauli phase. Nonidentity Z strings
average to zero. Thus every nonzero nonidentity Pauli expectation is
$`\pm1/2`$, isolated in the displayed set by
$`1/2-1/\sqrt8\gt1/32`$. Trace distance at most $`1/64`$ changes each
expectation by at most $`1/32`$. Every term with nonzero coefficient in
the target block projector therefore has its exact expectation. The
projector has expectation one. Each block is pure, so the entire data
register factors as $`|C\rangle^{\otimes m}`$. This argument even works
with separate block errors strictly below $`(1-1/\sqrt2)/4`$.

**Surviving constraints.** Write $`t`$ for the number of active sites
of $`D`$. Let $`W\subseteq\mathbb F_2^t`$ be the X masks on these sites
of all stabilizers of $`|s\rangle`$. Set $`r=\dim W`$ and $`k=t-r`$.
For $`v\in W^\perp`$ under the dot product, the physical Z string
$`Z^v`$ commutes with the entire pure stabilizer and hence stabilizes
$`|s\rangle`$ up to sign. These $`k`$ independent constraints pass
through $`D`$ and become physical Paulis under $`C_2`$. Since the data
factor has no nontrivial Pauli stabilizer, they act only on the helpers.
Before discarding helpers the physical rank is $`2^b`$ by unitarity.
The helper support dimension is at most $`2^{a+b-k}`$, so $`k\le a`$.

**A rank bound.** Take the output observable $`X^u`$ for
$`u\in\mathbb F_2^{3m}`$. Its pullback $`P`$ has active X mask
$`w=w(u)\in W`$ by commutation with the surviving constraints. The
expectation is $`2^{-j(u)}`$, where $`j(u)`$ counts nonzero triples in
$`u`$. The linear map $`u\mapsto w`$ is injective. If $`w=0`$,
$`P`$ commutes with $`D`$ and the expectation belongs to
$`\{0,\pm1\}`$, forcing $`u=0`$.

Take a basis matrix $`M`$ with column space $`W`$. On Pauli labels,
conjugation by $`Q`$ adds the active Z mask $`w\odot v`$ to a Pauli
with active X mask $`v`$, where $`\odot`$ is componentwise product.
This follows from $`T^\dagger X T=(X-Y)/\sqrt2`$ and the same label
action for the opposite sign. A stabilizer label with $`v=Mx`$
therefore stays in the stabilizer space exactly when
$`w\odot v\in W^\perp`$. Equivalently, $`M^\top\mathrm{diag}(w)Mx=0`$.
Since every $`v\in W`$ occurs, the codimension in the nonzero overlap
formula above is

```math
\mathrm{rank}_{\mathbb F_2}
(M^\top\mathrm{diag}(w)M)
=2j(u)\le2m.
```

Choose pivot rows and a basis making those rows the identity.
The pivot coordinates determine $`w`$, so $`3m`$ of them are
independent functions of $`u`$. Set all these to one. The pivot rows
contribute rank at least $`3m`$ and the other $`k`$ rows can lower it
by at most $`k`$. Hence $`m\le k\le a`$ and $`t=r+k\ge4m`$.
The bound on $`t`$ also rules out an empty layer, proving Theorem 7.

## 16.2. Parity lists for cubic phases

For a homogeneous binary cubic $`f`$, prepare

```math
|f\rangle=2^{-n/2}\sum_{x\in\mathbb F_2^n}
(-1)^{f(x)}|x\rangle .
```

A [signed parity list](../REFERENCES.md#phase-polynomials-and-scheduling) of length $`t`$ represents the exponent
$`4f`$ of $`\omega`$ if, modulo eight,

```math
\begin{aligned}
4f(x)&=C(x)+\sum_{j=1}^t\epsilon_j\ell_j(x),\\
C(x)&=c+2\sum_i a_i x_i
      +4\sum_{i\lt j} b_{ij}x_i x_j .
\end{aligned}
```

Here $`\ell_j`$ are binary linear forms evaluated as bits,
$`\epsilon_j=\pm1`$ and $`C`$ is a diagonal Clifford exponent up to a
constant. Set $`\tau(f)`$ equal to the minimum such $`t`$. Evaluating
at zero gives $`c=0`$ modulo eight. The correction uses S and CZ gates.
Even CZ requires no Hadamard since $`4xy=2x+2y-2(x\oplus y)`$.

Group the cubic monomials by their first two indices, obtaining at most
$`\binom n2`$ products of two bits and a linear parity. The integer identity

```math
\begin{aligned}
4uvw={}&u+v+w+(u\oplus v\oplus w)\\
&-(u\oplus v)-(v\oplus w)-(w\oplus u)
\end{aligned}
```

gives $`\tau(f)\le7\binom n2`$. Apply H to each output. With $`t`$
initialized helpers, [parallel parity phases](../REFERENCES.md#circuit-ingredients)
suffice in one layer. Compute each parity on its own zero wire, apply
the signed phases and reverse the CNOTs.

**Three mixed layers or four borrowed layers.** Give each parity
$`\ell`$ its own $`r`$ work bits $`z`$. For a positive phase use

```math
-\sum_{0\ne h\in\mathbb F_2^r}(\ell\oplus h\cdot z)
\equiv \ell-2^{r-1}[z\ne 0]\pmod 8,\qquad r=3,4.
```

At zero the sum with its minus sign is $`-(2^r-1)\ell`$. Otherwise
exactly $`2^{r-1}`$ masks have dot product one. Negating the formula
for a negative phase leaves the same work phase in both cases.

For $`r=3`$ these are the seven columns $`(h,1)`$ of
[Campbell and Howard, Eq. (112)](../REFERENCES.md#phase-polynomials-and-scheduling).
The work operation is

```math
R=2|000\rangle\langle000|-I=-X^{\otimes3}\mathrm{CCZ}\,X^{\otimes3}.
```

It fixes the maximally mixed state. The full circuit thus returns
the entire mixed register in product with the output. But
$`\operatorname{Tr}R/8=-3/4`$,
so on halves of Bell pairs the probability of recovering the original
pairs is only $`(9/16)^t`$. For $`r=4`$ the work phase vanishes modulo
eight, giving operator return on all inputs.

In decimal mask notation use one layer per group in the indicated row.

```math
\begin{aligned}
r=3:\quad &(1,2,4),\ (3,5,7),\ (6),\\
r=4:\quad &(1,2,4,8),\ (3,6,12,11),\ (5,10,7,14),\ (15,13,9).
\end{aligned}
```

Each group is independent. Complete it to a basis on its work bits,
compute that basis, XOR $`\ell`$ into the selected coordinates, phase
them and undo the linear map. Private work registers allow all terms
to run in parallel even for dependent data parities. This costs $`3t`$
mixed wires and $`7t`$ phase gates, or $`4t`$ borrowed wires and $`15t`$
phase gates. All three schedules use exactly $`n`$ Hadamards.

For $`t=O(n^2)`$, each pass adding parities is a
[rectangular CNOT map](08-counts.md#81-a-rectangular-cnot-construction)
with $`n`$ inputs and $`O(n^2)`$ targets of arbitrary initial value.
A constant number of passes, basis changes and the diagonal correction
cost $`O(n^3/\log n)`$ elementary gates altogether.

## 16.3. Three layers with exact return

**Counting lemma.** Over all $`b`$ together, circuits of T-depth at most
three satisfying $`V=U\otimes I_b`$ give at most $`2^{O(n^2)}`$ output
rays $`U|0^n\rangle`$. There is no gate-count cap.

We first isolate a commuting product of rotations. Work in the binary
Pauli label space $`E=\mathbb F_2^{2(n+b)}`$ with symplectic pairing
$`[x,y]`$ equal to one for anticommuting Paulis. Write $`P_x`$ for a
Hermitian Pauli with label $`x`$ and $`\mathcal P`$ for the
$`2b`$-dimensional borrowed label space. Up to a global phase, move
all Cliffords to the left to write

```math
V=C R_3 R_2 R_1.
```

Each $`R_i`$ is a product of rotations $`\exp(\pm i\pi P_x/8)`$ about
independent commuting axes, since its native gates occupied distinct
sites. Denote the three axis sets by $`A,B,D`$ in time order, allowing
empty lists. For $`p\in\mathcal P`$ let $`p'`$ label
$`C^\dagger P_p C`$. Full operator return gives

```math
\begin{aligned}
Q_1&=R_1 P_p R_1^\dagger,\\
Q_3&=R_3^\dagger C^\dagger P_p C R_3,\\
R_2 Q_1 R_2^\dagger&=Q_3 .
\end{aligned}
```

Both $`Q_i`$ are Cliffords. Conjugating the Pauli picks up a quarter
turn about each anticommuting axis. These turns act on labels by
commuting transvections, giving

```math
\begin{aligned}
F_1(p)v&=v+\sum_{a\in A}[p,a][v,a]a,\\
F_3(p)v&=v+\sum_{d\in D}[p',d][v,d]d.
\end{aligned}
```

**Which axes can move?** If two single layers $`L,L'`$ have Clifford
quotient $`K=L(L')^\dagger`$, their unsigned axis sets coincide.
Indeed, compare the Pauli expansions of $`L^\dagger P L`$ and
$`(L')^\dagger K^\dagger P K L'`$. Each support is an affine space
directed by the span of the axes anticommuting with the corresponding
probe. All subset products have nonzero coefficients and independence
makes them distinct. Every anticommuting subset occurs as the probe
varies, by nondegeneracy of the pairing. The one-dimensional directions
thus recover the individual axes.

Apply this to $`R_2`$ and $`Q_{1} R_{2} Q_{1}^\dagger`$. Their quotient is
$`Q_3 Q_1^\dagger`$, so $`F_1(p)`$ permutes $`B`$. Pairing the two
rotations on each axis leaves either identity or a Clifford quarter
turn. Consequently $`\mathrm{im}(F_3(p)-F_1(p))`$ lies in
$`\mathrm{span}\,B`$ and $`F_3(p)`$ induces the same permutation
on $`B`$.

**Removing at most $`2n`$ axes per outer layer.** Group $`a\in A`$ by
the functional $`p\mapsto[p,a]`$ on $`\mathcal P`$. Set aside the zero
class and all classes of size at least two. The zero class together with
differences from one representative in each nonzero class gives
independent commuting data Paulis, at most $`n`$ in total. A class of
size $`j\ge2`$ contributes $`j-1\ge j/2`$ differences. Thus at most
$`2n`$ axes were set aside. Apply the same rule to $`D`$ with
$`p\mapsto[p',d]`$, conjugating by $`C`$ to count data Paulis.

Fix $`b_0\in B`$. The map $`p\mapsto(F_1(p)-I)b_0`$ is linear with
image in $`\{b_0+b':b'\in B\}`$. Its rank is at most one since the sum
of two distinct nonzero possibilities is excluded by independence.
In the basis $`A`$ its nonzero coordinate functions are therefore
identical. If any are nonzero, take a probe where this common functional is one. Then the sum of
the affected axes equals $`b_0+b'`$ and hence commutes with $`b_0`$.
Each affected axis anticommutes with $`b_0`$, so their number is even.
No retained singleton can anticommute with $`b_0`$. The same argument
applies to $`D`$.

For fixed $`p`$, the image of $`F_3(p)-I`$ is exactly the span of the axes
$`d`$ with $`[p',d]=1`$ by independence and nondegeneracy. This image
lies in $`\mathrm{span}(A\cup B)`$ by the quotient calculation.
Each retained last axis belongs to such an image for some $`p`$,
so it commutes with every retained first axis. We have reduced to

```math
V=C E_3 R E_1,
```

where $`E_1,E_3`$ are the exceptional products and $`R`$ consists of
three mutually commuting lists, independent within each list.

## 16.4. Counting the commuting phases

**A tensor on a small quotient.** Let $`P_0\subseteq\mathcal P`$
consist of the probes $`p`$ commuting with the axes of $`E_1`$ for
which $`p'`$ commutes with the axes of $`E_3`$. Its codimension $`d`$
in $`E`$ is at most $`2n+4n=6n`$. For such probes,
$`R P_p R^\dagger=C^\dagger P_p C`$ is Pauli. Define the binary
trilinear form, counting axes with multiplicity,

```math
\mathcal T(x,y,z)=
\sum_{v\in R}[x,v][y,v][z,v].
```

For any $`x`$, the Clifford $`R P_x R^\dagger`$ changes the label
$`y`$ by $`\sum_{v\in R}[x,v][y,v]v`$, by the same transvection
formula. Pairing the change with $`z`$ gives $`\mathcal T(x,y,z)`$.
Thus the form vanishes whenever any argument belongs to $`P_0`$.

On $`E/P_0`$ choose three linear sections $`s_i`$, one for each
list. Within list $`i`$, take a maximal subset of functionals
$`[\,\cdot\,,v]`$ independent on $`P_0`$. At most $`d`$ are omitted
since the entire list is independent on $`E`$. The selected functionals
are jointly onto on $`P_0`$, so adjust a linear lift by values in
$`P_0`$ to make all of them vanish on $`s_i`$. Evaluate
$`\mathcal T(s_1 x,s_2 y,s_3 z)`$. This represents the quotient form
and annuls each selected term in its own slot. Hence the tensor has
ordinary rank at most $`3d`$ over $`\mathbb F_2`$.

**Recovering commuting rotations.** Identify labels and linear forms
by the symplectic pairing. Every two-slot contraction lies in

```math
L=\mathrm{span}(R)\cap P_0^\perp
```

by the sum formula and vanishing on $`P_0`$. Thus
$`\mathcal T\in L^{\otimes3}`$, where $`L`$ consists of commuting
labels and has dimension at most $`d`$. Apply the same linear
projection onto $`L`$ to all three tensor factors. It fixes the tensor
and preserves the bound on ordinary rank. Applied to the original
sum of cubes, it also gives a sum of cubes in $`L`$. Store at most
$`3d`$ triples of linear factors in a basis of $`L`$. From this
description one can recover a sum of cubes by exhaustive search in
a fixed order. Its length need not be small.

Realize these cubes by rotations $`R_*`$ about products of the commuting
basis Paulis. In $`R R_*^\dagger`$ the tensors cancel over
$`\mathbb F_2`$ and all axes commute. By the contraction formula, each
Pauli conjugated by this product becomes a Clifford with trivial label
action. Such a Clifford is Pauli up to phase since its generator signs
can be matched by a Pauli. Thus $`R R_*^\dagger`$ is itself Clifford.
Move it left, conjugating $`E_3`$ as needed, to obtain
$`V=C' E'_3 R_* E_1`$.

**A record independent of borrowed width.** Use the method of
[§13.1](13-lower-bounds.md#131-counting-at-every-width) on a list of
at most $`12n`$ Hermitian Paulis. Include the ordered axes of
$`E_1,E'_3`$ with their rotation signs, the basis of $`L`$, and the
inverse images under $`C'`$ of the $`2n`$ output Pauli generators.
On zero data and maximally mixed borrowed input, the kernel of
§13.1 selects exactly the data Z strings times borrowed identity
up to phase. Its basis, phases and commutation bits recover all
product expectations. Expand the rotations, including the recovered
$`R_*`$, to obtain every data Pauli expectation and hence the output
ray by exact return. The tensor takes at most $`9d^2`$ bits,
the commutations and selection basis at most $`216n^2`$ more, and
signs, phases and dimensions $`O(n)`$ bits. This proves the counting
lemma.

## 16.5. Packing the cubic targets

Distinct cubics differ by a nonzero cubic $`g`$. Fix all variables
outside a chosen monomial of degree three. The truth table on every
resulting eight-point slice has odd weight, hence both zeros and ones. Thus $`g`$ has relative weight between $`1/8`$ and $`7/8`$.
The two target vectors have absolute overlap at most $`3/4`$ and trace
distance at least $`\sqrt7/4`$. A ball of radius $`1/64`$ around any
output contains at most one target.

There are $`2^{\binom n3}`$ targets. The counting lemma bounds the
number covered at borrowed depth three by $`2^{O(n^2)}`$. At depth
zero even initialized helpers give only a stabilizer marginal, specified
by at most $`n`$ commuting signed data generators, again $`O(n^2)`$
bits. Together with §16.2 this proves the one-versus-four separation
under operator return
outside a fraction $`2^{-\binom n3+O(n^2)}`$, as claimed in Theorem 8.

Two consequences also allow a mixture of helper types.

* **Initialized width at depth three.** Under
  $`V=U_{n+a}\otimes I_b`$, apply the counting lemma on $`n+a`$ wires
  and discard the $`a`$ initialized helpers. There are at most
  $`2^{O((n+a)^2)}`$ outputs. Padding with idle zeros up to
  $`n+a\le c n^{3/2}`$ for small enough fixed $`c`$ leaves a covered
  fraction $`2^{-\Omega(n^3)}`$. Thus almost every cubic needs
  $`\Omega(n^{3/2})`$ initialized helpers to finish within three layers,
  even with unlimited borrowing.
* **Elementary size.** By [§13.1](13-lower-bounds.md#131-counting-at-every-width),
  a word of $`s`$ elementary gates takes $`O((s+1)\log(n+s+2))`$ bits
  including helper types. For sufficiently small fixed $`c\gt0`$,
  words of length at most $`cn^3/\log n`$ cover a fraction
  $`2^{-\Omega(n^3)}`$. All three constructions in §16.2 therefore attain
  optimal total gate order for typical cubics. This does not establish
  optimal T-count at depth four.

## 16.6. The cost of one clean layer

**Conversion.** Suppose a circuit with initialized helpers only and
one native layer of $`t`$ phase gates prepares
$`|\psi\rangle|0^a\rangle`$ exactly. We can prepare $`|\psi\rangle`$
with three layers, $`3t`$ maximally mixed wires and $`7t`$ phase gates,
returning their joint mixed state in product with the output. For
operator return use four layers, $`4t`$ borrowed wires and $`15t`$ phase
gates. The cubic lower bounds show both replacement depths are sharp.

Immediately before the layer the stabilizer state has uniform magnitudes
on an affine space $`x_0+M\mathbb F_2^r`$. Pure Z stabilizers constrain
the support to a coset and the remaining independent stabilizers
translate between all its points. Each translation relates amplitudes
by a power of $`i`$ times a binary character. Following basis translations
in fixed order gives a linear exponent of $`i`$ plus twice a quadratic
one, a diagonal Clifford in the affine coordinates.

Decode those coordinates after the layer and absorb the diagonal Clifford
into the final Clifford. Each active wire held an affine bit. Complementing
one reverses the sign of the parity phase and adds a constant. Up to a
global phase the input to the final Clifford is therefore a zero register
and the state

```math
2^{-r/2}\sum_{x\in\mathbb F_2^r}
\omega^{\sum_{j=1}^t\epsilon_j\ell_j(x)}|x\rangle .
```

Full support makes the map from Pauli stabilizers to X masks injective.
If their dimension is $`d`$, make their shifts the first $`d`$ basis
directions by a linear change of coordinates. The Z parts restricted to
these coordinates form a symmetric matrix by commutation. S gates on
the diagonal and CZ gates on pairs remove these Z parts. Further CZ
gates remove couplings to the remaining coordinates and Z gates correct
the signs. This factors off $`|+\rangle^{\otimes d}`$. Setting these
variables to zero gives the residual phase list up to a diagonal
Clifford. The remaining $`h=r-d`$ qubits have no nontrivial Pauli
stabilizer.

The final Clifford transports all spectator stabilizers onto the full
stabilizer of $`|\psi\rangle|0^a\rangle`$. Its rank is $`n+a-h`$,
at least $`a`$ by exact helper return, so $`h\le n`$. A data Clifford
decodes the data stabilizers to $`n-h`$ zero wires. The induced map on
the remaining $`h`$ qubits is Clifford since it takes logical Paulis
to logical Paulis. Hence we need only the restricted parity list
followed by a Clifford on the data. Apply either schedule of §16.2
to these parities.

To retain the vector phase, compare any nonzero entry of the decoded
Clifford on zero spectators with its logical Clifford representative.
Both have eighth-root phases. Indeed, in a stabilizer column the
relative phases are fourth roots and the nonzero magnitudes are equal,
so an H gate can introduce only another eighth root as phase. S and
CNOT preserve this property. Correct any remaining scalar using
$`(HS)^3=\omega I`$ on one data wire.

**Initialized width at depth one.** The conversion describes the
prepared ray by $`h\le n`$, at most $`t`$ signed parities on these
variables and a data Clifford. Padding with zero parities and specifying
the Clifford by its generator images takes at most
$`(n+2)t+O(n^2)`$ bits. For every fixed $`0\lt\gamma\lt1/6`$, packing
therefore forces $`t\gt\gamma n^2`$ and $`a\gt\gamma n^2-n`$ for
a fraction $`1-2^{-\Omega(n^3)}`$ of cubics at depth one. This applies
to approximate preparation at error $`1/64`$ with exact clean return,
by applying the conversion to the actual prepared vector. In particular
$`\tau(f)\gt\gamma n^2`$ for these cubics by §16.2.

Extra borrowed wires under $`V=U_{n+a}\otimes I_b`$ give no advantage
here. In $`V=C R_1`$ every borrowed Pauli must stay Pauli through
$`R_1`$. The independent-axis expansion in §16.3 forces every axis to
commute with all borrowed Paulis, so the rotations act on the first
$`n+a`$ wires alone. A Clifford carries independent commuting axes to
distinct single-site Z operators, recovering a native layer on those
wires. The residual Clifford factors through the same wires up to phase.

## 16.7. Two layers with mixed helpers

**Counting lemma.** Start with $`n`$ zeros and $`b`$ helpers jointly
in $`I/2^b`$. Discard the helpers after at most two T layers. Over
all $`b`$ together the number of distinct data states $`\rho`$ with
$`\lambda_{\max}(\rho)\ge63/64`$ is at most $`2^{O(n^2)}`$. There
is no gate-count cap.

**Comparing the projectors.** Write $`V=C R_B R_A`$ as in §16.3,
with independent commuting axes within each list. Put $`r=2^b`$.
The input is $`\Pi/r`$ for a stabilizer projector of rank $`r`$
with signed stabilizer labels $`S`$ of dimension $`n`$. Take a
top eigenvector $`|\psi\rangle`$ of $`\rho`$. The test

```math
\Psi=C^\dagger(|\psi\rangle\langle\psi|\otimes I)C
```

has the same rank as $`\Pi`$ and Pauli support contained in the
$`2n`$-dimensional space $`Q`$ of pulled-back data labels. In the Hilbert–Schmidt orthonormal
Pauli basis let $`\alpha,\xi`$ be the coefficients of

```math
R_A\Pi R_A^\dagger/\sqrt r,\qquad R_B^\dagger\Psi R_B/\sqrt r.
```

These unit vectors have inner product at least $`63/64`$, hence
$`\|\alpha-\xi\|_2^2\le1/32`$.

Put $`M=\mathrm{span}\,A`$, $`L=S\cap M`$ and $`\ell=\dim L`$.
On the code fixed by the signed constraints in $`L`$, Pauli labels
belong to $`F=L^\perp/L`$. Equivalently map the constraints to zero
wires by a Clifford and omit those wires. Write bars for the quotient.
For $`s\in S/L`$ conjugate its signed Pauli by $`R_A`$ on this code.
By §16.3 the resulting Clifford $`Q_s^A`$ acts on labels by
$`I+A_s`$, where

```math
A_s(p)=\sum_{a\in A}[s,\bar a][p,\bar a]\bar a,\qquad
H_s=\{v\in M:\bar v\in\mathrm{im}\, A_s\}.
```

Its Pauli coefficients have constant magnitude on a translate of
$`\mathrm{im}\,A_s`$ and vanish elsewhere. Indeed, commuting a Pauli
$`P_u`$ through this Clifford preserves coefficient magnitudes under
translation by $`A_s u`$. For $`u\in\ker A_s`$ it fixes the pairing
of every supported label with $`u`$, so differences lie in
$`(\ker A_s)^\perp=\mathrm{im}\,A_s`$ by self-adjointness.

In the full stabilizer sum each coset $`s+L`$ contributes a signed
Pauli times the $`L`$ projector with the same prefactor. Conjugation
preserves these equal norms. Lifting through the projector spreads
each supported label uniformly over its $`L`$ coset. Different
contributions lie in disjoint translates $`s+M`$. Thus sampling
$`p`$ with weights $`|\alpha_p|^2`$ chooses $`s`$ uniformly and
then a uniform point on a translate of $`H_s`$. With
$`d_s=\dim H_s`$, on this translate

```math
|\alpha_p|=2^{-(n-\ell+d_s)/2},\qquad
|\xi_p|\le 2^{2n-|B_p|/2},\qquad
B_p=\{z\in B:[p,z]=1\}.
```

For the second bound each $`q\in Q`$ starts with coefficient of
magnitude at most one. Its expansion on $`q+\mathrm{span}\,B_q`$
has the factor $`2^{-|B_q|/2}`$ by independence. Throughout that
translate $`B_p=B_q`$.

**Exceptional axes.** Call a sampled point good if

```math
|\xi_p|\ge|\alpha_p|/2,\qquad
\dim(H_s\cap\mathrm{span}\,B_p)\ge d_s-2n-6 .
```

Failure of the first test costs at most $`4/32`$ in probability.
A point passing it is covered by some $`q`$ above. For each $`q`$
failing the intersection bound, its translate covers at most
$`2^{-2n-6}`$ of the support for fixed $`s`$. Summing over $`q`$
costs at most $`1/64`$, giving total bad weight at most $`9/64`$.

At good points $`|B_p|\le d_s+5n+2`$. For two such points on the
same support the two spans intersect inside $`H_s`$ in dimension
at least $`d_s-4n-12`$. Since $`B`$ is independent the symmetric
difference has size at most $`K=18n+28`$. At least $`37/64`$ of
the cosets have bad fraction at most $`1/3`$. For each such coset
every element of $`H_s`$ is a difference of good points, hence
anticommutes with at most $`K`$ axes of $`B`$. Averaging over
$`H_s`$ shows at most $`2K`$ axes fail to commute with this space.

An axis $`z\in B`$ failing for any $`s`$ fails for at least half
of them. If it fails on $`L`$, it fails for all. Otherwise failure
means $`A_s(\bar z)\ne0`$ by self-adjointness, and this map of
$`s`$ is linear. Thus at least a fraction $`5/64`$ of all cosets
both witness this failure and have bad fraction at most $`1/3`$.
Set the axes failing anywhere aside as $`B_1`$.
Double counting gives $`|B_1|\le128K/5`$. The retained list
$`B_0=B\setminus B_1`$ commutes with every $`H_s`$.

**From approximate success to exact constraints.** Just before
$`R_{B_1}`$ the state is $`D/r`$ for a projector $`D`$ supported on
the $`L`$ code. There its range is the common positive eigenspace
of the commuting checks $`Q_s=R_{B_0} Q_s^A R_{B_0}^\dagger`$.
For $`z\in B_0`$, $`A_s(\bar z)=0`$. Thus $`Q_s^A`$ conjugates
the Pauli of label $`\bar z`$ to itself times $`(-1)^{\beta_s(z)}`$,
where $`\beta_s(z)`$ is linear in $`s`$ by the group law.
Conjugating by $`R_{B_0}`$ therefore adds quarter turns
on the flipped axes. Each $`Q_s`$ is Clifford with label action
$`I+\Delta_s`$, where

```math
\Delta_s(p)=A_s(p)+\sum_{z\in B_0}\beta_s(z)[p,\bar z]\bar z.
```

There are no cross terms since the retained axes commute with
every $`\mathrm{im}\,A_s`$. Together these images and retained
labels span an isotropic space containing all $`\mathrm{im}\,\Delta_s`$.

Let $`P_0\subseteq F`$ be the image of physical Pauli probes
commuting with $`L,B_1,Q`$. Its codimension is at most
$`|B_1|+2n`$. Each such probe preserves the ideal projector
$`R_{B_1}^\dagger\Psi R_{B_1}`$. In the full space the latter
is within $`\sqrt{r/32}`$ of $`D`$ in Hilbert–Schmidt norm.
Thus $`D`$ and its probe conjugate are within $`2\sqrt{r/32}`$.
Both are supported on the $`L`$ code. Restricting to it gives
for each $`p\in P_0`$

```math
\zeta(p)=r^{-1}\mathrm{Tr}(D P_p D P_p)\ge15/16 .
```

For every $`s`$, $`Q_s D=D`$ and $`Q_s\succeq 2D-I`$. Hence

```math
\begin{aligned}
r^{-1}\mathrm{Tr}(D P_p Q_s P_p Q_s)
&=r^{-1}\mathrm{Tr}(D P_p Q_s P_p)\\
&\ge2\zeta(p)-1\ge7/8 .
\end{aligned}
```

The displacement $`P_p Q_s P_p Q_s`$ is Pauli up to phase with
label $`\Delta_s(p)`$. It commutes with the retained axes, so its
expectation equals that just after $`R_A`$. Pulling back through
$`R_A`$ gives a Clifford on the initial stabilizer mixture. Purify
that mixture as in §16.1. The overlap gap and $`7/8\gt1/\sqrt2`$
force expectation one. Thus every displacement fixes the whole
range of $`D`$ pointwise.

**Two independent lifts.** The displacement labels span an isotropic
space $`J\subseteq F`$ of dimension at most $`n-\ell`$ since their
signed constraints leave rank at least $`r`$. Every $`Q_s`$ fixes
these labels by self-adjointness and isotropy of the common image
span. It preserves their signs since it fixes the range of $`D`$.
Restrict to the signed $`J`$ code. On $`F'=J^\perp/J`$ the induced
changes $`\Delta'_s`$ kill the image of $`P_0\cap J^\perp`$.
By self-adjointness

```math
Y=\sum_s\mathrm{im}\,\Delta'_s
```

is orthogonal to this image of codimension $`O(n)`$. Thus $`Y`$
has dimension $`d=O(n)`$ and inherits isotropy from the common
image span. In the trilinear form

```math
\mathcal T(s,u,v)=[\Delta'_s u,v]
```

the last two slots descend to $`F'/Y^\perp=Y^*`$ by symmetry in
$`u,v`$. Keep all of $`S/L`$ in the first slot.

The kernel of $`J^\perp\to Y^*`$ has codimension $`\dim J+d`$
in $`F`$. Each of $`A,B_0`$ loses at most $`\ell`$ in rank on
passing to $`F`$, since both lists lie in $`L^\perp`$. Restriction
to the kernel loses at most $`\dim J+d`$ more. As in §16.4 take
a maximal independent sublist on the kernel for each list.
Lift $`u`$ to $`J^\perp`$ killing the first sublist, and $`v`$
killing the second. Both lifts can be linear since on the kernel
each selected sublist is jointly onto. Pair the formula for
$`\Delta_s`$ on these lifts. Only $`O(n)`$ products of three
linear forms survive, so $`O(n^2)`$ bits specify the tensor.
Individual axes need never descend through $`J`$.

**Recovering the projector.** Choose a basis $`g_i`$ of $`Y`$ and
write $`(-1)^{x_i}`$ for the joint Pauli eigenvalues. For a basis
element $`s`$ of $`S/L`$ let $`T_s`$ be the symmetric matrix of
$`\mathcal T(s,\cdot,\cdot)`$ in dual coordinates. The Clifford
with phase

```math
i^{\sum_i(T_s)_{ii}x_i+2\sum_{i\lt j}(T_s)_{ij}x_ix_j}
```

has the restricted label action of $`Q_s`$. Indeed a Pauli $`u`$
shifts the eigenbits by $`([u,g_i])_i`$, and differencing the
exponent adds the label with coordinates $`T_s([u,g_i])_i`$ in
$`Y`$. As in §16.4 this leaves one Pauli correction up to scalar.
The scalar is an eighth root since the corrected Clifford squares
to a scalar and its square multiplies two fourth-root phases at
eigenbits related by the correction.

Record signed generators for $`L,J`$, the $`g_i`$, Pauli corrections,
axes of $`B_1`$ with signs and pulled-back data generators, lifting
the restricted Paulis to commute with the constraints. Include the
scalar phases. Multiply the combined constraint projector by
$`(I+\widetilde Q_s)/2`$ for the lifted checks on a basis of $`S/L`$.
The product is exactly $`D`$ since each lift preserves the code
and agrees there with its check.

For this list of $`O(n)`$ physical Paulis use
[§13.1](13-lower-bounds.md#131-counting-at-every-width) with all
wires mixed to evaluate normalized full traces. Commutation bits
and a basis of scalar ordered products with their phases suffice.
Expand the checks, exceptional rotations and output Paulis.
Expectations against $`D/r`$ use $`2^n`$ times the normalized trace
against $`D`$, independent of $`b`$. The $`O(n^2)`$-bit record thus
determines $`\rho`$ exactly.

Trace distance at most $`1/64`$ forces the target projector to
pass with probability at least $`63/64`$. Each counted output can
pass at that threshold for at most one cubic, since it is then
within $`1/8`$ in trace distance of the pure target by the fidelity
bound. By §16.5 at most a fraction $`2^{-\binom n3+O(n^2)}`$ of
cubics can therefore be prepared in two layers with mixed helpers.

## 16.8. Three layers with a reference

Use the circuit and labels of §16.3, with no extra zeros and no
operator identity assumption. For example, a CZ from a zero data
wire to a helper before a factored preparation leaves this input
unchanged but can alter the work on other inputs.

Put $`d=2^b`$ and project the borrowed
register and its inaccessible reference back onto the original pairs
of [§13.3](13-lower-bounds.md#133-what-one-entangled-input-measures).
The unnormalized data vector and joint success probability are

```math
v=(I\otimes\langle\Omega_d|)(V\otimes I_{\mathrm{ref}})
     |0^n,\Omega_d\rangle,\qquad
F_f=|\langle f|v\rangle|^2 .
```

For some absolute $`\gamma\gt0`$, outside a fraction
$`2^{-\Omega(n^3)}`$ of the cubics, **every** circuit of T-depth at
most three satisfies $`F_f\lt 2^{-\gamma n}`$, uniformly over all
finite $`b`$ and all gate counts. We first show that even
$`F_f\ge2^{-n}`$ confines the noncommuting part of the three layers
to $`O(n)`$ qubits. Then §§16.9–16.10 count the possible contributions
from the remaining commuting axes.

**Correlated probes.** Let $`S`$ be the data Z label space and put
$`\mathrm{tr}_0=2^{-(n+b)}\mathrm{Tr}`$. By the Bell expansion in
§13.3 with the identity data observable,

```math
2^{-n}\le F_f\le \|v\|^2
=\mathbb E_{p\in\mathcal P}\sum_{s\in S}
 \mathrm{tr}_0(V^\dagger P_p V P_{p+s}).
```

Here $`P_{p+s}=P_pP_s`$ uses positive Z strings on the data. Each sum
over $`s`$ has magnitude at most one since it is the expectation of
$`V^\dagger P_p V P_p`$ on zero data and maximally mixed work. Thus at
least a fraction $`2^{-n-1}`$ of probes give magnitude at least
$`2^{-n-1}`$. Choose one large summand per such probe. Some **fixed**
$`s`$ gives magnitude at least $`2^{-2n-1}`$ on a fraction at least
$`2^{-2n-1}`$ of all probes. Call these probes good.

For a good probe use $`Q_1,F_1`$ of §16.3 with $`p+s`$ in place of
$`p`$, keeping $`Q_3,F_3`$ at $`p`$. Suppress the probe arguments.
The summand is $`\mathrm{tr}_0(W^\dagger U)`$ with
$`U=R_2 Q_1`$ and $`W=Q_3 R_2`$. Averaging Pauli conjugations sends
any matrix to its normalized trace times identity, so

```math
|\mathrm{tr}_0(W^\dagger U)|^2
=\mathbb E_{x\in E}\mathrm{tr}_0
 \big((W P_x W^\dagger)^\dagger U P_x U^\dagger\big).
```

**Affine supports.** Put $`B_y=\{j\in B:[y,j]=1\}`$ and
$`M_J=\mathrm{span}(J)`$. The Pauli supports of $`U P_x U^\dagger`$
and $`W P_x W^\dagger`$ are

```math
F_1x+M_{B_{F_1x}},\qquad F_3x+F_3 M_{B_x}.
```

The coefficients have constant magnitude on each support by independence
within $`B`$. For direction dimensions $`u,v'`$ and intersection
dimension $`h`$, the absolute inner product is at most
$`2^{-(u+v'-2h)/2}`$, and zero for disjoint supports. Thus on at least
a $`2^{-O(n)}`$ fraction of labels $`x`$ the supports meet and
$`u+v'-2h=O(n)`$. In particular

```math
\begin{aligned}
\mathrm{rank}\big((F_1-F_3)\bmod (M_B+F_3 M_B)\big)&=O(n),\\
\dim\big((F_i M_B+M_B)/M_B\big)&=O(n),\qquad i=1,3.
\end{aligned}
```

The first map vanishes on all these labels. For the second bound choose
a basis among the images of $`F_3 B`$ modulo $`M_B`$. At most
$`v'-h=O(n)`$ basis columns can be selected by $`B_x`$ on these labels.
Under uniform $`x`$ their selection bits are independent and unbiased.
A basis of size $`r`$ therefore satisfies $`r=O(n)`$, by

```math
\Pr[X\le t]\le 2^t\mathbb E 2^{-X}
=2^t(3/4)^r,\qquad X\sim\mathrm{Bin}(r,1/2).
```

Apply the same trace comparison to the adjoints. The directions become
$`F_1 M_{B_x}`$ and $`M_{B_{F_3x}}`$ since both label actions are
involutions. This gives the bound for $`F_1`$ too.

**Commutations of the original axes.** For lists write $`[B,J]`$ for
the matrix of pairings. Since $`B`$ commutes internally, each matrix
$`[B,F_i B]`$ has rank $`O(n)`$ on the good probes. By §16.3 it equals

```math
G\,\mathrm{diag}\big(([w,j])_{j\in J}\big)G^{\mathsf T},
\qquad G=[B,J],
```

with $`(J,w)=(A,p+s)`$ or $`(D,p')`$. For uniform $`p`$ the diagonal
bits are uniform on an affine space of codimension at most $`2n`$.
Indeed the full pairing map is onto by independence, and restricting
the probe to $`\mathcal P`$ loses at most $`2n`$ dimensions.

First take independent uniform diagonal bits. Put $`r=\mathrm{rank}G`$
independent columns in identity form in the first $`r`$ rows by a row
basis change, acting by congruence on the product. Condition on all
other bits. The principal block of order $`r`$ is now a fixed matrix
plus a uniform diagonal. Two diagonals giving rank at most $`t`$
differ in at most $`2t`$ places by rank subadditivity. The probability
of rank at most $`t`$ is thus at most $`2^{2t}(3/4)^r`$. The affine
restriction increases this by at most $`2^{2n}`$. With $`t=O(n)`$ and
a good probe fraction at least $`2^{-2n-1}`$, both $`[B,A]`$ and
$`[B,D]`$ have rank $`O(n)`$.

Finally project $`F_1-F_3`$ modulo $`M_B+M_D`$. Its rank is $`O(n)`$
on good probes since $`F_3 M_B\subseteq M_B+M_D`$. Its image is the
projected span of the axes $`a\in A`$ with $`[p+s,a]=1`$, by
surjectivity of the A pairings with $`x`$. Choose a basis among the
projected A axes. Only $`O(n)`$ basis axes can be active on good probes.
The same binomial estimate with the affine restriction bounds the
basis size by $`O(n)`$. Thus $`M_A`$ lies in $`M_B+M_D`$ plus
$`O(n)`$ dimensions. Pairing with $`D`$ now gives
$`\mathrm{rank}[A,D]=O(n)`$ as well.

## 16.9. Pairing the central parities

**A common subspace.** The pairing on $`M_A+M_B+M_D`$ has rank
$`2k=O(n)`$ by the three matrix bounds. Choose a symplectic basis of
its nondegenerate part and extend a basis of its radical. A Clifford
change of coordinates puts the axes on $`k`$ core qubits and Z labels
on $`z`$ central qubits, leaving all other wires idle between the
outside Cliffords. Within each layer the core labels commute, so a
core Clifford diagonalizes them. Between diagonal layers only the core
changes basis. The central computational value $`y\in\mathbb F_2^z`$
is fixed throughout.

Let $`t`$ record the output string $`x`$ and the three core strings
at the diagonal layers, at most $`n+3k`$ bits. The vector after Bell
projection has entries

```math
v_x=\sum_{t:\,x(t)=x}\sum_y
 \kappa\,1_{\mathcal A}(t,y)\,i^{q(t,y)}
 \omega^{\sum_j\epsilon_j(\lambda_j y\oplus u_j(t))}.
```

Here $`\lambda_j`$ are binary linear forms, $`u_j`$ are affine bits
and $`\epsilon_j=\pm1`$. Each list of central forms has rank defect
(length minus rank) at most $`k`$, since deleting the core removes at
most $`k`$ diagonal coordinates. To see the remaining factors, omit
the parity phases, copy the indicated bits to records by CNOTs and
contract against the Bell state. The resulting stabilizer amplitudes
have a common scalar $`\kappa`$, affine support $`\mathcal A`$ and a
quadratic exponent $`q`$ modulo four with even cross terms, by the
translation argument in §16.6.

The input and the test vector at fixed $`x`$, transported through
the outside Cliffords, each have physical marginal of operator norm
$`2^{-b}`$ by the untouched reference. The projector fixing $`y`$ has
physical rank $`2^{n+b-z}`$. At either end its projection therefore
has squared norm at most $`2^{n-z}`$. The core matrix entries have
magnitude at most one, so Cauchy–Schwarz on the idle wires and
reference gives $`|\kappa|\le 2^{n-z}`$.

For each feasible $`t`$ the possible $`y`$ form a coset of a common
subspace $`Y`$. A path contributes at most $`2^{n-\mathrm{codim}\,Y}`$
times the magnitude of its phase mean on this coset. Since
$`|\langle f|v\rangle|\ge2^{-n/2}`$ and there are at most
$`2^{n+3k}`$ paths, $`Y`$ has codimension $`O(n)`$ and at least one
mean has magnitude $`2^{-O(n)}`$ or larger.

The third difference of the phase exponent modulo eight on any
coset is four times the binary trilinear form

```math
\mathcal T=\sum_j(\lambda_j|_Y)^{\otimes3}.
```

Indeed signs and offsets disappear under three differences, as in
[§17.4](17-gate-budgets.md#174-allowing-extra-hadamards). By the
three Cauchy–Schwarz steps there, the eighth power of the absolute
mean is at most $`\Pr_{a,b}[\mathcal T(a,b,\cdot)=0]`$ for uniform
directions in $`Y`$. The analytic rank is therefore $`O(n)`$.
[Lampert](../REFERENCES.md#lampert) gives $`O(n)`$ slices over
$`\mathbb F_2`$. Intersect the kernels of their linear factors to
obtain $`Y_0\subseteq Y`$ of codimension $`O(n)`$ in the full central
space, with $`\mathcal T`$ zero on $`Y_0^3`$ simultaneously for all
paths.

Move the complementary central coordinates to $`t`$ by a fixed linear
splitting. Now $`t`$ has length $`m=O(n)`$, feasibility depends only
on $`t`$ and the remaining $`y\in Y_0`$ is free. Write $`\lambda_j`$
for the restricted forms and absorb the complementary bits into
$`u_j(t)`$. Each list has rank defect at most $`e=O(n)`$.

**A binary dimension bound.** Any $`N`$ distinct nonzero binary
columns whose tensor cubes sum to zero have rank at most $`5N/16`$.
Their row space has zero sum of coordinate products for every triple
of words. We may assume it contains the ones word. Otherwise append
a zero column if the length is odd, then add a ones row. The triple
condition persists since repeated words give the lower moments.
The rank increases by one and the length by at most one, so the
enlarged bound suffices.

Start with three copies $`L,M,H`$ of this row space. Maintain
$`L,M\subseteq H`$, all containing constants, with $`H`$ separating
the coordinates and

```math
\sum_j l_j m_j h_j=0
\quad(l\in L,\ m\in M,\ h\in H).
```

If $`L\cap M`$ contains a nonconstant word, split at its support.
On the support project $`L,H`$ and keep only the words of $`M`$
supported there, restricted to that set. On the complement interchange
$`L,M`$ in this rule. The splitting word and its complement supply
constants. The supported factor preserves the triple condition, and
the two new values of $`\dim L+\dim M`$ sum to the old one by
rank-nullity.

At a terminal set of length $`s`$ the intersection consists of
constants. Taking one constant factor gives
$`L+M\subseteq H\cap H^\perp`$, so $`\dim L+\dim M\le s/2+1`$.
The length is even by the three constants. Equality forces
$`H=H^\perp`$. Its distinct columns in a generator matrix lie in an
affine hyperplane by the ones word, giving $`s\le 2^{s/2-1}`$ and
hence $`s\ge8`$. Thus in all cases $`\dim L+\dim M\le5s/8`$.
Sum and divide by two to prove the bound.

**Pairs.** In $`\sum_j\lambda_j^{\otimes3}=0`$ cancel equal nonzero
forms in pairs. The $`h`$ remaining distinct nonzero forms have rank
at most $`5h/16`$. Each sublist from one layer has defect at most
$`e`$, so $`h\le3(5h/16+e)`$, or $`h\le48e`$. Mark all occurrences
outside a basis in each layer, including zeros. Set aside the unpaired
occurrences and both members of every pair meeting a mark, in total
$`O(n)`$ exceptions. Each retained pair joins two layers. Any two
of the types AB, AD and BD together have independent forms since
they share a layer. Thus any $`u`$ pairs have rank at least
$`2u/3`$ by taking the two most numerous types.

## 16.10. Counting the significant paths

**Mismatch patterns.** Complementing affine bits up to a constant
phase gives each pair opposite signs. Its exponent is

```math
(\lambda_i y\oplus u_i(t))-(\lambda_i y\oplus u'_i(t)).
```

It vanishes when the mismatch bit $`p_i(t)=u_i(t)\oplus u'_i(t)`$
is zero, and equals $`2(\lambda_i y\oplus u_i(t))-1`$ otherwise.

Call a feasible path significant if the phase mean over $`Y_0`$
has magnitude at least $`2^{-Kn}`$ for a large absolute constant
$`K`$. Any subset of the other paths contributes a vector of norm
at most $`2^{m+n-Kn}\le2^{-2n}`$, by the bound on $`|\kappa|`$.

For fixed $`t`$ the phase in $`y`$ is Clifford up to scalar. Indeed the
vanishing tensor, evaluated on triples of basis vectors with repetitions
allowed, makes the linear coefficients even, quadratic coefficients
divisible by four and cubic coefficients zero modulo eight. A Clifford
quadratic has mean of magnitude zero or $`2^{-r/2}`$, where $`r`$ is
the rank of its binary polar matrix, including the diagonal. For a
quadratic phase $`g`$ this matrix $`P`$ is given by

```math
g(a+b)g(0)/(g(a)g(b))=(-1)^{a^{\mathsf T}P b}.
```

Square the absolute mean and average first differences. Only
shifts in the polar kernel survive, and there the phase ratios are
a character. Significant paths thus have polar rank at most $`2Kn`$.

Between two paths the polar matrix from $`i^q`$ stays fixed. Each
exceptional parity changes the matrix by rank at most one, since
flipping an offset multiplies the phase by $`i^{\pm\lambda_j y}`$
up to scalar. Each pair contributes $`\lambda_i^{\mathsf T}\lambda_i`$
to the difference precisely when its mismatch changes. If $`u`$
mismatches change, stack their forms as rows of $`L`$. Then

```math
\mathrm{rank}(L^{\mathsf T}L)
\ge 2\,\mathrm{rank}(L)-u\ge u/3 .
```

Thus the mismatch patterns on significant paths have Hamming diameter
at most $`C_0 n`$ for an absolute constant $`C_0`$.

**Classes and norms.** Choose $`s=\lceil n^{1/3}\rceil`$ successive
bases of the remaining linear parts of the mismatch bits, removing
each selection. At most $`sm`$ pairs are selected. Group all paths
by their pattern on the leftover pairs. Relative to a fixed significant
path, each significant path differs on at most $`C_0 n/s`$ entries
of some selected basis, by averaging. These differences determine the
entire leftover difference since each basis spans the leftover linear
parts. This also covers empty bases. Fix an absolute integer $`C_1`$
with $`m\le C_1 n`$. At most

```math
H=s\sum_{j\le C_0 n/s}\binom{C_1 n}{j}=2^{o(n)}
```

classes contain significant paths.

Let $`v_\alpha`$ include **all** paths of class $`\alpha`$. For each
binary mask $`\theta`$ on the leftover pairs,
$`(-1)^{\theta\cdot\alpha}`$ is an affine sign on the path bits.
Insert Z gates at the three core cuts, on the central register and
at the data output to realize this sign up to a global phase. The
complementary central coordinates are linear in the original central
bits, so the same insertions suffice after the splitting. The signed
sum is again a unitary circuit contracted against the normalized Bell
state. Parseval therefore gives

```math
\sum_\alpha\|v_\alpha\|^2
=\mathbb E_\theta\left\|
 \sum_\alpha(-1)^{\theta\cdot\alpha}v_\alpha
 \right\|^2\le1.
```

If $`F_f\ge2^{-\ell}`$ with $`0\le\ell\le n`$, the classes containing
significant paths account for target amplitude of magnitude at least
$`2^{-\ell/2}-2^{-2n}`$. Their norms sum to at most $`\sqrt H`$ by
Cauchy–Schwarz. Some nonzero class normalized to a unit vector thus has
absolute target overlap at least $`\eta=2^{-\ell/2-1}/\sqrt H`$.

**Short records.** Inside a class, the leftover pairs give a joint
Clifford phase in all path and central bits, since each mismatch is
fixed. At most $`2sm+O(n)`$ individual parity terms remain. Impose
the class by affine constraints and copy these parities to fresh bits.
Before applying their phases, sum out all but the output and copied
bits. This is a stabilizer tensor up to scale, since affine constraints,
Clifford phases and contraction against plus states preserve that form.
Its stabilizer generators and the signs of the copied phases take
$`O(s^2 n^2)=o(n^3)`$ bits. Applying the recorded phases and contracting
the copies against plus states recovers the class ray. No scalar,
class label or borrowed width is needed in this record.

**Packing.** For each recorded ray take a maximal family of targets
of absolute overlap at least $`\eta`$ with it and pairwise absolute
overlaps at most $`\eta^2/2`$. For a family of size $`q`$ the sum of
squared overlaps with the ray is at most the largest Gram eigenvalue.
Hence $`q\eta^2\le1+(q-1)\eta^2/2`$ by the row sums, giving
$`q\le2/\eta^2`$. Every other target covered by this ray differs from
a family member by a cubic $`g`$ with
$`|\mathbb E_x(-1)^{g(x)}|\gt\eta^2/2`$.

Apply the third-difference and slice argument of §16.9 to $`4g`$,
using the parity identity of §16.2. Its binary tensor vanishes on
the cube of a subspace of codimension $`O(1+\log_2(1/\eta))`$.
Store an adapted basis and the tensor entries with at least one
complementary index, costing $`O((1+\log_2(1/\eta))n^2)`$ bits.
In the original basis the entries on distinct indices recover the
coefficients of $`g`$. Thus over all circuits together the number of
covered cubics is at most

```math
2^{o(n^3)+O(\ell n^2)}.
```

All constants are uniform in $`0\le\ell\le n`$ and $`b`$.
Take $`\ell=\gamma n`$ for sufficiently small absolute $`\gamma\gt0`$
and divide by $`2^{\binom n3}`$ to obtain the claimed exceptional
fraction. Trace distance at most $`1/64`$ forces joint success at
least $`63/64`$, so the four layers of §16.2 are necessary for typical
cubics even for this one input. Taking a union bound with §§16.5
and 16.7 proves all three minima on the same set of cubics. The
projector bounds also hold under randomization, since the probability
of passing a fixed test is linear in the state.

## 16.11. Complementary bases

The cost of preserving correlations can be seen without preparing
entangled helpers. Choose a uniform $`b`$-bit string and, independently,
one fair coin for the entire register. Prepare the string in the Z
or X basis according to the coin. A single circuit $`V`$ receives
neither classical label. Test the data against $`|f\rangle`$ and
read the helpers in their original basis. Let $`p_Z,p_X`$ be the
respective mean probabilities of passing the data test **and**
recovering the whole string. We count only the preparation circuit.

Select the target data component, keeping its normalization. In the
Hermitian Pauli basis on the helpers, with $`d=2^b`$, write

```math
A=(\langle f|\otimes I_b)V(|0^n\rangle\otimes I_b)
 =\sum_P a_P P,\qquad a_P=d^{-1}\operatorname{Tr}(P^\dagger A).
```

The data success on mixed input and the joint success $`F_f`$ of
§16.8 with the original Bell pairs are respectively

```math
F_{\mathrm{mix}}=d^{-1}\operatorname{Tr}(A^\dagger A)=\sum_P |a_P|^2\le1,
\qquad F_f=|d^{-1}\operatorname{Tr} A|^2=|a_I|^2 .
```

Apply [Hofmann's complementary-basis argument](../REFERENCES.md#testing-the-helpers)
to this contraction. The Z score is the mean squared magnitude of
the diagonal entries of $`A`$. Only strings of I and Z contribute.
Their diagonals are orthogonal characters, so the score is the sum
of $`|a_P|^2`$ over these strings. In the X basis the same holds with
X in place of Z. The two lists intersect only at the identity. Thus

```math
2F_f\le p_Z+p_X\le F_{\mathrm{mix}}+F_f.
```

For the three-layer schedule in §16.2, $`A=R^{\otimes t}`$.
It preserves every Z basis ray, and every X diagonal entry is
$`(-3/4)^t`$. Hence $`p_Z=1`$ and $`p_X=(9/16)^t`$. Together with
§16.10, for the same typical cubics and any signed list of length
$`t`$ representing the target,

```math
\frac{1+(9/16)^t}{2}
\le \sup_{b,\,V:\ D_T(V)\le3}\frac{p_Z+p_X}{2}
\le \frac{1+2^{-\gamma n}}{2}.
```

Thus the supremum at three layers tends to one half. The four-layer
schedule returns every helper state and scores one. With Z alone,
three layers are already sharp at success $`63/64`$ by §16.7 since
$`p_Z\le F_{\mathrm{mix}}`$.

[Next · Depth under shared gate budgets](17-gate-budgets.md)
