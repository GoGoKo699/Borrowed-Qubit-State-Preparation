# 16. Initialization at fixed accuracy

Fix the error at $`1/64`$ and let the number of outputs grow. A product
of CCZ states tests how many helpers must start at zero to finish in one
T layer. A general cubic phase tests how many T layers can replace
initialization. We prove [Theorems 7 and 8](02-results.md#28-initialization-at-fixed-accuracy)
using trace distance for the lower bounds. Every construction gives the
exact vector and restores its workspace.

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

**Four borrowed layers.** Give each parity $`\ell`$ a private register
$`z\in\mathbb F_2^4`$. For its positive phase use, modulo eight,

```math
-\sum_{0\ne h\in\mathbb F_2^4}
(\ell\oplus h\cdot z)\equiv\ell.
```

At $`z=0`$ the left side is $`-15\ell`$. Otherwise eight masks have
dot product one and seven have dot product zero, giving $`-8+\ell`$.
Negate the identity for a negative phase. It holds pointwise with no
residual phase on the borrowed input, so return is exact even on
entangled inputs.

In four-bit binary notation the following groups partition the nonzero
masks. Each is linearly independent.

```math
\begin{aligned}
&(1,2,4,8), &&(3,6,12,11),\\
&(5,10,7,14), &&(15,13,9).
\end{aligned}
```

For each group extend the masks to a basis of the four borrowed bits.
Compute that basis, XOR $`\ell`$ into the selected coordinates, apply
the phase gates and undo the linear map. All terms run in parallel with
$`4t`$ borrowed wires and $`15t`$ T gates. Both constructions use
exactly $`n`$ Hadamards. For $`t=O(n^2)`$, each pass adding parities
is a [rectangular CNOT map](08-counts.md#81-a-rectangular-cnot-construction)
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
Record pairwise commutation bits and a basis for the selections whose
ordered product is a data Z string times borrowed identity up to phase.
For each basis selection record that phase.

On zero data and maximally mixed borrowed input, each selected product
has expectation zero outside this subspace. Inside, its expectation is
the phase recovered by multiplying basis products and commuting back
into order. Expanding the rotations, including the recovered $`R_*`$,
therefore gives every data Pauli expectation. These determine the
output ray by exact return. The tensor takes at most $`9d^2`$ bits,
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
  $`2^{-\Omega(n^3)}`$. Both constructions in §16.2 therefore attain
  optimal total gate order for typical cubics. This does not establish
  optimal T-count at depth four.

## 16.6. The cost of one clean layer

**Conversion.** Suppose a circuit with initialized helpers only and
one native layer of $`t`$ phase gates prepares
$`|\psi\rangle|0^a\rangle`$ exactly. We can prepare $`|\psi\rangle`$
with at most four layers, $`4t`$ borrowed wires and $`15t`$ phase
gates, returning the wires by operator identity. Thus Theorem 8 attains
the largest depth increase possible from such an exact clean layer.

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
followed by a Clifford on the data. Apply §16.2 to these parities.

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

[Next · Depth under shared gate budgets](17-gate-budgets.md)
