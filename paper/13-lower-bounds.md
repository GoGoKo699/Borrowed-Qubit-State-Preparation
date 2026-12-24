# 13. Lower bounds and approximate return

How can a depth bound depend only on the number of initialized wires when the
number of borrowed wires is unlimited? An output expectation occurs in a whole
matrix of correlations with the borrowed register. The larger that register
is, the larger the matrix we can test. Taking its determinant offsets the
extra gates that fit in a wide T layer.

Both [Theorem 5](02-results.md#26-precision-and-workspace) and
[Theorem 6](02-results.md#27-the-cost-of-initialization) use the same weak
test. Entangle the borrowed register maximally with a reference, start
the other wires at zero and discard any initialized helpers at the end.
The output, borrowed register and reference together must be within trace
distance $`2^{-k}`$ of the target tensored with the original entangled pair.

For the fixed witness, §§13.2–13.4 evaluate one determinant at a rational
point. A typical target has no such distinguished expectation. Section 13.5
instead uses the roots of the characteristic polynomial. Approximate return
puts many roots close to the desired expectation. A small denominator then
forces a root to repeat so often that only a short list of values is possible.

## 13.1. Counting at every width

Put $`A=Nk`$, $`q=n+B`$, $`W_k=\min(q,\sqrt A)`$ and $`\epsilon=2^{-k}`$.
For counting, keep just the output and trace out everything else. The
circuit sees $`n+a`$ zero wires and $`b`$ maximally mixed wires, where
$`a+b=B`$ after padding with idle wires. Contractivity gives output trace
distance at most $`\epsilon`$. This step alone requires no return promise.

A ball of pure states of trace radius $`u`$ about a fixed ray has Haar
probability $`u^{2(N-1)}`$. The squared overlap has the
$`\mathrm{Beta}(1,N-1)`$ distribution. If any pure state lies within
$`\epsilon`$ of a given mixed output, all such states lie within $`2\epsilon`$
of that one. A record specifying the output therefore succeeds on a set of
measure at most

```math
(2\epsilon)^{2(N-1)}\le 2^{-5A/6}
```

for $`k\ge6`$. Adapt the records of
[§8.9](08-counts.md#89-a-common-hard-target-across-budgets) to this input.

* For $`q\le\sqrt A`$ record the input type of each helper. Move the
  Cliffords to the end, then record the signed axes of the $`t`$ Pauli
  rotations and the inverse Clifford images of the $`2n`$ output
  generators. This takes $`O(q(t+2n))`$ bits, including the types.
* For all larger widths together record pairwise commutation bits and a
  basis of the kernel of the map sending a binary selection of factors
  to the product's X mask on **all** sites and Z mask on **borrowed** sites.
  We store only the basis. A product has nonzero expectation precisely
  in this kernel. It is then diagonal and acts as identity on the mixed wires up to a phase.
  Store that phase on the zero string for each basis product. Multiplying
  them and restoring the order using commutation bits recovers every
  expectation in the Pauli expansion from $`O((t+2n)^2)`$ bits.

The first record has fewer than $`A/2`$ bits for $`t\le cA/q`$, and the second
for $`t\le c\sqrt A`$, with $`c>0`$ small and $`A`$ large. Here
$`n/\sqrt A=o(1)`$ uniformly as $`A\to\infty`$.

For $`s`$ elementary gates, record the word in $`O((s+1)\log(q+2))`$ bits at
small widths. Include one input-type bit per used helper.
At large widths rename auxiliary wires by first use. At most
$`2s`$ occur, so replace $`q`$ in the logarithm by $`n+2s`$. For $`s\le A`$
this logarithm is $`O(\log(\sqrt A+2))`$. The same cap estimate excludes
$`s\le c'A/\log(W_k+2)`$ for small enough $`c'>0`$.

A union over the two counts, at most $`\sqrt A`$ narrow widths and one
unrestricted record per count leaves exceptional measure $`2^{-\Omega(A)}`$.
Thus

```math
\begin{aligned}
T&=\Omega(A/W_k),\\
S&=\Omega(A/\log(W_k+2)),\\
D_T&=\Omega(1+A/q^2).
\end{aligned}
```

The depth statement follows from $`T\le qD_T`$ and the need for at least one T
gate. To recover the additional linear dependence on $`k`$ even for a single
output, we need an arithmetic constraint.

## 13.2. A common denominator for all small minors

Consider $`n`$ outputs, $`a`$ initialized helpers and $`b`$ borrowed wires.
Set $`q=n+a+b`$, $`D=4^q`$ and $`r=4^b`$. Work in
$`\mathcal R=\mathbb Z[\sqrt2,1/2]`$. For a circuit unitary $`V`$ use its
Pauli transfer matrix

```math
M_{P,Q}=2^{-q}\mathrm{Tr}(PVQV^\dagger)
```

on all tensor products of $`I,X,Y,Z`$. These matrices multiply under
composition. Clifford transfers are signed permutations. We adapt the
[frame minor method](../PROVENANCE.md#precision-and-initialization) to a
prescribed input.

**Lemma.** Let layer $`\ell`$ have $`h_\ell`$ T or inverse T gates at distinct
sites. There is one integer $`J\ge0`$ such that multiplication by
$`(\sqrt2)^J`$ puts every minor of $`M`$ of order at most $`r`$ in
$`\mathbb Z[\sqrt2]`$, with

```math
\begin{aligned}
J/r &\le \sum_\ell \min\{h_\ell,\sqrt{Lh_\ell}\}\\
&\le \min\{T,\sqrt{LTD_T}\},\\
L&=(n+a)\ln 4 .
\end{aligned}
```

The same bound holds after multiplication on either side by any compatible
integer matrices.

**Proof.** Write $`\pi_2=\sqrt2`$. The X,Y block for one T or inverse T is

```math
\pi_2^{-1}
\begin{pmatrix}1&-s\\s&1\end{pmatrix},
\qquad s\in\{1,-1\}.
```

Subtract $`s`$ times the first row from the second, then add $`s`$ times the
first column to the second. The result is diagonal with entries
$`\pi_2^{-1},\pi_2`$. I and Z give two more units. The basis changes and their
inverses are integral.

Tensoring these changes over a layer with $`h`$ sites gives a diagonal matrix
with $`D`$ powers $`\pi_2^{-x}`$. With multiplicity, the distribution of $`x`$
is that of a sum of $`h`$ independent uniform draws from the multiset
$`\{-1,0,0,1\}`$. Idle sites simply repeat the entries. Let $`J_h`$ be the sum
of the largest $`r`$ values. They are all nonnegative by symmetry and
$`r\le D/4`$. Hence the same exponent $`J_h`$ clears the denominators for
**every** order up to $`r`$, including the constant minor of order zero.

Let $`E`$ select these $`r`$ positions, breaking ties arbitrarily. For
$`\lambda>0`$, Jensen's inequality gives

```math
\begin{aligned}
(r/D)e^{\lambda J_h/r}
&\le \mathbb E[e^{\lambda x}\mathbf 1_E]\\
&\le \cosh(\lambda/2)^{2h}\\
&\le e^{h\lambda^2/4}.
\end{aligned}
```

Thus $`J_h/r\le L/\lambda+h\lambda/4`$ since $`\ln(D/r)=L`$. Optimizing gives
$`\sqrt{hL}`$ for $`h>0`$, and the trivial bound is $`h`$, also covering
$`h=0`$. Cauchy–Binet expands each minor of a product as a sum of products of
minors of the same order. Integral factors therefore add no denominators.
Summing $`J_{h_\ell}`$ gives $`J`$, and Cauchy–Schwarz proves the last bound.

## 13.3. What one entangled input measures

Take the output and initialized helpers in $`|0^{n+a}\rangle`$. Write
$`d=2^b`$, so $`r=d^2`$. Prepare the borrowed register and an inaccessible
reference in the normalized state

```math
\begin{aligned}
|\Omega_d\rangle&=d^{-1/2}\sum_{j=0}^{d-1}|j,j\rangle,\\
\Phi_d&=|\Omega_d\rangle\langle\Omega_d|.
\end{aligned}
```

The basis is computational. Discard the $`a`$ helpers after applying $`V`$ and
call the joint state of output, borrowed register and reference $`\rho`$, in
that order. For an output Pauli $`P`$ define a real matrix indexed by the
$`r`$ borrowed Pauli strings $`R_i`$,

```math
C_{ij}=\mathrm{Tr}[
(P\otimes R_i\otimes R_j^{\mathsf T})\rho].
```

The transpose contributes a minus sign for each Y on the reference. To see the
normalization, use

```math
\Phi_d=d^{-2}\sum_j R_j\otimes R_j^{\mathsf T}.
```

Let $`F`$ insert the $`n+a`$ zeros and then apply $`V`$, so $`F`$ is an
isometry on the borrowed input. Write $`P_i=P\otimes I_a\otimes R_i`$, using
the identity on the $`a`$ helpers. Pauli orthogonality gives

```math
\begin{aligned}
C_{ij}
&=d^{-1}\mathrm{Tr}[P_i F R_j F^\dagger]\\
&=\sum_{u\in\{0,1\}^{n+a}}
M_{P_i,\, Z^u\otimes R_j}.
\end{aligned}
```

The sum follows from $`\sum_u Z^u=2^{n+a}|0^{n+a}\rangle\langle0^{n+a}|`$.
This is a row selection and an **integer** column sum. All normalization
factors have canceled. The lemma applies without any return promise.

Define $`K=\mathrm{Tr}_{\rm out}[(P\otimes I)\rho]`$. This map contracts trace
norm by duality with $`X\mapsto P\otimes X`$, which preserves operator norm.
Pauli Parseval on the two $`d`$-dimensional systems now gives

```math
\|C\|_{\rm F}=d\|K\|_{\rm F}
\le d\|K\|_1\le d.
```

The same identity holds for differences of states. Let $`\sigma`$ negate
$`\sqrt2`$ and fix $`i`$. We also have $`\|\sigma C\|_{\rm F}\le d`$. Indeed
the field map sends H to $`-H`$, T to ZT, and inverse T to its corresponding Z
multiple. It fixes the remaining generators, the Paulis and the rational
projector $`\Phi_d`$. It commutes with complex conjugation. The conjugate
experiment is again a physical circuit. No accuracy assumption on that circuit
is needed.

## 13.4. Approximate return for a fixed witness

Take one output, $`P=Z`$, and

```math
|\psi_*\rangle
=\sqrt{2/3}|0\rangle+\sqrt{1/3}|1\rangle.
```

Its Z expectation is $`1/3`$. Suppose only that

```math
\frac12\|\rho-|\psi_*\rangle\langle\psi_*|
  \otimes\Phi_d\|_1\le\epsilon .
```

We impose no condition on other inputs. Write $`I_r`$ here for the
$`r\times r`$ identity matrix. The ideal matrix is $`I_r/3`$ by Pauli
orthogonality, so §13.3 gives

```math
\|C-I_r/3\|_{\rm F}\le2\epsilon\sqrt r .
```

The matrix need not be scalar. Use $`z=\det(I_r-3C)`$. In $`\mathcal R`$ one
can reduce modulo three since two is invertible modulo three. The result is
$`1`$, so $`z\ne0`$.

The geometric mean of singular values is at most their root mean square.
Applying this twice gives

```math
\begin{aligned}
|z|^{1/r}
 &\le \|I_r-3C\|_{\rm F}/\sqrt r \le 6\epsilon,\\
|\sigma z|^{1/r}
 &\le 1+3\|\sigma C\|_{\rm F}/\sqrt r\le4.
\end{aligned}
```

Expanding $`z`$ in principal minors gives integer coefficients $`(-3)^j`$ for
all orders $`0\le j\le r`$. The common denominator in §13.2 therefore puts
$`\pi_2^J z`$ in $`\mathbb Z[\sqrt2]`$. Its algebraic norm is a nonzero
integer. Consequently

```math
1\le 2^J|z\,\sigma z|\le 2^J(24\epsilon)^r.
```

Taking base-two logarithms, dividing by $`r`$ and using §13.2 with $`n=1`$ proves

```math
\begin{aligned}
T&\ge k-\log_2 24,\\
TD_T&\ge\frac{(k-\log_2 24)^2}{(1+a)\ln4}.
\end{aligned}
```

The numerator before squaring is positive for $`k\ge6`$. The cancellation of
$`r`$ explains the independence of the number of borrowed wires. The argument
includes $`b=0`$, when the determinant is a scalar, and $`a=0`$, when there is
nothing to discard.

**Why test the reference?** Applying Z to one half of a Bell pair preserves
both marginal states but makes the joint state orthogonal to the original.
Checking just the returned marginal cannot justify the matrix estimate in this
proof. The same joint estimate drives the typical-target argument below.

<a id="135-exact-return-and-a-column-of-the-density-matrix"></a>

## 13.5. Approximate return for typical targets

Suppose $`k\ge128n`$. For an output Z string $`P`$, put
$`z=\langle\psi|P|\psi\rangle`$. Exact return would give a scalar
correlation matrix, with the actual output expectation repeated on the
diagonal. Under our weaker test §13.3 gives only

```math
\begin{aligned}
 \|C-zI_r\|_{\rm F}&\le 2\epsilon\sqrt r,\\
 \|C\|_{\rm F},\ \|\sigma C\|_{\rm F}&\le\sqrt r .
\end{aligned}
```

**Claim.** If $`J/r\le k/64`$, there is a list of at most $`2^{k/2}`$
real numbers, depending only on $`k`$, that comes within $`4\epsilon`$
of every such $`z`$. The list works for all circuits and all workspace
allocations with this bound on $`J/r`$.

### A repeated root near the target

Each coefficient of $`p(X)=\det(XI_r-C)`$ is a signed sum of principal
minors. By §13.2 the same $`(\sqrt2)^J`$ clears them all. Multiplying
by the conjugate polynomial gives

```math
 F(X)=2^J p(X)(\sigma p)(X)\in\mathbb Z[X].
```

Indeed the product after clearing is invariant under $`\sigma`$ and
differs from $`F`$ by at most a sign. Write $`m=2r`$ and list the
roots $`\alpha_1,\ldots,\alpha_m`$ with multiplicity. Unitary Schur
triangularization bounds the sum of squared eigenvalue moduli by the
squared Frobenius norm, also for a nonnormal matrix. Applying this to
$`C,\sigma C`$ gives $`\sum_i|\alpha_i|^2\le m`$. Applying it to
$`C-zI_r`$ puts at least $`3r/4`$ roots of $`p`$ within $`4\epsilon`$
of $`z`$.

Repeated roots make an ordinary discriminant vanish. Instead shift one
copy of $`F`$ by an indeterminate $`t`$. The
[Sylvester determinant](../REFERENCES.md#counting-and-arithmetic) has
integer coefficients and the product formula

```math
\begin{aligned}
 &\mathrm{Res}_X(F(X),F(X+t))\\
 &\quad=2^{2mJ}\prod_{i,j}(t+\alpha_i-\alpha_j).
\end{aligned}
```

Every equal pair contributes exactly one factor of $`t`$. The first
nonzero coefficient has absolute value at least one, so

```math
 \prod_{\alpha_i\ne\alpha_j}|\alpha_i-\alpha_j|\ge 2^{-4rJ}.
```

These are ordered pairs of indices, retaining all multiplicities.
If every root in the disk has multiplicity less than $`r/2`$, more
than $`r^2/8`$ ordered unequal pairs lie in the disk. Indeed, each of
at least $`3r/4`$ indices has more than $`r/4`$ partners of different
value there. Each such distance is at most $`8\epsilon`$. To bound the remaining factors, the average of
$`|\alpha_i-\alpha_j|^2`$ over all pairs is at most two, by expanding
the square. By the arithmetic–geometric mean inequality,

```math
 \prod_{i,j}\sqrt{1+|\alpha_i-\alpha_j|^2}
 \le 3^{m^2/2}\lt 2^{4r^2}.
```

These factors are all at least one. Thus
$`2^{-4rJ}\le 2^{4r^2}(8\epsilon)^{r^2/8}`$, impossible since
$`4-(k-3)/8\lt-k/16`$ for $`k\ge128`$ and $`J/r\le k/64`$.
Some root in the disk therefore has multiplicity $`u\ge r/2`$.

### From one root to a short list

Let $`g`$ be its primitive integer minimal polynomial with positive
leading coefficient. By Gauss's lemma $`g^u`$ divides $`F`$ in
$`\mathbb Z[X]`$. Thus $`\deg g\le m/u\le4`$ and its leading coefficient
is at most $`2^{J/u}\le2^{k/32}`$. Every conjugate also occurs at least
$`u`$ times, so its modulus is at most $`\sqrt{m/u}\le2`$. Expanding
the factors bounds each coefficient by $`3^4\,2^{k/32}`$.

Take real parts of all roots of all nonconstant integer polynomials
satisfying these degree and coefficient bounds. There are at most

```math
 4(163\cdot 2^{k/32})^5\le 2^{42+5k/32}\le 2^{k/2}
```

list entries. Taking a real part preserves the required accuracy, proving
the claim.

### The Haar probability

The $`N-1`$ nonidentity Z expectations and the known identity expectation
one are the Walsh transform of the probabilities $`p_x=|\psi_x|^2`$.
The inverse averages signed terms. Choosing one list entry for each
nonidentity expectation thus determines every $`p_x`$ to within
$`4\epsilon`$. No phase reconstruction is needed.

For complex Haar measure the first $`N-1`$ probabilities have density
$`(N-1)!`$ on the simplex. This follows by normalizing independent
exponentials, the squared moduli of complex Gaussian coordinates.
Each choice of list entries restricts the first $`N-1`$ coordinates
to a box of side $`8\epsilon`$. A union over these boxes gives probability
at most

```math
 (N-1)!\,(8\epsilon\,2^{k/2})^{N-1}
 \le 2^{-k(N-1)/4}.
```

Here $`n+3\le k/4`$. This one union covers all widths and splits into
initialized and borrowed work. Outside the exceptional set,
$`J/r>k/64`$. Section 13.2 and $`T\le qD_T`$ therefore give

```math
\begin{aligned}
T&=\Omega(k),\\
TD_T&=\Omega(k^2/(n+a)),\\
D_T&=\Omega(k/\sqrt{(n+a)q}).
\end{aligned}
```

For $`k\lt128n`$, §13.1 already gives $`T=\Omega(\sqrt{Nk})=\Omega(k)`$
and $`D_T\ge1`$. Since $`k/(n+a)`$ is bounded, these imply the same
three estimates. Intersecting the two high-probability sets proves
Theorem 5. A further union over all integers $`k\ge6`$ leaves exceptional
measure $`2^{-\Omega(N)}`$ as $`n`$ grows.

## 13.6. A limit of the minor bounds

Can the same denominator method force growing borrowed depth at error
$`1/64`$? For every target in sufficiently large dimension, there is a
unitary preparing it to this accuracy whose transfer matrix satisfies the
denominator allowances of a constant number of layers **at every minor
order**. We construct a witness to the inequalities. Its circuit depth
is unknown.

Let $`e_0`$ be the first basis vector. Choose a unit vector $`w`$ orthogonal
to both $`e_0`$ and the target $`\psi`$. The reflections
$`H_v=I-2vv^\dagger`$ with successive normals
$`(e_0-w)/\sqrt2`$ and $`(w-\psi)/\sqrt2`$ map $`e_0`$ to $`\psi`$,
including its phase.

**Round each normal.** Put $`q_0=\lceil(n+1)/2\rceil+30`$ and
$`\delta=2^{-q_0}`$. Among the $`2N`$ real coordinates reserve the four
smallest in absolute value. Round the others toward zero to multiples of
$`\delta`$. The missing squared norm is at most

```math
\mu=\frac{4}{2N}+2\sqrt{2N}\,\delta
```

by Cauchy–Schwarz, and it is a nonnegative integer times $`\delta^2`$.
Lagrange's four-square theorem lets us fill the reserved coordinates on
the same grid to reach unit norm. The distance to the original normal is
at most

```math
\sqrt{2N}\,\delta+\sqrt{2/N}+\sqrt\mu\lt2^{-10}
```

for large $`n`$. Since $`\|H_v-H_{v'}\|\le4\|v-v'\|`$, the product
$`W`$ of the rounded reflections gives vector error below $`1/64`$.

**Compare all minor orders.** The entries of $`2^{4q_0-2}W`$ are Gaussian
integers. The Pauli transfer of $`W\otimes I_b`$ is the transfer of $`W`$
tensored with identity, so $`2^{8q_0-4+n}`$ clears its denominators. Write
$`M`$ for this transfer and $`D=4^{n+b}`$ for its dimension. The two
reflections give $`\mathrm{rank}(W-I)\le2`$. Expanding
$`W\otimes\overline W-I`$ as two terms gives rank at most $`4N`$.
Thus $`\mathrm{rank}(M-I)\le r_0=4N\,4^b`$.

Expand any order-$`j`$ minor around the identity. Terms using more than
$`r_0`$ columns from $`M-I`$ vanish. Orthogonality gives the same bound for
the complementary minor of order $`D-j`$. The required exponent of
$`\sqrt2`$ is therefore at most

```math
(10n+488)\min\{j,r_0,D-j\}.
```

In the diagonal reduction of §13.2, take a layer of $`n`$ active sites
and sum the largest $`j`$ exponents. At least a fraction
$`4^{-\lceil n/4\rceil}/2`$ of the exponents are at least $`n/4`$.
Indeed, fix the first $`\lceil n/4\rceil`$ draws at one and take a
nonnegative remaining sum. This fraction exceeds $`r_0/D=4/N`$ for
large $`n`$. By symmetry, the sum of the largest $`j`$ exponents is at
least $`(n/4)\min\{j,r_0,D-j\}`$. Cauchy–Binet adds the allowances
under multiplication. A constant number of layers therefore covers
the whole profile. A stronger obstruction would need more information
than these denominator bounds alone.

[Next · What initialization buys](14-initialization.md)
