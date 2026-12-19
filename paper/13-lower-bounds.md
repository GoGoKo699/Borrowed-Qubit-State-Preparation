# 13. Lower bounds and approximate return

How can a depth bound depend only on the number of initialized wires when the
number of borrowed wires is unlimited? An output expectation occurs in a whole
matrix of correlations with the borrowed register. The larger that register
is, the larger the matrix we can test. Taking its determinant offsets the
extra gates that fit in a wide T layer.

We prove the converse of [Theorem 5](02-results.md#26-precision-and-workspace)
and the lower bound in
[Theorem 6](02-results.md#27-the-cost-of-initialization). The latter needs
only §§13.2–13.4. It uses a single specified input and target, with no
counting of states.

## 13.1. Counting at every width

Put $`A=Nk`$, $`q=n+B`$, $`W_k=\min(q,\sqrt A)`$ and $`\epsilon=2^{-k}`$.
Allow every auxiliary wire to start in zero and all helpers to be discarded.
This also tests a circuit that returns borrowed wires exactly, since zero is a
legal borrowed input. Measure output error by trace distance, half the trace
norm of the difference of density matrices. Vector error at most $`\epsilon`$
suffices for this test.

A ball of pure states of trace radius $`u`$ about a fixed ray has Haar
probability $`u^{2(N-1)}`$. The squared overlap has the
$`\mathrm{Beta}(1,N-1)`$ distribution. If any pure state lies within
$`\epsilon`$ of a given mixed output, all such states lie within $`2\epsilon`$
of that one. A record specifying the output therefore succeeds on a set of
measure at most

```math
(2\epsilon)^{2(N-1)}\le 2^{-5A/6}
```

for $`k\ge6`$. The two descriptions of
[§8.9](08-counts.md#89-a-common-hard-target-across-budgets) determine every
output Pauli expectation even when auxiliary wires are traced out.

* For $`q\le\sqrt A`$, move the Clifford gates to the end. Record the signed
  Paulis of the $`t`$ rotations, then the inverse Clifford images of the
  $`2n`$ output generators. Allowing up to $`t`$ rotations costs at most
  $`1+(2q+1)(t+2n)`$ bits. Idle wires pad a smaller circuit to width $`q`$.
* For all larger widths together, record pairwise commutation bits, a binary
  basis of the kernel of the X masks, and the phase on the zero input of each
  ordered basis product. Outside the kernel the expectation vanishes. Inside,
  multiply diagonal basis products and use the commutation bits to restore the
  chosen order. These $`O((t+2n)^2)`$ bits suffice independently of width.

The first record has fewer than $`A/2`$ bits for $`t\le cA/q`$, and the second
for $`t\le c\sqrt A`$, with $`c>0`$ small and $`A`$ large. Here
$`n/\sqrt A=o(1)`$ uniformly as $`A\to\infty`$.

For $`s`$ elementary gates, record the word in $`O((s+1)\log(q+2))`$ bits at
small widths. At large widths rename auxiliary wires by first use. At most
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
proof. The general Haar argument below still uses exact return.

## 13.5. Exact return and a column of the density matrix

Now let $`n`$ vary. For the preparation input assume that
$`F|w\rangle=|\chi\rangle|w\rangle`$ for every borrowed input and one fixed
vector on output and initialized helpers. This follows from the full return
condition in [Section 2](02-results.md). Let $`\rho_0`$ be the reduced output
after discarding the helpers. For every output Pauli $`P`$ the matrix in §13.3
is exactly

```math
C=zI_r,\qquad z=\mathrm{Tr}(P\rho_0).
```

The lemma gives $`\pi_2^J z^r\in\mathbb Z[\sqrt2]`$, hence
$`\pi_2^m z\in\mathbb Z[\sqrt2]`$ for $`m=\lfloor J/r\rfloor`$. To see the
rounding, for nonzero $`z=u+v\sqrt2`$ with dyadic $`u,v`$ use

```math
\begin{aligned}
\nu(z)&=\nu_2(z\,\sigma z)\\
&=\min\{2\nu_2(u),1+2\nu_2(v)\}.
\end{aligned}
```

Here $`\nu_2`$ is the exponent of two, with value $`+\infty`$ at zero. When
both terms are nonzero, the two valuations in $`u^2-2v^2`$ have opposite
parity. Thus $`\nu`$ is integer-valued, is additive on products, equals one on
$`\pi_2`$ and is nonnegative exactly on the integral elements of this ring.
The assertion for zero is immediate.

Expand each matrix unit in the Pauli basis. Each real and imaginary part of a
density entry belongs to

```math
2^{-n}\pi_2^{-m}\mathbb Z[\sqrt2].
```

Both embeddings are bounded by one because the conjugate circuit is unitary
too. If $`m\le m_0=\lfloor k/16\rfloor`$, use the common finer lattice with
exponent $`m_0`$. Adding and subtracting the two embeddings shows that both
integer coordinates have magnitude at most $`2^{n+m_0/2}`$.

For $`k\ge64n`$, take $`j`$ maximizing $`|\psi_j|`$ for the target. Trace
distance at most $`\epsilon`$ implies operator norm error at most $`\epsilon`$
because the difference of density operators is traceless Hermitian. Thus
$`\rho_0|j\rangle`$ is within $`\epsilon`$ of
$`\overline{\psi_j}|\psi\rangle`$, whose length is at least $`1/\sqrt N`$.
Normalizing the column recovers a ray within trace distance
$`2\sqrt N\,\epsilon`$. This holds even for a mixed output.

The index and that column cost at most

```math
n+2N(m_0+2n+4)<Nk/2
```

bits. Each recovered ray covers a cap of mass at most $`2^{-N(k-1-n/2)}`$. One
union bound suffices for every width and every split into initialized and
borrowed work, since the lattice depends only on $`n,k`$. Thus outside a set
of measure $`2^{-\Omega(Nk)}`$ we have $`m=\Omega(k)`$. Using §13.2 and
$`T\le qD_T`$ gives

```math
\begin{aligned}
T&=\Omega(k),\\
TD_T&=\Omega(k^2/(n+a)),\\
D_T&=\Omega(k/\sqrt{(n+a)q}).
\end{aligned}
```

For $`k<64n`$ these orders follow from §13.1 since $`\sqrt{Nk}=\Omega(k)`$ and
$`D_T\ge1`$. Intersecting the two high-probability sets proves Theorem 5. For
growing $`n`$ a further union over all integers $`k\ge6`$ leaves exceptional
measure $`2^{-\Omega(N)}`$.

[Next · What initialization buys](14-initialization.md)
