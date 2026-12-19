# 3. State preparation without initialized ancillas

We adapt the sign-column, residual and amplification construction of
[Gosset, Kothari and Wu](../REFERENCES.md#gkw). The key is to use ten
qubits of the output twice. They first index a
uniform average of real vectors. One amplification step concentrates
that average on the all-zero suffix. We then use those same ten qubits
to carry the complex amplitudes within each block of the target state.
Any residual amplitude outside the all-zero suffix counts towards the
final vector error.

We prove the construction in [Theorem 1 of Section 2](02-results.md)
using the exact Boolean lookup of [Section 4](04-lookup.md).
For $`N=2^n`$ and any
unit vector $`|\psi\rangle\in\mathbb C^N`$, we will construct a
unitary on the output and borrowed registers such that

```math
V=U\otimes I_b,\qquad
\left\|U|0^n\rangle-|\psi\rangle\right\|_2<1/64.
```

The $`n`$ output qubits start in $`|0^n\rangle`$. No other qubit
requires initialization. The factorization holds on the whole input
space, including when the borrowed register is entangled with a
reference. [Section 8](08-counts.md) gives the simultaneous resource bounds
and proves the two worst-case count lower bounds.

## 3.1. Signs from exact lookup

For a predicate $`f`$, let $`X_f`$ be the exact query that adds
$`f(x)`$ modulo two into a target bit $`y`$ and restores every
helper. On an arbitrary borrowed target, apply in chronological order

```math
X_f,\quad Z_y,\quad X_f^\dagger,\quad Z_y.
```

The target returns to $`y`$ and the phase is
$`(-1)^{y\oplus f(x)}(-1)^y=(-1)^{f(x)}`$. This identity on every
basis vector proves the exact sign operation on arbitrary joint
inputs. Each diagonal sign, including the signs used in the reflections
below, costs two queries and two Z gates (four S gates). We may reuse
the target and the query helpers after the completed operation.

## 3.2. The prefix and its equal-weight approximation

Suppose first that $`n>10`$. Write $`M=2^{10}=1024`$ and
$`D=2^{n-10}`$. Split the target into a prefix of dimension $`D`$
and a suffix of dimension $`M`$ by setting

```math
\begin{aligned}
&|\psi\rangle=\sum_{x=0}^{D-1}|x\rangle|\psi_x\rangle,\\
&t_x=\|\psi_x\|_2,\qquad |t\rangle=\sum_x t_x|x\rangle .
\end{aligned}
```

The vector $`t`$ is real, nonnegative and has norm one. Our first
goal is $`v=|t\rangle|0^{10}\rangle`$. Once this is achieved,
each prefix with $`t_x>0`$ calls for the unit suffix vector
$`|\psi_x\rangle/t_x`$. Any unit vector suffices when $`t_x=0`$.

### A real column with positive overlap

Write $`H_D`$ and $`H_M`$ for the normalized Walsh matrices on the
prefix and suffix. Following [GKW](../REFERENCES.md#gkw), Lemma 3.2,
we use columns of the form

```math
a=B_2 H_D B_1 H_D|0^{n-10}\rangle ,
```

where each $`B_i`$ is a diagonal matrix of signs. The following
weaker overlap bound suffices and has an elementary proof.

For every real unit vector $`u`$ there is such a column with
$`\langle u,a\rangle\ge1/\sqrt3>0.57`$. Indeed, take independent
uniform signs $`\sigma_i`$ and set $`X=\sum_i\sigma_i u_i`$.
Expanding the moments and applying Hölder's inequality gives

```math
\begin{aligned}
&\mathbb E X^2=1,\qquad \mathbb E X^4=3-2\sum_i u_i^4\le3,\\
&1\le(\mathbb E|X|)^{2/3}(\mathbb E X^4)^{1/3}.
\end{aligned}
```

Thus $`\mathbb E|X|\ge1/\sqrt3`$. For a uniform random sign
diagonal $`B_2`$, each entry of $`H_D B_2 u`$ has the distribution
of $`X/\sqrt D`$. Some choice of $`B_2`$ therefore satisfies
$`\|H_D B_2 u\|_1\ge\sqrt{D/3}`$. Choose the signs of $`B_1`$
to match these entries, breaking ties arbitrarily. Symmetry of
$`H_D`$ gives $`\langle u,a\rangle=\|H_D B_2 u\|_1/\sqrt D`$.

### Why 1024 columns suffice

Set $`r_0=Mt/2`$. At step $`j`$, subtract a unit column $`a_j`$
with $`\langle r_j,a_j\rangle\ge0.57\|r_j\|_2`$ and put
$`r_{j+1}=r_j-a_j`$. When the residual vanishes any column works.
Writing $`x=\|r_j\|_2`$ and $`x'=\|r_{j+1}\|_2`$ gives

```math
(x')^2\le x^2+1-1.14x.
```

For $`x\ge8`$ the right side is at most $`(x-0.52)^2`$.
For $`x\ge2`$ it is at most $`(x-0.32)^2`$. For $`1<x<2`$
the squared norm drops by at least $`0.14`$. Finally, the quadratic
is convex and at most one at both endpoints of $`[0,1]`$, so the
unit ball is invariant.

Starting from $`\|r_0\|_2=512`$, the respective step counts to
reach radii eight, two and one are bounded in total by

```math
\begin{aligned}
&\left\lceil\frac{512-8}{0.52}\right\rceil+\left\lceil\frac{8-2}{0.32}\right\rceil+\left\lceil\frac{4-1}{0.14}\right\rceil\\
&=970+19+22=1011\le M .
\end{aligned}
```

Continue to exactly $`M`$ steps. The residual bound gives

```math
\left\|\frac1M\sum_{j=0}^{M-1}a_j-\frac t2\right\|_2
=\frac{\|r_M\|_2}{M}\le\frac1M .
```

The equal weights allow us to prepare and recombine the branch index
with Hadamards alone.

## 3.3. One amplification step with the full error retained

For $`i=1,2`$, combine the signs $`B_{i,j}`$ of all columns into a
single diagonal $`\mathcal B_i`$ on the output. Its entry at
$`(x,j)`$ is $`(B_{i,j})_{xx}`$. Each diagonal requires just one
sign operation on an $`n`$-bit address. With matrices acting from
right to left, define

```math
\begin{aligned}
A&=(I_{\rm pre}\otimes H_M)\,\mathcal B_2(H_D\otimes I_{\rm suf})\\
&\quad{}\times \mathcal B_1(H_D\otimes I_{\rm suf})(I_{\rm pre}\otimes H_M).
\end{aligned}
```

Before the last suffix Hadamards the state is
$`M^{-1/2}\sum_j a_j\otimes|j\rangle`$. Write

```math
\begin{aligned}
g&=A|0^n\rangle,\\
\Pi&=I_{\rm pre}\otimes |0^{10}\rangle\langle0^{10}|,\\
z&=\Pi g=\left(\frac1M\sum_j a_j\right)\otimes|0^{10}\rangle.
\end{aligned}
```

Then $`\delta=\|z-v/2\|_2\le1/M`$. Apply $`I-2\Pi`$ followed by
$`2gg^\dagger-I=A(2|0^n\rangle\langle0^n|-I)A^\dagger`$.
The former negates the suffix-zero sector. The middle sign of the
latter negates every nonzero output label. The actual inverse of
$`A`$ is used. Since $`g^\dagger z=\|z\|_2^2`$, the resulting
vector is exactly

```math
\begin{aligned}
w&=(2gg^\dagger-I)(I-2\Pi)g\\
&=2z+(1-4\|z\|_2^2)g .
\end{aligned}
```

We have $`|\|z\|_2-1/2|\le\delta`$ and
$`\|z\|_2+1/2\le1+\delta`$. Consequently

```math
\|w-v\|_2
\le 2\delta+4\delta(1+\delta)\le7\delta\le7/1024 .
```

This estimate includes every suffix sector. We never measure the
index, discard a branch or assume that the suffix has been reset.

## 3.4. Writing complex suffixes with the correct phase

The next step applies a unitary $`W`$ on the output, conditioned on
the prefix. Each condition uses a Boolean lookup. We need a constant
number of predicates independent of $`D`$, even if every prefix
requires a different suffix vector.

Every unit vector in $`\mathbb C^M`$ is the first column of a special
unitary. Extend it to an orthonormal basis and adjust the phase of
another column to set the determinant to one. The phase of the chosen
column matters because the different prefixes occur in superposition.

### Conditional Pauli rotations

Given a traceless Hermitian Pauli $`P`$ on the suffix, choose a
traceless Hermitian Pauli $`Q`$ anticommuting with it. A single-site
Pauli at any nonidentity factor of $`P`$ suffices if the two local
factors anticommute. Let $`Q_f`$ act by $`Q`$ on prefixes satisfying
$`f`$ and by the identity elsewhere. Obtain this exactly by querying
$`f`$ into the chosen suffix wire and conjugating that X by a local
Clifford. The suffix wire can have arbitrary input.

With $`R=\exp(i\theta P/2)`$, consider the word

```math
R Q_f R^\dagger Q_f.
```

On a false prefix this is the identity. On a true prefix
$`Q R^\dagger Q=R`$, so the word applies $`\exp(i\theta P)`$.
If the suffix synthesis of $`R`$ yields a unitary $`\widetilde R`$
with $`\|\widetilde R-e^{i\alpha}R\|_{\rm op}\le\epsilon`$, use
its actual adjoint in the same word. The phase cancels. The false
action remains exactly the identity and the true action has operator
error at most $`2\epsilon`$ by the triangle inequality. This converts
projective synthesis on the suffix into an approximation with the
required relative phases between prefixes.

### Density on the fixed suffix

For completeness, we give a density argument for the gate set of
[Boykin et al.](../REFERENCES.md#circuit-ingredients). The words $`HTH`$ and $`T`$ realize, up to phase, the single-qubit
rotations by $`\pi/4`$ about the X and Z axes. Their product has an
$`\mathrm{SU}(2)`$ lift with trace
$`2\cos^2(\pi/8)=1+1/\sqrt2`$. Its field norm in
$`\mathbb Q(\sqrt2)`$ is $`1/2`$, so this trace is not an algebraic
integer. A projectively finite-order rotation would have a lift whose
eigenvalues are roots of unity, with algebraic-integer trace. Hence
the powers of the product are dense in the rotation circle about its
axis. A Clifford conjugation gives a nonparallel axis. The two
infinitesimal rotations and their commutator span the rotation Lie
algebra, so the closed subgroup containing both circles is the whole
connected rotation group. This gives projective one-qubit density.

CNOTs can spread a single X to any nonempty support and local
Cliffords turn its factors into the desired Pauli factors. Hence the
same density supplies $`R`$ up to phase on the suffix without any
extra wire. For any special unitary, write it as $`e^{iL}`$ with
$`L`$ Hermitian. The trace of $`L`$ is an integral multiple of $`2\pi`$.
Subtract that multiple from one eigenvalue of $`L`$ to make $`L`$
traceless without changing the exponential. Expand the resulting
matrix in traceless Hermitian Paulis.
The finite-dimensional product formula expresses the unitary to
arbitrary accuracy as a finite product of their rotations. Each
rotation admits the conditional construction above, with errors
summed over the finitely many factors.

### A finite family of prefix predicates

By compactness of the unit sphere, fix a finite collection of the
resulting conditional words whose true first columns form a strict
$`1/256`$-net in vector norm. Each false action is exactly identity.
Since $`M`$ and the precision are fixed, the number of words and the
number of suffix gates and lookup calls in each are absolute constants.
The cost of each lookup depends on the prefix length.

Assign each nonzero block to one word whose first column approximates
$`|\psi_x\rangle/t_x`$ within $`1/256`$. Assign zero blocks arbitrarily.
For each word use the predicate that the prefix was assigned to it.
Apply all words in sequence to obtain $`W`$. Exactly one word is active
on any given prefix. If $`u_x`$ is its true first column, orthogonality
of the prefix labels gives

```math
\begin{aligned}
\|Wv-|\psi\rangle\|_2^2&=\sum_x\|t_xu_x-|\psi_x\rangle\|_2^2\\
&<\frac{1}{256^2}\sum_x t_x^2=\frac{1}{256^2}.
\end{aligned}
```

Unitarity of $`W`$ transports the earlier error without increasing it.
Thus the actual output obeys

```math
\begin{aligned}
&\|Ww-|\psi\rangle\|_2\\
&\le\|w-v\|_2+\|Wv-|\psi\rangle\|_2\\
&<\frac7{1024}+\frac1{256}=\frac{11}{1024}<\frac1{64}.
\end{aligned}
```

For $`1\le n\le10`$, use the same fixed-dimensional construction on
all output wires with an always-true predicate. The corresponding
controlled X is simply X. There are only ten such dimensions to
consider, each at least two.

## 3.5. Selection and resource accounting

The finite suffix lists may be fixed once. To find them constructively,
round each real and imaginary coordinate on the unit sphere to a
dyadic grid in $`[-1,1]`$ of spacing at most $`1/(1024\sqrt{2M})`$ and normalize
the nonzero grid vectors. Rounding moves a point by at most
$`1/2048`$ and normalization at most doubles this error. Enumerate
finite products of the conditional words above and certify a true
first column within $`1/1024`$ of each mesh point. The search terminates
by density and gives more than the required margin. The same argument
works in the smaller dimensions.

For computable target amplitudes, enumerate the finite sign tables
and prefix assignments for the given $`n`$. Refine the final vector
error estimates for all candidates in parallel until one is certified
strictly below $`11/1024`$. The slack just proved guarantees termination.
This procedure avoids deciding whether any computed amplitude is
exactly zero. It gives no useful bound on classical running time.

The prefix circuit uses three occurrences of $`A`$ or its adjoint
and two further signs. This costs sixteen scalar queries, each on at
most $`n`$ address bits. The suffix adds a constant number of queries
and fixed suffix gates. Outside the queries the whole circuit uses
$`O(n)`$ Cliffords and $`O(1)`$ T gates. One pool of borrowed helpers
and a separate borrowed sign target suffice because each completed
query restores its helpers and each completed sign restores its target.
The equality $`V=U\otimes I_b`$ follows by composition on the full
space. Only the state approximation contributes error.

Substituting the lookup bounds gives $`T,b=O(\sqrt N)`$ and
$`D_T=2^{O(\sqrt{\log\log(n+4)})}`$. The elementary gate count
$`G+T=O(N/n)`$ and optimality of both counts are established in
[Section 8](08-counts.md).

[Next · Exact coherent Boolean lookup](04-lookup.md)
