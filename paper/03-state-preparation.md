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

Let $`S=2^{n+15}`$ and $`\varepsilon=2^{-15}`$. The input gives
integer pairs $`(a_j,b_j)`$ such that each component of
$`y_j=(a_j+i b_j)/S`$ differs from the corresponding real
or imaginary part of the target by at most $`1/S`$. Thus $`\|y-\psi\|_2\le\sqrt{2N}/S\le\varepsilon`$.
For the analysis put $`\phi=y/\|y\|_2`$. By the reverse triangle
inequality, $`\|\phi-\psi\|_2\le2\varepsilon`$. We need never compute
a normalized complex amplitude.

Use $`s=\min(n,10)`$ suffix bits with external workspace. To work
on the outputs alone use $`s=\min(n,12)`$, reserving the last two
wires during this step. Write $`p=n-s`$, $`D=2^p`$ and $`M=1024`$.
Split $`\phi`$ into blocks,

```math
\begin{aligned}
|\phi\rangle&=\sum_{x=0}^{D-1}|x\rangle|\phi_x\rangle,\\
t_x&=\|\phi_x\|_2,\qquad |t\rangle=\sum_x t_x|x\rangle .
\end{aligned}
```

The vector $`t`$ is real, nonnegative and has norm one.
If $`p=0`$, skip to §3.4 with one block and no prefix error.
Otherwise first prepare
$`v=|t\rangle|0^{10}\rangle`$ approximately on the first $`p+10`$
outputs. We suppress any reserved pair until §3.4. For each block
let $`w_x`$ be its sum of integer squares and $`w_*=\sum_x w_x`$. Use

```math
q_x=\frac{\lfloor S\sqrt{w_x/w_*}\rfloor}{S}.
```

An integer square root of $`\lfloor S^2w_x/w_*\rfloor`$ gives the
numerator. Then $`\|q\|_2\le1`$ and
$`\|q-t\|_2\le\sqrt D/S\le\varepsilon`$.

### Deterministic choice of a real column

Let $`H_D`$ be the normalized Walsh matrix. We use the columns of
[GKW](../REFERENCES.md#gkw), Lemma 3.2,

```math
a=B_2 H_D B_1 H_D|0^p\rangle ,
```

where each $`B_i`$ is a diagonal matrix of signs. Given a real
residual $`u`$, we choose a column with
$`\langle u,a\rangle\ge\|u\|_2/\sqrt3`$. The algorithm first selects
$`B_2`$ so that $`z=H_D B_2 u`$ satisfies

```math
\sum_j z_j^4\le\frac3D\|u\|_2^4 .
```

At $`D=1`$ use a positive sign. Otherwise put $`D=2h`$, split $`u`$ into
two halves and recursively sign and transform them to $`A,B`$. Write
$`a_0=\|A\|_2^2`$ and $`b_0=\|B\|_2^2`$. Choose a binary shift $`t'`$ with

```math
\sum_j A_j^2 B_{j\oplus t'}^2\le a_0 b_0/h.
```

The right side is the average over shifts. Fix the shift bits from
most to least significant. At prefix length $`\ell`$ sum the squared
entries of each vector in buckets indexed by the first $`\ell`$
bits of $`j`$. Denote the sums by $`A'_i,B'_i`$. For shift prefix $`c`$
the conditional average is

```math
(2^\ell/h)\sum_i A'_i B'_{i\oplus c}.
```

Within each paired bucket the partner of a fixed index is uniform.
Choose the next bit giving the smaller average, using zero on a tie.
Building the bucket sums by pairwise addition and testing both
extensions at each level costs $`O(h)`$ operations in all.

Multiply the right input signs by the character
$`(-1)^{i\cdot t'}`$. This shifts $`B`$ to $`B_{j\oplus t'}`$ in the
Walsh transform. The resulting full transform consists of sums and
differences divided by $`\sqrt2`$. Its fourth moment obeys

```math
\begin{aligned}
\sum_j z_j^4
&=\tfrac12\sum_j(A_j^4+B_j^4)\\
&\quad{}+3\sum_j A_j^2 B_{j\oplus t'}^2\\
&\le \frac{3}{2h}(a_0+b_0)^2 .
\end{aligned}
```

This closes the induction. Hölder gives
$`\|z\|_2^3\le\|z\|_1\|z\|_4^2`$. Match the signs of $`B_1`$ to $`z`$,
choosing $`+1`$ at zeros. Symmetry of $`H_D`$ yields

```math
\langle u,a\rangle=\|z\|_1/\sqrt D
\ge\|u\|_2/\sqrt3 .
```

The zero residual also satisfies the inequality. The recursion and
one final Walsh transform cost $`O(D\log(2D))`$ arithmetic operations
per column. No random signs are needed.

### Why 1024 columns suffice

Set $`r_0=Mq/2`$. At step $`j`$, subtract a unit column $`a_j`$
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

Starting from $`\|r_0\|_2\le512`$, the respective step counts to
reach radii eight, two and one are bounded in total by

```math
\begin{aligned}
&\left\lceil\frac{512-8}{0.52}\right\rceil+\left\lceil\frac{8-2}{0.32}\right\rceil+\left\lceil\frac{4-1}{0.14}\right\rceil\\
&=970+19+22=1011\le M .
\end{aligned}
```

Continue to exactly $`M`$ steps. The residual bound gives

```math
\left\|\frac1M\sum_{j=0}^{M-1}a_j-\frac q2\right\|_2
=\frac{\|r_M\|_2}{M}\le\frac1M .
```

The equal weights allow us to prepare and recombine the branch index
with Hadamards alone. For exact selection use the integer residual
$`DSr_j`$. Each $`Da_j`$ is integral by the two Walsh factors. The
common scale in each half cancels in shift comparisons, so all
transforms can use unnormalized sums and differences. Even before
using the progress bound, there are only $`M`$ subtractions of
columns with entries of magnitude at most one. All residuals,
transform entries, bucket sums and products have $`O(n)`$ bits.

## 3.3. One amplification step with the full error retained

For $`i=1,2`$, combine the signs $`B_{i,j}`$ of all columns into a
single diagonal $`\mathcal B_i`$ on the output. Its entry at
$`(x,j)`$ is $`(B_{i,j})_{xx}`$. Each diagonal requires just one
sign operation on a $`(p+10)`$-bit address. Let $`H_M`$ act on the
ten index bits. With matrices acting from right to left, define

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
g&=A|0^{p+10}\rangle,\\
\Pi&=I_{\rm pre}\otimes |0^{10}\rangle\langle0^{10}|,\\
z&=\Pi g=\left(\frac1M\sum_j a_j\right)\otimes|0^{10}\rangle.
\end{aligned}
```

Then $`\delta=\|z-v/2\|_2\le1/M+\varepsilon/2=65/65536`$.
Apply $`I-2\Pi`$ followed by $`2gg^\dagger-I`$. The latter is
$`A(2|0\rangle\langle0|-I)A^\dagger`$, where the ket denotes all
$`p+10`$ active bits at zero.
The former negates the suffix-zero sector. The middle sign of the
latter negates every nonzero active label. The actual inverse of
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
\begin{aligned}
\|w-v\|_2&\le 2\delta+4\delta(1+\delta)\\
&\le7\delta\le455/65536 .
\end{aligned}
```

This estimate includes every suffix sector. We never measure the
index, discard a branch or assume that the suffix has been reset.

## 3.4. Writing complex suffixes with the correct phase

The ideal suffix circuit sends $`|x\rangle|0^s\rangle`$ to
$`|x\rangle|\phi_x\rangle/t_x`$ whenever $`t_x>0`$. At zero blocks
use the zero basis vector. This step includes any reserved pair.
The construction uses uniformly controlled rotations as in
[Möttönen et al.](../REFERENCES.md#circuit-ingredients).
Write $`R_P(\theta)=\exp(-i\theta P/2)`$.

### A tree of rotations

Read the suffix bits from left to right. At each of the first
$`s-1`$ bits, condition on all preceding bits. If the left and right
child subvectors have lengths $`l,r`$, apply $`R_Y(2\,\mathrm{atan2}(r,l))`$.
Here $`\mathrm{atan2}(y,x)`$ means the argument of $`x+iy`$,
with value zero at the origin. The cosine and sine of the half-angle
give the child lengths divided by the parent length. Induction
therefore puts the correct real weight at each pair of leaves.

At the last bit let $`a,b`$ be the two complex entries under that
address. Apply, in chronological order,

```math
\begin{aligned}
&R_Z(-\arg a-\arg b),\\
&R_Y(2\,\mathrm{atan2}(|b|,|a|)),\\
&R_Z(\arg b-\arg a).
\end{aligned}
```

Use $`\arg 0=0`$. The two resulting phases are $`e^{i\arg a}`$ and
$`e^{i\arg b}`$, so each nonzero pair has the desired normalized
column, including its overall phase relative to other pairs.
For these computations the common input scale cancels.

**Freeing a helper on the final bit.** On the outputs alone, the
last rotation would use all other wires as its address. For $`n\ge2`$,
split each of the final three rotations before rounding. If the
angles for penultimate bit zero and one are $`\theta_0,\theta_1`$,
form $`\sigma=(\theta_0+\theta_1)/2`$ and
$`\Delta=(\theta_0-\theta_1)/2`$. Apply

```math
R_P(\sigma),\quad C,\quad R_P(\Delta),\quad C,
```

where $`C`$ is CNOT from the penultimate to the last wire.
Since $`XPX=-P`$ for both axes, the two angles are recovered exactly.
Each rotation now depends only on the first $`n-2`$ bits. During
its lookup the penultimate wire can be borrowed. For $`n=1`$ the
rotations are unconditional. Thus there are at most twelve layers
of address-dependent rotations with a bank and seventeen on the
outputs alone. These are logical operations, each of which will
require several native T layers.

### From an angle to fifteen Boolean tables

Round the angles to the grid $`4\pi j/2^{15}`$ modulo $`4\pi`$.
Reducing modulo $`2\pi`$ would lose a relative sign. One truth table
per bit of $`j`$ selects a rotation about the same axis. For bit $`i`$
put $`\varphi=2\pi\,2^i/2^{15}`$ and let $`X_f`$ be lookup into the
rotation target. Use the matrix product

```math
U X_f U^\dagger X_f .
```

The false branch is exactly identity. On the true branch the
desired matrix $`R_P(2\varphi)`$ is $`(v_P\cdot\boldsymbol{\sigma})X`$,
where $`\boldsymbol{\sigma}=(X,Y,Z)`$ and

```math
\begin{aligned}
v_Z&=(\cos\varphi,\sin\varphi,0),\\
v_Y&=(\cos\varphi,0,-\sin\varphi).
\end{aligned}
```

Write $`UXU^\dagger=u\cdot\boldsymbol{\sigma}`$. The true operator
error equals $`\|u-v_P\|_2`$ since the square of the Pauli difference
is $`\|u-v_P\|_2^2 I`$. Every scalar phase of $`U`$ cancels.

The [fifteen fixed words](../preprocessing/axes.py) for the Z
rotations have at most 39 T or inverse T gates each. In the
linked list, X, Y and Z stand for rotations through $`\pi/4`$ about
those axes, in chronological order. Their words are respectively
`HTH`, `SSSHTHS` and `T`, up to scalar phase. A lowercase letter
reverses the angle by replacing T with its inverse. For the Y
rotations append $`HS^\dagger H`$ chronologically, which rotates
the axis about X by $`-\pi/2`$. In all thirty cases
$`\|u-v_P\|_2<2^{-18}`$. Here is a reproducible integer certificate
for this finite inequality.

1. Start at $`(1,0,0)`$ and read the expanded native word in time
   order. H sends $`(x,y,z)`$ to $`(z,-y,x)`$ and S to $`(-y,x,z)`$.
   T and its inverse replace the first two entries by
   $`(x\mp y,y\pm x)/\sqrt2`$.
2. Start the ideal cosine and sine at $`(-1,0)`$ for bit 14.
   For each lower bit use the positive square roots of
   $`(1+\cos\varphi)/2`$ and $`(1-\cos\varphi)/2`$, respectively.
3. Enclose every coordinate between multiples of $`2^{-128}`$,
   rounding outwards by integer division and integer square root.
   Sum the squares of the largest possible absolute differences
   over the three coordinates. The [certificate](../tests/test_axes.py)
   checks that each sum is below $`2^{-36}`$.

The same fifteen words suffice for every target and every $`n`$.

## 3.5. Selection and resource accounting

### Computing the grid indices

The [angle algorithm](../preprocessing/angles.py) uses only integer
operations. Sum squares from the leaves up. To evaluate an argument,
use exact comparisons for the quadrant, signs, and the smaller and
larger absolute components. Divide the smaller by the larger,
rounding down in units of $`1/F`$ for $`F=2^{52}`$. When the inputs are
lengths, take the integer square root of their squared ratio scaled
by $`F^2`$ and floored. This gives the same rounding without ever
dividing by a rounded small norm. Test a zero pair first.

For a ratio $`r>1/2`$ use
$`\arctan r=\pi/4-\arctan((1-r)/(1+r))`$, flooring once more.
Each ratio rounding changes the angle by at most one unit since
arctangent is 1-Lipschitz. On $`[0,1/2]`$ evaluate 24 terms of its
alternating series. The omitted tail is at most $`2^{-49}/49<1/F`$.
Generate successive odd powers by multiplying by $`r^2`$ with one
floor per step. The error in units satisfies
$`e_{j+1}\le e_j/4+1`$, hence $`e_j<4/3`$. Rounding each term down in
magnitude costs another unit. All terms together cost less than 56
units of rounding error.

Take $`\pi F`$ rounded to the nearest integer,
$`14148475504056881`$, as certified by
[Machin's formula](../tests/test_angles.py). Using this approximation
for $`\pi,\pi/2,\pi/4`$ with integer division costs under three more
units in total. Hence each argument costs less than $`64/F`$ in
absolute error. Sums, doubles and the optional half-sums and
half-differences cost at most $`129/F`$. Using the rounded value of
$`\pi`$ as the grid denominator moves an angle of magnitude at most
$`2\pi+129/F`$ by less than $`2/F`$ before rounding to the nearest
index. In particular the total pre-grid error is below $`2^{-22}`$
radians. This argument tolerates a change of nearest index at a tie.

### Error on the whole register

The operator error of a rotation is at most half its angle error.
Within a layer the controls form orthogonal sectors, so the maximum
error over addresses suffices. Add errors across bits and layers
by telescoping unitaries. For the implemented suffix $`W`$ and its
ideal version $`W_0`$,

```math
\begin{aligned}
\|W-W_0\|_{\rm op}
&\le17\left(\frac{\pi}{2^{15}}+2^{-23}+
\frac{15}{2^{18}}\right)\\
&<172/65536 .
\end{aligned}
```

Restore the implicit zeros on the reserved pair in $`v,w`$ if
present. For $`p=0`$ take $`v=w=|0^n\rangle`$. Since $`W_0v=\phi`$,

```math
\begin{aligned}
\|Ww-\psi\|_2
&\le\|w-v\|_2+\|W-W_0\|_{\rm op}\\
&\quad{}+\|\phi-\psi\|_2\\
&<\frac{455+172+4}{65536}<\frac1{64}.
\end{aligned}
```

The middle term is uniform even on tiny blocks. The first term
includes all leakage from amplification. Only state preparation
contributes error. Each query returns its work exactly, each sign
also returns its target, and all remaining gates act on the outputs.
Thus $`V=U\otimes I_b`$ on the entire input space.

### Number of queries and classical operations

The three occurrences of $`A`$ or its adjoint and the two reflection
signs cost sixteen scalar queries. Each logical rotation layer uses
at most thirty more. This gives at most **376 queries** with the
banked construction and **526 queries** in the output-only construction.
Constant predicates can be replaced by X or identity. Outside the
queries we use $`O(n)`$ elementary Cliffords and $`O(1)`$ T gates.

The [program generator](../preprocessing/prepare.py) makes all
target-dependent decisions. The sign algorithm takes
$`O(MD\log(2D))`$ arithmetic operations. The tree and its bit tables
take $`O(N)`$ further operations. All operands have $`O(n)`$ bits,
including sums of squares, so the bit cost is
$`N\,\mathrm{poly}(n)`$. [Section 8.10](08-counts.md#810-generating-the-native-gate-list)
includes the cost of compiling the lookups and scheduling the gates.

Substituting the lookup bounds gives $`T,b=O(\sqrt N)`$ and
$`D_T=2^{O(\sqrt{\log\log(n+4)})}`$. The elementary gate count
$`G+T=O(N/n)`$ and optimality of both counts are established in
[Section 8](08-counts.md).

[Next · Exact coherent Boolean lookup](04-lookup.md)
