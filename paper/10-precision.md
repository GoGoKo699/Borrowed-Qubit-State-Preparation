# 10. State preparation at arbitrary precision

For [Theorem 5](02-results.md#26-precision-and-workspace) we reduce
preparation to **at most 139 layers of address-dependent rotations**
and at most 64 exact signs. These bounds are independent of the precision
$`k`$ and the borrowed budget $`B`$. Here a layer means one rotation
whose angle depends on a binary address. Its native T-depth will
depend on the synthesis of the whole table.

The first rotation and a Walsh transform create amplitudes large
enough at **every** address. The second rotation can then attenuate
each amplitude to its desired value, correcting its sign at the same
time. A common success amplitude lets us finish in 32 amplification
steps. The work that grows with precision in choosing the two filters
is classical.

## 10.1. From finite samples to block weights

Write $`N=2^n`$, $`k\ge6`$ and $`m=n+k+12`$. Suppose the supplied
vector $`y`$ has entries $`y_j=2^{-m}(a_j+i b_j)`$ for integers
$`a_j,b_j`$. Each real and imaginary component differs from that of
the unit target $`\psi`$ by at most $`2^{-m}`$. In particular,

```math
\begin{aligned}
\|y-\psi\|_2&\le\sqrt{2N}\,2^{-m}<1,\\
\phi&=y/\|y\|_2,\\
\|\phi-\psi\|_2&\le2\sqrt{2N}\,2^{-m}.
\end{aligned}
```

The last line follows from the reverse triangle inequality. We use
$`\phi`$ for the analysis. All numerical decisions can start from
the integers.

For $`n\le4`$ go directly to the rotation tree in §10.4 on all
$`n`$ bits. Otherwise reserve the last four outputs and put
$`p=n-4`$, $`D=2^p`$. Split $`\phi`$ into $`D`$ blocks of 16
entries. Let $`w_i`$ be the sum of $`a_j^2+b_j^2`$ in block $`i`$
and $`w_*=\sum_i w_i`$. Write

```math
\begin{aligned}
|\phi\rangle&=\sum_i \ell_i |i\rangle|\chi_i\rangle,\\
\ell_i&=\sqrt{w_i/w_*},\\
t_i&=2^{-m}\lfloor 2^m\ell_i\rfloor,\qquad
\rho=\|t\|_2 .
\end{aligned}
```

Here $`\chi_i`$ is the normalized block, with $`|0000\rangle`$
chosen for a zero block. Compute $`2^m t_i`$ as the integer square
root of $`\lfloor 2^{2m}w_i/w_*\rfloor`$. This rounds the norm of
block $`i`$ of $`\phi`$ down exactly, even at a grid point.

Since $`\|\ell-t\|_2\le\sqrt D\,2^{-m}`$ and $`\|\ell\|_2=1`$,

```math
\begin{aligned}
63/64&<1-\sqrt D\,2^{-m}\le\rho\le1,\\
\|t/\rho-\ell\|_2&\le2\sqrt D\,2^{-m}.
\end{aligned}
```

Attaching $`\chi_i`$ to each address preserves this last distance
by orthogonality. The estimate includes nonzero blocks whose weights
round to zero.

## 10.2. A bounded Walsh transform

Let $`F_{ij}=(-1)^{i\cdot j}`$ for binary indices, with the dot
product taken modulo two. This unnormalized Walsh matrix satisfies
$`F^2=DI`$. We need a finite, constructive version of
[Fourier majorization](../REFERENCES.md#walsh).

**Lemma.** For any power of two $`D`$ and nonnegative vector $`t`$
with $`\|t\|_2\le1`$ and entries in $`2^{-m}\mathbb Z`$,
$`m\ge0`$ integral, we can find $`h\in(2^{-m}\mathbb Z)^D`$ with

```math
\begin{aligned}
\|h\|_\infty&\le40,\qquad v=Fh/D,\\
|v_i|&\ge t_i\quad\text{for every }i.
\end{aligned}
```

The algorithm takes $`O((m+1)D\log(2D))`$ arithmetic operations
on integers of $`O(m+\log(2D))`$ bits.

### Choosing signs with a fourth-moment bound

We use the sign recursion of
[§3.2](03-state-preparation.md#32-the-prefix-and-its-equal-weight-approximation),
adapted there from the sign columns of
[Gosset, Kothari and Wu](../REFERENCES.md#gkw). For any real vector
$`u`$, choose signs $`s_i`$ so that, with $`\odot`$ denoting
entrywise multiplication,

```math
z=F(s\odot u),\quad
\frac1D\sum_j z_j^4\le3\|u\|_2^4 .
```

In dimension one take the positive sign. Otherwise sign and transform
the two halves recursively to obtain $`a,b`$ of length $`l=D/2`$.
Choose a shift $`c`$ satisfying

```math
\sum_j a_j^2 b_{j\oplus c}^2
\le \frac{\|a\|_2^2\|b\|_2^2}{l}.
```

The right side is the average over shifts. For a prefix $`c'`$
of length $`r`$, group the squares of $`a,b`$ by the first $`r`$
index bits and call the two lists of sums $`A',B'`$. Given that
prefix, the partner of each index is uniform in its paired group.
The conditional average is therefore

```math
\frac{2^r}{l}\sum_i A'_i B'_{i\oplus c'} .
```

Take the next bit giving the smaller average, breaking ties with zero.
Build all lists by pairwise addition from the leaves. The costs of
testing both extensions at each level sum to $`O(l)`$ by a geometric
series. Multiply the input signs of the right half by the character
$`(-1)^{i\cdot c}`$ to shift its transform. The new entries are
$`a_j\pm b_{j\oplus c}`$.

Let $`E_a=\|a\|_2^2/l`$ and $`E_b=\|b\|_2^2/l`$. These are the
squared norms of the two input halves. In the fourth-power expansion
the odd terms cancel. The shift bounds the mixed term, giving

```math
\begin{aligned}
\frac1D\sum_j z_j^4
&=\frac1l\sum_j(a_j^4+b_j^4)\\
&\quad{}+\frac6l\sum_j a_j^2 b_{j\oplus c}^2\\
&\le3E_a^2+3E_b^2+6E_a E_b\\
&=3\|u\|_2^4 .
\end{aligned}
```

This proves the sign bound in $`O(D\log(2D))`$ operations.

### Correcting the deficient coordinates

Start with $`h=v=0`$. At the beginning of round $`r=0,1,\ldots`$
put $`\delta=2^{-r}`$ and define

```math
\begin{aligned}
B_r&=\{i\mid |v_i|<(1+\delta)t_i\},\\
\beta_r&=\|t\odot\mathbf 1_{B_r}\|_2,\\
u&=3t\odot\mathbf 1_{B_r}.
\end{aligned}
```

Use the signs just constructed to form $`z`$. Clip each entry of
$`z`$ to $`[-20\delta,20\delta]`$, add the clipped vector to
$`h`$ and recompute $`v=Fh/D`$.

Without clipping the increment of $`v`$ would be $`s\odot u`$.
In round zero the resulting magnitudes would be $`3t_i`$. In later
rounds, even a correction of the opposite sign at a deficient index
would leave magnitude at least

```math
\begin{aligned}
3t_i-(1+\delta)t_i&=(2-\delta)t_i\\
&\ge(1+\delta)t_i,
\end{aligned}
```

since $`\delta\le1/2`$. Every other index already met the bound
and would stay unchanged. The difference between this threshold and
the next one lets us bound the norm of the weights that remain
deficient after clipping.

Write $`e`$ for the difference between the clipped and unclipped
updates of $`v`$. For $`x\ge0`$ and $`L>0`$, the inequality
$`(x-L)_+\le x^2/(4L)`$ follows from $`(x-2L)^2\ge0`$. By Walsh
orthogonality and the fourth-moment bound,

```math
\begin{aligned}
\|e\|_2^2
&=\frac1D\sum_j (|z_j|-20\delta)_+^2\\
&\le\frac{3\|u\|_2^4}{(80\delta)^2}.
\end{aligned}
```

For $`i\in B_1`$ we must have $`|e_i|>3t_i/2`$ in round zero.
Since $`\|u\|_2\le3`$, this gives

```math
\beta_1\le\tfrac23\|e\|_2
\le6\sqrt3/80<3/20 .
```

We claim $`\beta_r\le(3/5)4^{-r}`$ for every $`r\ge1`$. The
previous inequality starts the induction. At any such round each
$`i\in B_{r+1}`$ requires $`|e_i|>\delta t_i/2`$. Hence

```math
\begin{aligned}
\beta_{r+1}
&\le2\|e\|_2/\delta\\
&\le\frac{18\sqrt3}{80}\frac{\beta_r^2}{\delta^2}\\
&\le\frac{18\sqrt3}{80}(3/5)^2 4^{-r}\\
&<(3/5)4^{-(r+1)} .
\end{aligned}
```

The coefficient in the third line is below $`0.141<3/20`$.
After $`R=\lfloor m/2\rfloor+1`$ rounds, $`\beta_R<2^{-m}`$.
Every positive entry of $`t`$ is at least $`2^{-m}`$, and zero
entries never qualify. Thus $`B_R`$ is empty.

Finally $`\sum_{r\ge0}20\cdot2^{-r}=40`$. Every clipping threshold
used has denominator dividing $`2^m`$, so $`2^m h`$ and $`2^m Dv`$
are integral. Transforms and grouped sums add only $`O(\log(2D))`$
bits to their inputs, and the products have bounded degree.
Clearing denominators in the comparisons still gives
$`O(m+\log(2D))`$ bits. The sign recursion and a Walsh transform
per round give the claimed work bound. This proves the lemma.

## 10.3. Two filters and a common amplification angle

Return to $`n>4`$ and apply the lemma to the rounded weights $`t`$.
The first $`p`$ outputs hold the address. The next two outputs
record the two filter results. Keep the last two outputs free for
lookups. Put

```math
J=32,\quad \theta=\frac{\pi}{4J+2},\quad a=\sin\theta .
```

Use $`R_P(\alpha)=\exp(-i\alpha P/2)`$. In particular a Y rotation
through $`2\arccos c`$ has zero-to-zero entry $`c`$ for every
$`c\in[-1,1]`$, including negative values. Define the ideal
unitary $`L`$ on the first $`p+2`$ wires in chronological order.

1. Apply Hadamards to the address. At address $`j`$ rotate the first
   filter bit about Y with zero-to-zero entry $`h_j/40`$.
2. Apply Hadamards to the address again. With the first filter bit
   zero, the amplitude at $`i`$ is now $`(Fh)_i/(40D)=v_i/40`$.
3. At address $`i`$ rotate the second filter bit about Y with
   zero-to-zero entry $`40a\,t_i/(\rho v_i)`$ if $`t_i>0`$.
   Use entry zero whenever $`t_i=0`$, including when $`v_i=0`$.

The first entry is valid by the bound on $`h`$. For a positive
weight, $`|v_i|\ge t_i`$ guarantees a nonzero denominator and

```math
\begin{aligned}
\left|\frac{40a\,t_i}{\rho v_i}\right|
&\le \frac{40\cdot64}{63}\sin(\pi/130)\\
&<0.983 .
\end{aligned}
```

Let $`|o\rangle=|0^{p+2}\rangle`$ and let $`\Pi`$ project onto both
filter bits zero. The product of the two amplitudes gives

```math
\begin{aligned}
|g\rangle&=\sum_i (t_i/\rho)|i\rangle|00\rangle,\\
\Pi L|o\rangle&=a|g\rangle .
\end{aligned}
```

In particular the initial angle is independent of the target. Let
$`|d\rangle`$ be the normalized component of $`L|o\rangle`$ in
the complement of $`\Pi`$. To the initial state
$`L|o\rangle=\sin\theta\,|g\rangle+\cos\theta\,|d\rangle`$
apply $`J`$ iterations of

```math
Q=L(2|o\rangle\langle o|-I)L^\dagger(I-2\Pi).
```

In the ordered basis $`(|g\rangle,|d\rangle)`$ the rightmost
reflection negates the first coordinate and the other reflects about
$`L|o\rangle`$. Their product is

```math
\begin{pmatrix}
\cos(2\theta)&\sin(2\theta)\\
-\sin(2\theta)&\cos(2\theta)
\end{pmatrix}.
```

Thus each iteration adds $`2\theta`$ to the angle. At
$`(2J+1)\theta=65\pi/130=\pi/2`$ we obtain $`|g\rangle`$
with positive coefficient one.

Implement both signs by the exact query sequence in
[§3.1](03-state-preparation.md#31-signs-from-exact-lookup).
For $`I-2\Pi`$ negate labels with both filter bits zero. For
$`2|o\rangle\langle o|-I`$ negate the **complement** of the
all-zero label on the active wires. The last two outputs supply a
sign target and one lookup helper even when $`B=0`$. The 64 signs
use 128 scalar queries in total. Each completed sign restores both
wires exactly.

## 10.4. Writing the last four outputs

After ideal amplification all four reserved bits are zero. Write
the normalized block $`\chi_i`$ on them by the rotation tree of
[§3.4](03-state-preparation.md#34-writing-complex-suffixes-with-the-correct-phase),
using [uniformly controlled rotations](../REFERENCES.md#circuit-ingredients).
For $`n\le4`$ write $`\phi`$ on the entire register by the same
tree. The common scale cancels, so the raw input pairs suffice.

Read the bits from most to least significant, controlling each
rotation on every preceding bit. Until the final bit, let $`l,r`$
be the lengths of the left and right child subvectors. Apply
$`R_Y(2\,\mathrm{atan2}(r,l))`$. The cosine and sine of the
half-angle divide the parent amplitude in proportion to $`l,r`$.
Inductively each final pair carries its correct nonnegative weight
within the block.

For each pair of complex entries $`c_0,c_1`$ let $`\alpha_j=\arg c_j`$.
Apply in chronological order

```math
\begin{aligned}
&R_Z(-\alpha_0-\alpha_1),\\
&R_Y(2\,\mathrm{atan2}(|c_1|,|c_0|)),\\
&R_Z(\alpha_1-\alpha_0).
\end{aligned}
```

The first rotation contributes the common phase
$`e^{i(\alpha_0+\alpha_1)/2}`$. The last contributes opposite
half-differences, giving exactly $`e^{i\alpha_0}`$ and
$`e^{i\alpha_1}`$ on the two entries. Relative phases between
different pairs are therefore correct. Set $`\arg 0=0`$ and
$`\mathrm{atan2}(0,0)=0`$. These choices also give the zero basis
state for a completely zero block. Preserve the literal rotation
angles throughout. Reducing a controlled angle modulo $`2\pi`$
could change a relative sign.

The ideal output for $`n>4`$ is therefore

```math
\sum_i (t_i/\rho)|i\rangle|\chi_i\rangle .
```

Its distance from $`\phi`$ is exactly $`\|t/\rho-\ell\|_2`$.
The direct tree gives $`\phi`$ itself.

### Keeping one helper free

The final wire can help with every earlier lookup. For $`n\ge2`$
split each of the last three rotations before rounding. With all
earlier controls fixed, let $`\theta_0,\theta_1`$ be its angles at
the two values of the penultimate bit. Put

```math
\sigma=\frac{\theta_0+\theta_1}{2},\qquad
\Delta=\frac{\theta_0-\theta_1}{2}.
```

For $`C`$ a CNOT from the penultimate bit to the last, apply

```math
R_P(\sigma),\quad C,\quad R_P(\Delta),\quad C .
```

Since $`XPX=-P`$ for $`P=Y,Z`$, the net angle is $`\sigma+\Delta`$
or $`\sigma-\Delta`$ as required. Both tables omit the penultimate
wire, so it can help with each lookup and is restored before the
next CNOT. For $`n=1`$ use three unconditional rotations. The entire
tree thus needs at most $`3+2\cdot3=9`$ rotation layers.

## 10.5. Error on the full register

Allow operator error $`2^{-k-16}`$ per rotation layer, including
angle evaluation. For each word in [Section 11](11-rotations.md)
allow $`2^{-k-18}`$ each for numerical evaluation and synthesis.
The word and its adjoint together then fit the layer allowance.
An angle error of at most $`2^{-k-17}`$ radians suffices for the
numerical step since the norm change of a rotation is at most half
its angle change. For a tiny positive $`t_i`$ form the bounded ratio
$`t_i/v_i`$ from the exact integers in §10.2 before evaluating the
second filter. [§12.5](12-word-lookup.md#125-finite-inputs-and-the-gate-list)
gives the finite-precision details.

Within a table, distinct addresses give orthogonal sectors, so the
operator error is the maximum over the entries. Across layers, errors
add by telescoping a product of unitaries. Use the actual adjoint for
each inverse visit to $`L`$ and charge its error too. There are at
most

```math
2(2J+1)+9=139<2^8
```

rotation visits. Write $`U`$ for the resulting unitary on the outputs.
Combining the sample error, the change of block weights and the
rotation errors gives

```math
\begin{aligned}
\|U|0^n\rangle-\psi\|_2
&\le 2\sqrt{2N}\,2^{-m}\\
&\quad{}+2\sqrt D\,2^{-m}\\
&\quad{}+2^8\,2^{-k-16}\\
&<2^{-k}.
\end{aligned}
```

Omit the middle term for the direct tree. This comparison applies
the final tree to the whole amplified state. It includes any
residual amplitude outside the sector with both filter bits zero.

The signs restore their work exactly. Once each rotation table also
restores every helper on arbitrary inputs, composition gives
$`V=U\otimes I_b`$ on the entire space, including with a reference.
Outside the tables and scalar queries the construction uses
$`O(n)`$ elementary Cliffords. We next implement the tables with
the required exact return.

[Next · Rotations on borrowed qubits](11-rotations.md)
