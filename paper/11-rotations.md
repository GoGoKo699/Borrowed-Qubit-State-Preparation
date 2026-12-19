# 11. Rotations on borrowed qubits

[Section 10](10-precision.md) reduces state preparation to a constant
number of rotation tables and exact operations. Each table prescribes
$`R_P(\theta_x)=\exp(-i\theta_x P/2)`$ on a target qubit at address
$`x`$, with $`P=Y`$ or $`Z`$. We need operator error at most
$`2^{-k-16}`$ on each table and **exact return on all inputs** for
every borrowed qubit.

We first choose a short word for each address. At small width the
circuit reads one letter at a time. With more workspace it reads a
whole group of letters in a constant number of queries. The main
step is to implement the chosen word exactly on the subspace where
eight qubits called the **key** are zero. Conjugating a controlled X
then removes the condition on their initial state.

## 11.1. A fixed alphabet

In matrix order put $`R=THT`$ and define

```math
\begin{aligned}
A_1&=RXR^\dagger X\\
   &=\tfrac12 I+i(Y/\sqrt2+Z/2),\\
A_2&=HA_1H\\
   &=\tfrac12 I+i(X/2-Y/\sqrt2).
\end{aligned}
```

These algebraic matrices lie in $`\mathrm{SU}(2)`$. Multiplying gives
$`\mathrm{Tr}(A_1A_2)=3/2`$. If $`g=A_1A_2`$ had finite order,
its trace would be an algebraic integer, impossible for $`3/2`$.
Its powers are therefore dense in the circle of diagonal
determinant-one unitaries in its eigenbasis.

Conjugating this circle by $`A_1`$ gives a second axis. Indeed the
Pauli vectors of $`A_1,A_2`$ are nonparallel, so $`A_1`$ fails to
commute with $`g`$ and cannot fix its oriented axis. Its Bloch
rotation through $`2\pi/3`$ also cannot reverse the axis. The two
infinitesimal generators and their commutator span
$`\mathfrak{su}(2)`$. The closure is all of $`\mathrm{SU}(2)`$.

Apply the [spectral gap and covering theorems](../REFERENCES.md#rotation-synthesis)
of Bourgain and Gamburd and of Harrow, Recht and Chuang. The symmetric
walk on $`A_1,A_2`$ and their inverses has a gap at the top of the
spectrum on mean-zero functions. Including the identity with fixed
positive probability also bounds the spectrum away from $`-1`$.
Consequently every element of $`\mathrm{SU}(2)`$ has an approximating
word of length $`O(k)`$ at operator error
$`\eta=2^{-k-18}`$. The metric keeps the literal phase.
[Section 12](12-word-lookup.md) gives the classical search and
accounts for finite precision.

## 11.2. One letter at a time

Let $`X_f`$ add a predicate $`f(x)`$ into the target by an exact
XOR query. The product $`R X_f R^\dagger X_f`$ acts by $`A_1`$ when
$`f(x)=1`$ and by $`RR^\dagger=I`$ otherwise. The words for
$`R`$ and $`R^\dagger`$ together cost four T or inverse T gates
and two Hadamards. Surround
the product with Hadamards for $`A_2`$ and take actual adjoints for
the two inverses.

Pad the words with identities to one common length. At each position
use the four predicates for the four nonidentity letters. At most
one is true on any address. This costs at most eight scalar queries
and a constant number of local gates per position. With no address,
execute the fixed word directly.

Suppose $`B<C_0(n+2)`$ for a sufficiently large absolute constant
$`C_0`$. Choose words for the full rotations. Allow $`\eta`$ each
for evaluating the desired unitary and approximating the evaluated
unitary by a word. The error of the table is the maximum over its
addresses, at most $`2\eta`$.

Use the [one-helper query](08-counts.md#87-exact-lookup-with-one-borrowed-bit)
and the output allocation of Section 10. The helper returns before
its next use, including before each CNOT in the last rotation pair.
All $`O(k)`$ queries have at most $`n`$ address bits. Including
the constant number of sign operations and $`O(n+k)`$ local gates,
we obtain

```math
\begin{aligned}
T&=O(Nk/n),\\
S=G+T&=O(Nk/\log(n+2)),\\
D_T&=O(Nk/n^2).
\end{aligned}
```

Here $`N=2^n`$ absorbs each fixed polynomial in $`n`$ up to a
constant factor. Since $`q=n+B=\Theta(n)`$ and
$`W_k=\min\{q,\sqrt{Nk}\}=\Theta(n)`$, these are within the bounds
of [Theorem 5](02-results.md#26-precision-and-workspace).
For any fixed bounded range of $`n`$, the direct method costs
$`O(k)`$ at every budget.

## 11.3. Using a word for half the angle

At large width, paying $`O(\sqrt N)`$ T gates for a scalar query
at each position would give $`O(k\sqrt N)`$ T gates. To obtain the
joint bound in $`N`$ and $`k`$, choose one word $`U_x`$ for
$`Q_x=R_P(\theta_x/2)`$. Since $`XPX=-P`$,

```math
\begin{aligned}
Q_x X Q_x^\dagger X&=R_P(\theta_x),\\
\|U_x X U_x^\dagger X-R_P(\theta_x)\|
&\le 2\|U_x-Q_x\|.
\end{aligned}
```

Again allow $`\eta`$ for numerical evaluation and $`\eta`$ for
word synthesis. This gives table error at most
$`4\eta=2^{-k-16}`$. We will realize $`U_x X U_x^\dagger X`$
exactly, starting chronologically with its rightmost X.

Split each padded word into chunks of $`w\ge1`$ letters, padding
the last chunk as well. Fix a chunk and let $`D_x`$ be its actual
matrix. All calculations below use the entries of this matrix.
Thus splitting a word incurs no further approximation error.

## 11.4. A finite set of centers

The entries belong to $`\mathbb Z[i,\sqrt2,1/2]`$. Let $`\sigma`$
fix $`i`$ and negate $`\sqrt2`$. It commutes with complex
conjugation, so $`\sigma D_x`$ also lies in $`\mathrm{SU}(2)`$.
Partition each of the sixteen real coordinates of
$`(D_x,\sigma D_x)`$ in $`[-1,1]`$ into intervals of length
$`1/256`$, half open with the final endpoint included.

For each encountered box take as center $`C_x`$ the first shortest
alphabet word in that box, using a fixed letter order. The input
word witnesses termination. The number of boxes is finite, so the
maximum representative length over all boxes reached by words is
an absolute constant. Optionally choose $`C_x=I`$ whenever **both**
operator distances to the identity are below $`1/64`$. For any
$`D\in\mathrm{SU}(2)`$ the exact test uses

```math
\|D-I\|_{\rm op}^2=2-\mathrm{Tr}D,
```

since $`D+D^\dagger=(\mathrm{Tr}D)I`$.

Put $`R_x=C_x^\dagger D_x`$. In both embeddings the residual has
operator distance below $`1/64`$ from the identity. For a center in
the same box, the eight real coordinates of either matrix give

```math
\begin{aligned}
\|R_x-I\|_{\rm op}
&\le\|D_x-C_x\|_{\rm F}\\
&\le\sqrt8/256<1/64
\end{aligned}
```

and the same estimate after applying $`\sigma`$. For the optional
identity center the operator bound follows from the test itself.

**Why the distinction matters.** Take $`D_x=g^{113}`$ with $`g`$
from §11.1. Both embeddings have the same trace. Cayley–Hamilton
gives the following integer recurrence for
$`a_j=4^j\mathrm{Tr}(g^j)/2`$.

```math
\begin{aligned}
a_0&=1,\qquad a_1=3,\\
a_j&=6a_{j-1}-16a_{j-2}.
\end{aligned}
```

With $`d=4^{113}`$ and $`u=2(d-a_{113})`$, iteration gives
$`8d<256^2 u`$ and $`64^2u<d`$. Thus the operator distance in
either embedding is $`\sqrt{u/d}\approx0.012439`$. The identity
passes the test even though this distance exceeds $`\sqrt8/256`$.

### Sixteen real coefficients

Expand $`R_x-I=\sum_P c_P P`$ for $`P\in\{I,X,Y,Z\}`$. Write

```math
\begin{aligned}
c_P&=\tfrac12\mathrm{Tr}(P(R_x-I))\\
&=a_P+i b_P+(g_P+i h_P)/\sqrt2 .
\end{aligned}
```

The four real coefficients per Pauli are dyadics with $`O(w+1)`$
fractional bits. Each multiplication by a letter adds at most a
constant to the denominator exponent, and the center has bounded
length. The normalized trace of a matrix has magnitude at most
its operator norm, so $`|c_P|,|\sigma c_P|<1/64`$. Hence

```math
\begin{aligned}
|a_P+i b_P|
&=|c_P+\sigma c_P|/2<1/64,\\
|g_P+i h_P|
&=|c_P-\sigma c_P|/\sqrt2\\
&<\sqrt2/64.
\end{aligned}
```

Controlling both embeddings rules out cancellation between large
dyadic parts. Each real coefficient has magnitude below $`1/16`$.

## 11.5. A dyadic scalar on arbitrary qubits

For each real coefficient $`c`$ we will need the scalar $`s=16c`$.
Fix a common number $`b'`$ of fractional bits for all these scalars
and take $`m=b'+2`$ arbitrary qubits as a **core**. The following
[Majorana construction](../PROVENANCE.md#precision-and-initialization)
works on their entire Hilbert space.

For $`0\le j<m`$ put $`\Gamma_j=Z_0\cdots Z_{j-1}X_j`$. These
Hermitian involutions anticommute in pairs because for $`j<l`$ the
strings anticommute at exactly wire $`j`$. Define

```math
\begin{aligned}
F_j&=\exp(i\pi Y_jX_{j+1}/8),\\
F&=F_{m-2}\cdots F_0,\\
M&=F X_0 F^\dagger .
\end{aligned}
```

Since $`i\Gamma_j\Gamma_{j+1}=Y_jX_{j+1}`$, conjugating
$`\Gamma_j`$ by $`F_j`$ gives
$`(\Gamma_j+\Gamma_{j+1})/\sqrt2`$. The generators outside that
pair commute with $`F_j`$. Splitting the last coefficient
successively gives

```math
\begin{aligned}
M&=\sum_{j=0}^{m-1}u_j\Gamma_j,\\
u_j^2&=2^{-j-1}\quad (j<m-1),\\
u_{m-1}^2&=2^{-(m-1)}.
\end{aligned}
```

In particular the last two weights coincide and the weights sum
to one. A CNOT from $`j`$ to $`j+1`$ maps the target Z under
conjugation to $`Z_jZ_{j+1}`$. Next apply H on both wires, then S
on wire $`j`$. The combined Clifford takes the target Z to
$`Y_jX_{j+1}`$. Conjugating an
inverse T by this Clifford realizes $`F_j`$ up to a common phase.
That phase cancels against the actual adjoint in $`M`$.

For a bit $`a`$ and $`v\in\{0,1\}`$ use

```math
C_{a=v}(M)=F C_{a=v}(X_0)F^\dagger .
```

The central gate is a CNOT with possible X gates on the control.
Each of these implementations of $`M`$, controlled or unconditional,
uses $`2(m-1)`$ T or inverse T gates and $`O(m)`$ Cliffords.

### Programming the signs

For a mask $`f`$ of $`m`$ bits, put $`P_f=\prod_j Z_j^{f_j}`$
and $`N_f=P_f M P_f`$. Implement $`P_f`$ by Hadamards on the
core, one word XOR directly into the core, and the same Hadamards.
This realizes the phase on every old core value. Conjugation flips
the sign of precisely the $`\Gamma_j`$ with $`f_j=1`$. Thus

```math
\begin{aligned}
\tfrac12(MN_f+N_fM)
&=\sum_j(-1)^{f_j}u_j^2 I\\
&=sI
\end{aligned}
```

when the negative weights sum to $`(1-s)/2`$. For $`-1<s\le1`$
write $`(1-s)2^{b'}`$ in exactly $`b'+1`$ bits, most significant
first, and append a zero. The binary weights above give precisely
this sum. For $`s=-1`$ use all ones.

On a flag $`a`$ use the matrix product

```math
H_a C_{a=0}(M) N_f C_{a=1}(M) H_a .
```

Its block from $`a=0`$ to $`a=0`$ is the average of the two
orders, hence $`sI`$ on the full core. This circuit costs two word
queries, $`6(m-1)`$ further T gates and $`O(m)`$ further Cliffords.
For $`f=0`$ both orders are $`M^2=I`$.

## 11.6. Combining the scalars

Use five key bits for a lane index, the scalar flag $`a`$, one
scale bit and one phase bit. We first analyze the block from all
eight key bits zero back to zero. Apply Hadamards to the lane bits,
execute the selected operations below, and undo the Hadamards.
The block averages 32 lanes with equal weights.

* Sixteen lanes use the zero mask and act by the identity.
* For each Pauli $`P`$ assign four lanes to
  $`a_P,b_P,g_P,h_P`$, respectively. Each runs the scalar circuit
  with $`s`$ equal to 16 times its coefficient and applies $`P`$
  to the rotation target. The second and fourth lanes also supply
  phase $`i`$. The third and fourth apply H to the scale bit,
  contributing $`\langle0|H|0\rangle=1/\sqrt2`$.

Append the five lane bits to the address for each of the two mask
queries. Thus one scalar circuit serves all lanes. The masks encode
the entire dependence on $`x`$ in this step. All other controls
depend only on a constant number of bits.

Implement each fixed lane test as a conjunction controlling X,
using [§8.7](08-counts.md#87-exact-lookup-with-one-borrowed-bit)
with one separate arbitrary spare wire. It is returned on every
input. Conjugating the target X by S or H gives Y or Z with its
literal sign. For controlled H, put $`K=R_Y(-\pi/4)`$. Then
$`K X K^\dagger=(X+Z)/\sqrt2=H`$. A Clifford taking Z to Y
conjugates an inverse T to $`K`$ up to phase. Use this word and its
actual adjoint unconditionally around the controlled X. The phase
cancels on every branch.

For phase $`i`$, XOR the lane predicate into the phase bit, apply
S there and undo the XOR. On a zero phase bit this supplies the
desired factor and restores zero. On an initial bit $`e`$ and
predicate $`t`$ the phase would be $`i^{e\oplus t}`$. This is why
the phase bit belongs to the key. The scale bit and scalar flag
likewise enter the zero test. The core and the spare have no
initialization condition.

Let $`L`$ be the resulting unitary and $`\Pi`$ the projector onto
key zero. At fixed address, identifying this subspace with the
remaining wires and suppressing identities on arbitrary work, its
compression is

```math
\begin{aligned}
B_0&=\left.\Pi L\Pi\right|_{\mathrm{im}\Pi}\\
&=\frac{16I+16\sum_P c_P P}{32}\\
&=R_x/2.
\end{aligned}
```

## 11.7. Exact amplification and return of the key

Use $`J_0=I-2\Pi`$ and form

```math
A=-L J_0 L^\dagger J_0 L.
```

For $`J_0`$ complement all key bits, apply a Z on one controlled by
the other seven, then undo the complements. The Z uses H around
the multicontrolled X with the same spare as before. The leading
minus sign is $`XZXZ=-I`$ on any wire. Both operations have
constant native cost.

Expanding the two reflections gives the
[one-step amplification identity](../REFERENCES.md#rotation-synthesis)

```math
\begin{aligned}
\left.\Pi A\Pi\right|_{\mathrm{im}\Pi}
&=3B_0-4B_0B_0^\dagger B_0\\
&=R_x.
\end{aligned}
```

This block is exactly unitary. Every unit input in the subspace
already has projected output of norm one, so the orthogonal
component vanishes. The subspace maps onto itself and its
orthogonal complement is invariant as well. This argument uses
the exact algebraic word throughout.

Append $`C_x`$ by the letter predicates of §11.2, now with the
wide queries of Section 12. The action on key zero is
$`C_xR_x=D_x`$ tensored with identity on the core and other work.
Concatenate all chunks on the same key **before** removing the
zero condition. The completed unitary $`V`$ preserves key zero
and its complement, implementing $`U_x`$ on key zero.

Let $`E`$ apply X to the rotation target controlled on key zero,
using the same separate spare. The product $`V E V^\dagger`$
acts by $`U_x X U_x^\dagger`$ on that subspace. On its complement
$`E`$ acts by the identity and $`V,V^\dagger`$ cancel. This
reasoning permits arbitrary mixing within the complement.

For $`j\in\{0,1\}^8`$ let $`X^j`$ translate the key by XOR with
$`j`$. Use the product

```math
\left(\prod_j X^j V E V^\dagger X^j\right) X .
```

On each key value just one translated factor acts nontrivially.
Thus the circuit implements exactly

```math
\left(\sum_x |x\rangle\langle x|\otimes
U_x X U_x^\dagger X\right)\otimes I_b ,
```

where $`I_b`$ includes the key, core and every other borrowed wire.
This operator equality covers superposed keys and arbitrary
external references. No key value is measured or supplied.

The number of translations is constant. Each chunk uses a constant
number of wide queries for the masks and centers, $`O(w+1)`$
additional gates and $`O(w+1)`$ wires beyond the query helpers and
logical wires. Serializing its local T gates suffices for the same
bound on additional native T-depth. [Section 12](12-word-lookup.md)
chooses the chunk size and totals these costs. [Section 14](14-initialization.md)
uses the same exact block with a different scalar circuit when
initialized qubits are available.

[Next · Word lookup and classical compilation](12-word-lookup.md)
