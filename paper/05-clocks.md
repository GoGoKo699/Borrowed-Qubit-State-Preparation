# 5. Relative signed-clock extraction

Two borrowed clocks can reveal one phase label in units of the other,
even when neither label is given. To make this computation exact we
calibrate the probability of recovering the **ratio**. Averaging over
a reversible change of labels makes that probability dyadic, so a finite
register of uniform bits suffices for the calibration.

For an address of length $`p\ge1`$ take $`k=\lceil\log_2(p+1)\rceil`$.
The construction works for every $`k\ge1`$. Put $`Q=2^k`$, $`q=Q/2`$
and $`\zeta=\exp(2\pi i/Q)`$. The ordinary clock increments modulo
$`Q`$. The signed clock increments modulo $`q`$ and changes sign at
the wrap. Write their shifts as

```math
\begin{aligned}
U|z\rangle&=|z+1\bmod Q\rangle,\\
T_{\rm clk}|z\rangle&=(-1)^{[z=q-1]}|z+1\bmod q\rangle.
\end{aligned}
```

Their respective orthonormal eigenbases are

```math
\begin{aligned}
|\chi_a\rangle&=Q^{-1/2}\sum_{z=0}^{Q-1}\zeta^{-az}|z\rangle,
& a&\in\mathbb Z_Q,\\
|\xi_b\rangle&=q^{-1/2}\sum_{z=0}^{q-1}\zeta^{-bz}|z\rangle,
& b&\in\mathbb Z_Q\text{ odd}.
\end{aligned}
```

The eigenvalues are $`\zeta^a`$ and $`\zeta^b`$. For the signed clock,
$`\zeta^{bq}=-1`$ supplies the wrap sign, and differences of distinct
odd labels are nonzero even residues, giving orthogonality. Every signed
label has a multiplicative inverse modulo $`Q`$. These bases describe
the action on arbitrary inputs. No eigenstate or Fourier transform is
supplied to the circuit.

**Relative XOR.** Fix an integer window length $`1\le s\le k`$. This
chapter constructs a Clifford+T circuit with $`K=O(s)`$ initialized
qubits that acts exactly as

```math
\begin{aligned}
&|0^K,\chi_a,\xi_b,Y,w\rangle\\
&\quad\longmapsto
|0^K,\chi_a,\xi_b,Y\oplus(ab^{-1}\bmod Q),w\rangle .
\end{aligned}
```

The same guarantee holds for a signed numerator $`|\xi_a\rangle`$ with
odd $`a`$. Here $`Y`$ is an arbitrary $`k`$-bit target, $`w`$ includes
all borrowed work, and the residue is represented in binary. The circuit
and its actual adjoint have simultaneous bounds

```math
\begin{aligned}
D_T&=O\!\left((1+k/s)\log_2^4(k+2)\right),\\
T,\ G,\ b_{\rm borrowed}&\le 2^{O(k)}.
\end{aligned}
```

The proof first builds elementary arithmetic using only borrowed work.
A short experiment on a pair of clocks then extracts a ratio using
initialized space linear in the number of digits read. Reusing this
space across windows gives the stated bound on $`K`$.

All gate lists below run in chronological order. Matrix products act
right to left. A dagger denotes the actual reversed circuit with every
gate adjointed. We use *volume* to bound each of T-count, elementary
Clifford count and simultaneous width. Clifford gates may be serialized
between T layers and are included in the count. Each basis identity
includes its scalar phase and extends by linearity to superpositions
and entanglement with external references.

## 5.1. Elementary tools with borrowed work

### Cubic phases and shared controls

Let $`u,v,w`$ be bits or binary affine forms on unchanged operands.
Take a separate arbitrary bit $`d`$. The following integer identity
works for both values of $`d`$.

```math
\begin{aligned}
&\sum_{j\in\{0,1\}^3}(-1)^{|j|}(d\oplus j_1u\oplus j_2v\oplus j_3w)\\
&\qquad \equiv4uvw\pmod8 .
\end{aligned}
```

A zero operand pairs opposite terms. If all three operands are one,
the sum is $`4`$ or $`-4`$. For each term, XOR the indicated forms
into $`d`$, apply a T or inverse T gate according to the sign, and undo
the XORs. This gives the literal phase $`(-1)^{uvw}`$ and restores
$`d`$. A form is evaluated by CNOTs directly onto $`d`$, with an X for
an affine constant. The Clifford count is linear in one plus the sum
of the three support sizes.

Give each monomial its own borrowed bit. All monomials then run in
eight T layers even when their operands overlap. The only shared
operations are CNOTs from unchanged controls. Hadamards on a target
before and after a batch of phases linear in that target turn the sum
of the corresponding products into an XOR. In particular this implements
a Toffoli and simultaneous Toffolis with shared controls. Three successive
controlled XORs swap a pair conditionally, so a matching of swaps under
one common control takes constant T-depth.

### A modular adder

We use a modular version of the ladder in Algorithm 3 of
[Remaud and Vandaele](../REFERENCES.md#circuit-ingredients).
Use two private $`m`$-bit words $`A,B`$ with initial bits $`a_i,b_i`$,
indexed from zero at the low end. We need the permutation
$`(A,B)\mapsto(A,B+A\bmod 2^m)`$. At one bit use CNOT. For $`m\ge2`$
perform these operations.

1. XOR $`A_i`$ into $`B_i`$ for $`1\le i\lt m`$. Then, in decreasing
   order for $`m-1\ge i\ge2`$, XOR $`A_{i-1}`$ into $`A_i`$.
2. In increasing order for $`0\le i\lt m-1`$ perform
   $`A_{i+1}\gets A_{i+1}\oplus A_i B_i`$.
3. Repeat the first $`B`$ update from step 1. Complement $`B_i`$ for
   $`1\le i\lt m-1`$, run the inverse of step 2 on the current wires,
   and undo these complements.
4. Reverse the decreasing $`A`$ updates from step 1. XOR every $`A_i`$
   into $`B_i`$.

Let $`c_i`$ be the carry into position $`i`$. The first edge of the
ladder in step 2 uses $`c_0=0`$ and $`c_1=a_0 b_0`$. The later edges
use the majority identity

```math
c_{i+1}=a_i\oplus(a_i\oplus c_i)(a_i\oplus b_i).
```

Thus step 2 ends with $`A_i=a_i\oplus c_i`$. The second $`B`$ update
gives $`B_i=b_i\oplus c_i`$, including the unchanged bit zero. Each
interior edge in the descending ladder sees the same product as before
because

```math
(a_i\oplus c_i)(1\oplus b_i\oplus c_i)
=(a_i\oplus c_i)(a_i\oplus b_i).
```

The bottom edge has unchanged controls. This restores the earlier
differences on $`A`$. Step 4 therefore returns $`A`$ and finishes the sum.
The serial adder has $`O(m)`$ T-depth and volume.

### Increment from a predicate XOR

Suppose an operation $`E`$ XORs a stable bit $`g`$ into the low bit
$`u`$ of an arbitrary helper word $`F`$ of the target length. The
predicate depends only on separate, unchanged inputs. Let $`P`$ add
$`F`$ into the target, and let $`C`$ complement the target if $`u=1`$.
Run

```math
C,\quad P^\dagger,\quad E,\quad P,\quad E^\dagger,\quad C .
```

The middle four operations restore $`F`$ and translate the target by
$`(F\oplus g)-F=(-1)^u g`$, where the XOR acts only on the low bit.
The complement acts arithmetically by $`z\mapsto(-1)^u z-u`$.
Conjugating the signed translation by this involution gives
$`z\mapsto z+g`$ modulo the target modulus.

### A direct Boolean table

For a $`t`$-bit input $`x`$ we first implement the indicator
$`Y\mapsto Y\oplus e_x`$ on an arbitrary bank of $`2^t`$ bits,
where $`e_x`$ is the unit vector indexed by $`x`$. Take $`t\ge1`$,
$`m=\lceil\log_2(t+1)\rceil`$ and $`M=2^m`$. Fix a row $`v`$ and
write $`\ell_i=[x_i=v_i]`$ and $`h=\sum_i\ell_i`$.

Allocate $`t`$ arbitrary $`m`$-bit words and a separate arbitrary
counter $`c`$ of the same length. Let $`J`$ increment each word by
its literal in parallel using the preceding construction. To XOR a
literal into a helper needs only a CNOT from its address bit and
possibly an X on the helper. Let $`L`$ add the sum of the words into
$`c`$ and restore them. Reduce the words by a balanced tree of serial
adders, add the root to $`c`$, then reverse the tree. The sequence

```math
L^\dagger,\quad J,\quad L,\quad J^\dagger
```

subtracts the original sum and adds the incremented sum. Call this
operation $`A`$. Its only effect is $`c\gets c+h\bmod M`$. It costs
$`O(\log^2(t+2))`$ T-depth.

On a bank of $`M`$ borrowed bits let $`B`$ rotate position $`j`$ to
$`j-c\bmod M`$. Use one controlled fixed permutation per counter bit.
On each cycle the reflections $`i\mapsto-i`$ and $`i\mapsto1-i`$
compose to one step in the chosen orientation. Each reflection is a
matching of swaps, giving $`D_T(B)=O(m)`$. Run the sequence

```math
A,\quad B,\quad A^\dagger,\quad B^\dagger .
```

The first rotation sees $`c+h`$ and the inverse sees $`c`$. The net
operation $`R`$ rotates by $`-h`$ and restores the counter. Thus
$`R,X_0,R^\dagger`$ flips exactly bank position $`h`$. XOR bank bit
$`t`$ into $`Y_v`$ before and after this flip and reverse the flip.
The old bank cancels and the row receives $`[h=t]=[x=v]`$, since
$`0\le h\le t\lt M`$.

Run all rows in parallel with separate borrowed work. Their only shared
wires are unchanged address controls. Denote the resulting indicator by
$`I`$. For a table with binary matrix $`F`$ whose columns are
$`F e_x=f(x)`$, let $`P`$ be the Clifford shear $`Z\gets Z\oplus FY`$.
The sequence

```math
P,\quad I,\quad P^\dagger,\quad I^\dagger
```

returns $`Y`$ and XORs $`f(x)`$ into arbitrary $`Z`$. For a table with
$`l`$ output bits the two shears use at most $`2l2^t`$ CNOTs. This gives
an exact table on $`t`$ inputs and $`2^{O(t)}`$ output bits in
$`O(\log^2(t+2))`$ T-depth and $`2^{O(t)}`$ volume. A zero-bit address
uses a fixed string of X gates. To implement a predicate sign, apply Z
to a borrowed bit, XOR the predicate into it, apply Z again and undo
the XOR. The old bit cancels even on a coherent input.

### Faster addition and functional addition

We can now accelerate the ladder of step 2 in the modular adder. Divide
the $`A`$ indices into two nearly equal intervals, the left ending at
$`h`$. Run the two internal ladders in parallel. For each $`j\gt h`$
XOR the following bit into $`A_j`$ in one parallel table batch.

```math
A_h\prod_{i=h}^{j-1} B_i .
```

This is exactly the missing contribution from the left interval by
expanding the ascending recurrence. The controls $`A_h`$ and $`B`$ are
fixed throughout the batch. Halving recursively gives
$`O(\log^3(m+2))`$ T-depth and $`2^{O(m)}`$ volume for the ladder,
its actual adjoint and the adder. The tables used in this acceleration
are the direct ones already built with the serial adder.

For an unchanged $`O(k)`$-bit input $`x`$ and a target of $`m\le k`$
bits, consider adding any prescribed $`f(x)`$ modulo $`2^m`$. Write
the target as $`l+2^t h`$ and $`f=f_l+2^t f_h`$ for a balanced split.
First increment the upper target by

```math
g(x,l)=[l+f_l(x)\ge 2^t].
```

Use a direct table for the predicate XOR and the faster adder in the
increment construction. Then add $`f_l(x)`$ into $`l`$ and $`f_h(x)`$
into $`h`$ recursively in parallel. The carry has already been computed
from the old low bits, so the children share only unchanged controls.
At one bit, a table XOR suffices. The recursion has $`O(\log(k+2))`$
levels of depth $`O(\log^3(k+2))`$ each. Functional addition thus costs
$`O(\log^4(k+2))`$ T-depth and $`2^{O(k)}`$ volume, with no initialized
qubits. In particular no register needs to hold $`f(x)`$ itself.

## 5.2. Short relative extraction

We first allow $`O(k)`$ initialized qubits. The following construction
computes $`ab^{-1}\bmod Q`$ with $`O(\log^2(k+2))`$ T-depth and
$`2^{O(k)}`$ volume.

Let $`U_A`$ be the ordinary shift on the numerator register and
$`T_B`$ the signed shift on the denominator register. Both have period
$`Q`$. For a computationally controlled exponent $`j`$, the power
$`T_B^j`$ acts on the old label $`z`$ by

```math
|z\rangle\longmapsto
(-1)^{\lfloor(z+j)/q\rfloor}|(z+j)\bmod q\rangle .
```

Reduce the exponent modulo $`Q`$, including for negative powers.
Compute the sign first using a predicate sign from Section 5.1.
For the permutation, XOR the new value into a clean word, swap the
two words and clear the old value by XORing the inverse permutation.
The ordinary power needs only the permutation. At $`q=1`$ the
signed power is just $`(-1)^j`$. These operations take a constant
number of direct tables when the exponents depend on $`O(k)`$ bits.

### A short list of phase probes

A probe for a phase label $`d`$ uses a plus qubit, a controlled power
$`j`$ giving relative phase $`\zeta^{jd}`$, then $`S^{-r}`$ and H for
$`r\in\{0,1\}`$. In the computational basis give the two outcomes
signs $`+1,-1`$. The mean sign is

```math
\mu_{j,r}(d)=\mathrm{Re}(i^{-r}\zeta^{jd}).
```

Probabilities here mean squared norms of orthogonal records. All probes
remain coherent.

For $`m=128(k+1)`$ one can fix a list of $`m`$ probes whose vectors of
means satisfy

```math
\|\mu(d)-\mu(d')\|_2^2\ge m/2\qquad(d\ne d').
```

Indeed, for a uniform independent choice of $`j\bmod Q`$ and $`r`$,
averaging the squared difference over $`r`$ gives half the squared
distance of the two complex phases. Averaging over $`j`$ gives one
because the character with label $`d-d'`$ sums to zero. The summands
lie in $`[0,4]`$. For independent choices the probability of any
failed separation is at most $`Q^2 e^{-m/32}\lt1`$ by the bounded
sum estimate below. A finite search with exact comparisons of real
algebraic numbers therefore finds a suitable list.

Decode each sign record to the nearest mean vector, fixing a tie order.
Conditionally on $`d`$, the sign distribution is a product. For a
competitor $`d'`$ let $`v=\mu(d')-\mu(d)`$. To be at least as close
to the competitor, the centered sign record must have dot product
with $`v`$ at least $`\|v\|_2^2/2`$. The independent summands in this
dot product have ranges of lengths $`2|v_i|`$. Hence the error
probability is at most $`e^{-\|v\|_2^2/8}\le e^{-m/16}`$ per
competitor, and $`Qe^{-m/16}`$ in total.

For [Hoeffding’s bounded sum estimate](../REFERENCES.md#circuit-ingredients),
a centered variable $`X`$ in an interval
of length $`L`$ has $`\ln\mathbb E[e^{tX}]\le t^2 L^2/8`$. The
left side and its first derivative vanish at zero. Its second derivative
is the variance under the exponentially tilted distribution, at most
$`L^2/4`$ by comparison to the interval midpoint. Integrating twice
gives the bound. For independent summands the logarithms add. Applying
Markov's inequality to the exponential with $`t=4a/\sum_i L_i^2`$
bounds the upper tail at $`a\gt0`$ by $`\exp(-2a^2/\sum_i L_i^2)`$.
Negating the summands gives the lower tail.

### Symmetrization by a random change of labels

Use Hadamards to prepare a uniform residue $`\sigma`$ and a uniform
odd residue $`\tau`$ independently, setting the low bit of $`\tau`$
to one. Use two copies of the probe list for the effective labels

```math
d=\tau(a+\sigma b),\qquad e=\tau b\pmod Q .
```

One pair of controlled powers suffices for both lists. For computational
probe controls $`y,y'`$ let $`J=\sum_i j_i y_i`$ and
$`J'=\sum_i j_i y'_i`$. Compute the two exponents modulo $`Q`$ with
one table, apply

```math
U_A^{\tau J}\,T_B^{\tau(\sigma J+J')},
```

and reverse the exponent table. The resulting phase is exactly
$`\zeta^{dJ+eJ'}`$, the product of all individual probe phases.
This holds also for superposed controls. The table has $`O(k)`$
input and output bits, so the probes require no sequence of $`m`$
additions into a common clock.

Decode the two sign records to $`\widehat d,\widehat e`$. A candidate
is valid when $`\widehat e`$ is odd. In that case put
$`w=\widehat d\widehat e^{-1}-\sigma\bmod Q`$. For each fixed
$`a,b`$, the map $`(\sigma,\tau)\mapsto(d,e)`$ is bijective onto all
residues times all odd residues. Its inverse has
$`\tau=eb^{-1}`$ and $`\sigma=de^{-1}-ab^{-1}`$. A valid candidate
is correct precisely when

```math
\widehat d\widehat e^{-1}=de^{-1}\pmod Q .
```

Thus its success probability $`P`$ is independent of the clock labels.
Recovering both labels correctly is sufficient for success, so
$`P\ge1-2Qe^{-m/16}\gt3/4`$. Joint errors preserving the ratio also
count as successes.

### Dyadic calibration

Fix two sign records whose decoded denominator is odd. For each odd
$`e`$, exactly one $`d`$ gives success for these records, namely
$`d=e\widehat d\widehat e^{-1}`$. At that pair of effective labels
the joint probability of the records is a product of $`2m`$ factors
of the form

```math
\frac{2+\gamma i^{-r}\zeta^{ne}+\gamma i^r\zeta^{-ne}}{4},
\qquad \gamma\in\{-1,1\}.
```

Here $`n`$ is determined by the probe and the records. In the expansion
of the numerator the average of any $`\zeta^{ne}`$ over odd $`e`$
vanishes unless $`q\mid n`$, when it is $`(-1)^{n/q}`$. This follows
by summing a geometric progression with common ratio $`\zeta^{2n}`$.
The averaged numerator therefore belongs to $`\mathbb Z[i]`$ and is
real, hence integral. Accounting for the single successful $`d`$ among
$`Q`$ choices and summing over records gives

```math
Q4^{2m}P\in\mathbb Z.
```

Finite enumeration computes this integer. In particular, $`P`$ is
dyadic and has only $`O(k)`$ denominator bits. Choose

```math
\alpha=\frac{\lfloor Q/P\rfloor}{4Q},\qquad
\beta=Q(1/4-\alpha P).
```

Both weights are dyadic with $`O(k)`$ denominator bits. The floor gives
$`0\le\alpha\le1/3`$ and $`0\le\beta\lt P/4\le1/4`$. Prepare a uniform
branch register with Hadamards and partition its labels in proportions
$`\alpha,\beta,1-\alpha-\beta`$. In the first branch use the estimate,
in the second use an independent uniform valid guess, and in the third
declare the record invalid. The estimation can run unconditionally with
a final table selecting the validity bit and candidate. Retain all branch,
guess and probe registers so the three contributions have orthogonal
records. In every sector the new success weight is exactly

```math
\alpha P+\beta/Q=1/4 .
```

### Why the ratio is the right success event

For $`Q=8`$ consider five probes and the following simple decoder.
Use both quadratures at $`j=1,2`$ and only the real quadrature at
$`j=4`$. The last sign gives the parity. For an even label, the real
sign at $`j=2`$ gives the next bit. For an odd label the imaginary
sign at $`j=2`$ does so. Two candidates differing by four remain.

For an even label, one quadrature at $`j=1`$ is deterministic and
distinguishes the pair. For an odd label choose the candidate whose
real mean at $`j=1`$ has the observed sign. Its success probability is
$`t=(1+1/\sqrt 2)/2`$. Use independent records for the two labels.
The probability of recovering both individually is then
$`t(1+t)/2=7/16+\sqrt 2/4`$, which is irrational.

A wrong estimate of the odd denominator adds four to its inverse
modulo eight. When the numerator is even, the ratio therefore survives
either estimate. When the numerator is odd, the ratio survives
exactly when both estimates are correct or both are wrong. Averaging
over the two numerator parities gives

```math
P=\frac{1+t^2+(1-t)^2}{2}=\frac78 .
```

The branch weights are $`\alpha=9/32`$ and $`\beta=1/32`$. The
general construction uses the longer list above to obtain its uniform
lower bound on $`P`$.

### One exact amplification step

To verify $`w`$, prepare a fresh uniform $`k`$-bit register $`j`$, apply
$`U_A^j T_B^{-jw}`$ and take Hadamards on $`j`$. Its amplitude at zero is

```math
\frac1Q\sum_{j=0}^{Q-1}\zeta^{j(a-bw)}
=[a=bw\bmod Q].
```

For a correct candidate the test register is exactly zero. For an
incorrect one it is orthogonal to zero. Negate the component where
the record is valid and the test register is zero, then reverse the
whole test. This restores the register even on a rejected record
and implements $`I-2\Pi`$, where $`\Pi`$ projects onto successful
records in the current clock sector.

Let $`W`$ be the calibrated preparation and $`P_0`$ the projector onto
zero on all its initialized wires, including arithmetic scratch. It
acts as the identity on the clocks and borrowed work. For each pair
of clock eigenlabels the preparation produces a vector $`v_{ab}`$ on
the preparation wires, preserving the clocks and restoring the borrowed
work. Consequently

```math
\begin{aligned}
&WP_0 W^\dagger=\sum_{a,b}|\chi_a,\xi_b\rangle\langle\chi_a,\xi_b|\\
&\qquad \otimes |v_{ab}\rangle\langle v_{ab}|\otimes I_{\rm work}.
\end{aligned}
```

This identity uses only the action of $`W`$ on the range of $`P_0`$.
Implement $`2P_0-I`$ by the predicate sign for at least one nonzero
preparation bit, using a separate borrowed phase helper. Conjugating
by $`W`$ gives the required reflection even if the circuit acts
arbitrarily outside its initialized subspace.

In each sector abbreviate $`v=v_{ab}`$. Since $`\|\Pi v\|^2=1/4`$,

```math
(2|v\rangle\langle v|-I)(I-2\Pi)|v\rangle
=2\Pi|v\rangle .
```

Every surviving record contains $`w=ab^{-1}\bmod Q`$. XOR the
candidate into the external target and apply the actual adjoint
of the entire amplified preparation. The target shift is the same
for every surviving record in the sector, so this reversal restores
all preparation wires with their literal phase. The result holds
on superpositions of sectors as well.

The number of sequential table, power and reflection calls is
bounded by an absolute constant. All table calls have $`O(k)`$
inputs and outputs. The initialized probe, branch, verification
and arithmetic registers together use $`O(k)`$ bits, proving the
claimed short extraction costs. The proof also applies to two signed
clocks by replacing $`U_A`$ with the signed shift on $`A`$. The odd
denominator still makes $`d`$ uniform over all residues.

## 5.3. Windows of relative digits

We now use the short extraction on at most $`s`$ digits at a time.
We store the extracted digits on numerator wires that become free
during the calculation. This keeps the initialized space proportional
to the window length throughout the forward and reverse passes.

Let the active numerator have $`n`$ bits and ordinary Fourier label
$`a\bmod 2^n`$, initially $`n=k`$. The denominator is always the
original signed reference with odd label $`b\bmod 2^k`$. Put
$`r=\min(s,n)`$. Write the numerator coordinate as
$`z=l+2^{n-r}h`$, with $`h`$ the high $`r`$ bits. Then

```math
e^{-2\pi i a z/2^n}
=e^{-2\pi i a h/2^r}e^{-2\pi i a l/2^n}.
```

The high wires carry exactly the ordinary Fourier label $`a\bmod 2^r`$.
Splitting the $`k-1`$ physical reference wires after their low $`k-r`$
bits likewise gives the signed label $`b\bmod 2^r`$ on the high
$`r-1`$ wires. When $`r=1`$ the signed factor is one-dimensional.
Both factorizations are identities of the existing states.

Apply Section 5.2 to these two high parts with a clean $`r`$-bit
output, obtaining

```math
u=ab^{-1}\bmod 2^r,\qquad 0\le u\lt 2^r.
```

The high parts and the short extraction's own scratch return.
Controlled by $`u`$ and the computational value of **all** active
numerator wires, apply the following power on the entire reference.

```math
T_B^{\,2^{k-n}uz}.
```

Its phase is $`e^{2\pi i b u z/2^n}`$. The residual numerator phase
becomes $`e^{-2\pi i(a-bu)z/2^n}`$. Because $`2^r\mid(a-bu)`$, the high
$`r`$ wires are now exactly plus and the low wires have ordinary
Fourier label

```math
a'=(a-bu)/2^r\bmod 2^{n-r}.
```

Using the full numerator matters. For instance, with $`k=n=3`$,
$`r=1`$ and $`a=b=1`$ the residual label must be zero. Correcting
only the high bit would leave the low coefficients at positions
one and zero in ratio $`\zeta^{-1}`$.

The digits satisfy

```math
ab^{-1}\bmod 2^n
=u+2^r(a'b^{-1}\bmod 2^{n-r}).
```

Apply Hadamards to the high wires and swap them with $`u`$. The
extracted digits stay on the retired wires and the clean output
register returns to zero. If $`n=r`$ the residual register is empty.
Otherwise repeat with $`n-r`$ bits and label $`a'`$. Once all windows
are processed, the first retired window holds the least significant
digits, and subsequent windows hold successive higher digits.
Copy these digits to the appropriate target bits by CNOTs and apply
the actual adjoint of the entire extraction. This restores both
clocks and all scratch. For a signed numerator, append one high
wire initialized in $`|-\rangle`$. Its product with the low signed
state is the ordinary Fourier state at the same odd label, since
translation by $`Q/2`$ negates the coefficient. Undo the extra
preparation after reversing the extraction.

### Cost of the full phase correction

The power $`j=2^{k-n}uz\bmod Q`$ is a fixed function of unchanged
controls $`u,z`$. For a reference coordinate $`d`$ apply the sign
$`(-1)^{\lfloor(d+j)/q\rfloor}`$ by the direct predicate sign on
the old $`d,u,z`$. Then use functional addition from Section 5.1 to
add $`j`$ modulo $`q`$ into $`d`$. This implements the power with
borrowed work alone. At $`q=1`$ just the sign is needed. Each
correction therefore costs $`O(\log^4(k+2))`$ T-depth and
$`2^{O(k)}`$ volume without an initialized $`k`$-bit exponent.

Including the copy and complete reversal, the resulting XOR has
$`\lceil k/s\rceil`$ windows in each direction. It needs
$`K=O(s)`$ initialized bits and $`O(k)`$ bits for the two clocks
and target. Its simultaneous bounds are

```math
\begin{aligned}
D_T&=O\!\left((1+k/s)\log^4(k+2)\right),\\
T,\ G,\ b_{\rm borrowed}&\le 2^{O(k)}.
\end{aligned}
```

The initialized wires are available again in zero at the end of the
complete XOR. Section 6 removes these inputs once for the whole circuit.

[Next · Removing initialized workspace](06-routing.md)
