# 17. Depth under shared gate budgets

At error $`1/64`$, the same cubic phase state can require four borrowed
layers or a number growing linearly in $`n`$, depending on the gate budget.
The distinction already appears if we first minimize the number of Hadamards
and then minimize T-count. Both models attain the same pair of counts.
At that pair an initialized circuit can phase all the parities at once.
Every borrowed layer can phase at most $`n`$ bits, regardless of the number
of borrowed wires.

We prove [Theorem 9](02-results.md#28-initialization-at-fixed-accuracy).
Write $`\tau=\tau(f)`$ for the [minimum parity count](16-fixed-depth.md#162-parity-lists-for-cubic-phases)
of $`4f`$ modulo eight up to a diagonal Clifford. In one scheduled circuit
let $`h`$ count Hadamards and $`t`$ count T and T-dagger gates together.
The caps in both models are

```math
h\le n+K,\qquad t\le\tau+s.
```

Here $`K,s`$ are nonnegative integers. The other Clifford gates may occur
anywhere. We allow arbitrarily many borrowed wires in the lower bound.
A common helper budget of $`\tau`$ suffices for both upper bounds.

## 17.1. Scheduling a minimum list

Start with $`n`$ Hadamards. With initialized workspace,
[§16.2](16-fixed-depth.md#162-parity-lists-for-cubic-phases) implements
a minimum list in one native layer for $`\tau\gt0`$, returning all helpers
to zero. The diagonal Clifford correction uses only S and CNOT gates.

For the borrowed upper bound use the outputs alone. Following the
[independent-set scheduling principle](../REFERENCES.md#phase-polynomials-and-scheduling), choose a basis from the
remaining parities and extend it to a basis of all linear forms on the
outputs. Compute these coordinates in place by CNOTs, apply the chosen
signed phases in parallel and undo the coordinate change. Remove the chosen
parities and repeat.

If $`m`$ parities remain and their span has dimension $`q`$, then
$`m=O(q^2)`$. To see this, expand their signed sum in $`q`$ independent
coordinates. Expanding XOR modulo eight leaves only linear terms, quadratic
terms with even coefficients and cubic terms with coefficients divisible
by four. Modulo a diagonal Clifford each linear term costs at most one
parity. Each quadratic term costs at most three by

```math
2uv=u+v-(u\oplus v).
```

Group cubics by their first two indices and combine the third factors
by XOR. Each group costs at most seven parities by §16.2. A diagonal
Clifford in these coordinates is still a diagonal Clifford after the
inverse linear change. A shorter list for the remainder would therefore
shorten the original minimum list.

Each step removes $`q=\Omega(\sqrt m)`$ parities, decreasing $`\sqrt m`$
by at least a positive constant. This takes $`O(\sqrt\tau)=O(n)`$
layers, using exactly $`n`$ Hadamards and $`\tau`$ phase gates.

## 17.2. Paths through a borrowed circuit

Use the [joint test](02-results.md#26-precision-and-workspace) with no
initialized helpers. The $`b`$ borrowed wires start maximally entangled
with a reference. The overlap of the final joint state with the target
and the original Bell pairs is

```math
\begin{aligned}
\alpha&=2^{-b-n/2}\sum_{x,z}(-1)^{f(x)}\\
&\qquad{}\cdot\langle x,z|V|0^n,z\rangle.
\end{aligned}
```

Both joint states are pure, so trace distance at most $`1/64`$ gives
$`|\alpha|^2\ge1-64^{-2}`$. Exact operator return and the required vector
accuracy suffice.

**Reachability.** At each H gate introduce one path bit for its outgoing
label. Incoming and outgoing bits $`a,u_i`$ contribute the factor
$`2^{-1/2}(-1)^{a u_i}`$. All wire labels at a cut are affine functions
of the initial borrowed string $`z`$ and the path string $`u`$. Write
the final labels as $`Au+Bz+c`$ over the binary field.

Pairs $`(x,z)`$ for which $`Au+Bz+c=(x,z)`$ has a solution form an affine
set. Project the ideal joint state onto the reachable basis vectors
$`|x,z\rangle|z\rangle`$. This preserves the overlap, so the fraction
of reachable pairs is at least $`|\alpha|^2\gt1/2`$. Every pair is
therefore reachable. This argument allows interference among paths.

The image of $`A`$ contains all differences $`(x,0)`$. Thus $`h=n+j`$
with $`0\le j\le K`$. Choose an affine solution and a basis for the kernel,
writing all paths to each required endpoint as

```math
\begin{aligned}
u&=u_0(x,z)+Jv,\\
v&\in\mathbb F_2^p,\\
p&=h-\mathrm{rank}\,A\le j.
\end{aligned}
```

**Width at a cut.** After this substitution, let $`r`$ be the joint rank
of the coefficient rows of $`z`$ in the bits seen by all $`t`$ phase gates.
Fix $`x,v`$ and consider the map from $`z`$ to the wire labels at any cut.
If a difference $`\Delta z`$ is lost at this cut, the paths there agree.
The final difference $`(0,\Delta z)`$ must then come entirely from the
suffix path bits, so it belongs to the image of $`A`$. The subspace of that
image supported only on borrowed wires has dimension $`\mathrm{rank}\,A-n=j-p`$.
Thus the labels at the cut have rank at least $`b-(j-p)`$ on $`z`$.

A native layer using $`m`$ distinct sites accounts for rank at most $`r`$,
leaving $`n+b-m`$ other rows. Hence

```math
\begin{aligned}
b-(j-p)&\le r+n+b-m,\\
m&\le n+j-p+r.
\end{aligned}
```

**Eliminating phase terms.** Choose $`r`$ phase bits with independent
borrowed rows. Write these bits as $`M_x x+M_z z+M_v v+c'`$. Since
$`M_z`$ has full row rank, solve $`M_zL=M_x`$ column by column. Substituting $`z=Lx+w`$ in
the overlap removes all dependence on $`x`$ from the chosen bits.
This is a bijection of summation variables for every $`x`$.

For fixed $`w,v`$, each remaining phase bit is a linear parity in $`x`$
or its complement. Complementation changes only the sign and a constant.
Hadamard signs and S phases contribute a diagonal Clifford since their
exponents are four times products of affine bits or twice affine bits.
The resulting exponent $`Q_{w,v}(x)`$ therefore costs at most $`t-r`$
signed parities. Put $`\omega=e^{i\pi/4}`$ and $`P_{w,v}=Q_{w,v}-4f`$
modulo eight. There are $`2^p`$ paths per endpoint, each with magnitude
$`2^{-h/2}`$. With uniform averages this gives

```math
\alpha=2^{p-j/2}
\mathbb E_{w,v}\mathbb E_x\omega^{P_{w,v}(x)}.
```

The same path formula applies with initialized helpers returned exactly
to zero. Fix their input and output labels to zero, omit $`z,w`$ and
take $`r=0`$. Reachability again gives $`h\ge n`$ and $`p\le j`$.
The layer width bound above concerns borrowed circuits only.

## 17.3. The price at the Hadamard minimum

At $`h=n`$ both $`j`$ and $`p`$ vanish. Each endpoint has exactly one
path. The residual exponent $`P(x,w)`$ is a multilinear polynomial
modulo eight of degree at most three in all its bits, by the XOR
expansion in §17.1.

If $`P`$ is nonconstant, each residue $`c`$ occurs on at most $`7/8`$ of
the inputs. Indeed, divide the coefficients of $`P-c`$ by their largest
common power of two and reduce modulo two. The resulting nonzero binary
polynomial has degree at most three. Fixing all variables outside a
highest-degree monomial leaves that monomial present on every slice,
so the fraction of ones is at least $`1/8`$. All these inputs have
$`P\ne c`$ modulo eight.

Two independent samples would then disagree with probability at least
$`1/8`$. The average cosine of the phase difference is $`|\alpha|^2`$, giving

```math
1-|\alpha|^2\ge
\frac{1-\cos(\pi/4)}8\gt 64^{-2}.
```

Thus the phase is constant. The overlap has magnitude one, forcing exact
agreement up to a common phase on the preparation subspace by comparing
the coefficients of the reference labels. Fixing $`w`$ yields
$`t-r\ge\tau`$. In either model the minimum pair of counts in the stated
order is exactly $`(n,\tau)`$.

For a borrowed circuit we now have

```math
t\le D_T(n+r),\qquad r\le t-\tau.
```

At $`t=\tau`$, every layer has width at most $`n`$. At $`D_T=1`$ one
must have $`\tau\le n`$. For $`D_T\gt1`$, eliminating $`r`$ gives

```math
t\ge\left\lceil
\frac{D_T(\tau-n)}{D_T-1}
\right\rceil.
```

Conversely, to bound depth at a given count cap, suppose $`\tau\ge n`$.
The ratio $`t/(n+t-\tau)`$ is nonincreasing for $`t\ge\tau`$. Thus

```math
D_T\ge\left\lceil
\frac{\tau+s}{n+s}\right\rceil.
```

In particular borrowed depth at most four requires
$`t\ge\lceil 4(\tau-n)/3\rceil`$. For typical cubics this gives
$`t/\tau\ge4/3-O(1/n)`$. The inequality is a lower bound on the
asymptotic overhead. Whether four layers attain that ratio remains open.

## 17.4. Allowing extra Hadamards

For $`j\gt0`$, paths to a single endpoint can interfere. Choose $`w,v`$
maximizing the magnitude of the inner average in §17.2. For
$`P=P_{w,v}`$ the triangle inequality gives

```math
\begin{aligned}
|\mathbb E_x\omega^{P(x)}|
&\ge |\alpha|\,2^{j/2-p}\\
&\ge |\alpha|\,2^{-j/2}.
\end{aligned}
```

**Third differences.** Write
$`\Delta_a P(x)=P(x\oplus a)-P(x)`$. For a linear parity $`\ell`$, modulo eight,

```math
\Delta_a\Delta_b\Delta_c\ell(x)
=4\ell(a)\ell(b)\ell(c).
```

Diagonal Clifford terms vanish under three differences since they are
constants plus even multiples of parities. The seven-parity identity
also expresses $`4f`$ as a parity sum. Thus the third difference of $`P`$
is $`4\mathcal T(a,b,c)`$ for a trilinear form over $`\mathbb F_2`$,
independent of $`x`$. Three applications of Cauchy–Schwarz, equivalently
the bound of the mean by the Gowers $`U^3`$ norm, give

```math
\begin{aligned}
|\alpha|^8\,2^{-4j}
&\le |\mathbb E_x\omega^{P(x)}|^8\\
&\le \mathbb E_{a,b,c}(-1)^{\mathcal T(a,b,c)}.
\end{aligned}
```

Averaging over $`c`$ shows that the last expectation is the probability
that $`\mathcal T(a,b,\cdot)`$ vanishes. Its negative base-two logarithm,
the analytic rank $`R`$, satisfies $`R\le4j-8\log_2|\alpha|`$.

**Recovering a large Clifford restriction.** By
[Lampert's trilinear bound](../REFERENCES.md#lampert), the slice rank
over $`\mathbb F_2`$ is at most

```math
5R+4\log_2(R+1)+29.
```

Each slice is a linear functional in one argument times a bilinear form
in the other two. Intersect the kernels of all those functionals in the
common domain. This gives a subspace $`W`$ of codimension $`d=O(j+1)`$
with $`\mathcal T`$ zero on $`W^3`$.

Choose coordinates adapted to $`W`$. The XOR expansion again gives
linear, even quadratic and fourfold cubic coefficients. On $`W`$,
evaluating the third difference at zero on one basis vector three times detects
each odd linear coefficient. Two copies of one vector and one of a second
detect a quadratic coefficient congruent to two modulo four. Three
distinct basis vectors detect each nonzero cubic coefficient. All tests
vanish, so $`P`$ restricted to $`W`$ is diagonal Clifford up to a constant.

Extend this Clifford using the same coordinates and subtract it.
Every term left contains at least one of the $`d`$ complementary
coordinates. Linear and quadratic terms cost at most $`d+3dn`$ parities.
Group cubic terms by a complementary coordinate and one other index,
assigning each term once. These groups cost at most $`7dn`$ parities.
Since $`4f=Q_{w,v}-P`$, we have

```math
\begin{aligned}
\tau&\le t-r+(10n+1)d,\\
r&\le s+O(n(j+1)).
\end{aligned}
```

In either model $`t\ge\tau-O(n(j+1))`$. By
[§16.6](16-fixed-depth.md#166-the-cost-of-one-clean-layer),
$`\tau=\Theta(n^2)`$ outside a fraction $`2^{-\Omega(n^3)}`$ of
homogeneous cubics. On this set of typical targets, $`K=o(n)`$ gives
$`t=\Omega(n^2)`$. In particular the initialized optimum is one layer.
For the borrowed circuit divide by the maximum layer width in §17.2 to get

```math
D_T=\Omega\!\left(
\frac{n^2}{n(K+1)+s}
\right).
```

For $`K=o(n)`$ and $`s=o(n^2)`$ the separation grows without bound. For $`K=O(1)`$ and
$`s=O(n)`$ the lower bound matches §17.1 in order, giving $`\Theta(n)`$
borrowed layers. This proves Theorem 9.

Even without a cap on $`t`$, substituting the bound on $`\tau`$ into
$`t\le D_T(n+j-p+r)`$ shows that at each fixed depth $`D_T\gt1`$,

```math
t\ge\frac{D_T\tau}{D_T-1}-O(n(j+1)).
```

The leading lower bound on overhead therefore persists for $`j=o(n)`$ on typical
cubics. An order bound $`t=O(n^2)`$ alone allows the
[four-layer construction](16-fixed-depth.md#162-parity-lists-for-cubic-phases)
with $`15\tau`$ phase gates and $`4\tau`$ borrowed wires. Even with
only $`\tau`$ borrowed wires, running batches of $`\lfloor\tau/4\rfloor`$
parities reuses that workspace in a constant number of rounds for large
$`\tau`$.

## 17.5. Eight phases for one CCZ state

The finite count bound in §17.3 is attained at depth two. Take
$`f=x_{1}x_{2}x_{3}`$ and $`h=3`$. For each nonzero three-bit mask $`a`$,
let $`m_a`$ be its parity's multiplicity modulo two in a representation
of $`4f`$. The signs disappear from the third differences. Testing on
three distinct coordinate vectors gives $`m_{111}=1`$. Testing on two
distinct vectors with one repeated gives zero for the sum of
multiplicities of masks containing both positions, so all three
weight-two masks have odd multiplicity. Testing a single vector three
times gives zero for the sum over masks containing that position, forcing
all three singletons as well. Hence $`\tau=7`$.

In decimal mask notation the independent groups
$`(1,2,4)`$, $`(3,5,7)`$, $`(6)`$ realize the seven phases in three
layers. At depth two the lower bound is eight gates. With one borrowed
bit $`z`$, use the identity

```math
\begin{aligned}
&\sum_{a\in\mathbb F_2^3}
(-1)^{1+\mathrm{wt}(a)}
(z\oplus a\cdot x)\\
&\qquad\equiv4x_1x_2x_3\pmod8 .
\end{aligned}
```

At $`z=0`$ this is the seven-parity identity. At $`z=1`$ the sum changes
sign because the eight signs sum to zero, preserving the result modulo
eight. The augmented masks $`(a,1)`$ for $`a`$ in $`(0,1,2,4)`$ and
$`(7,6,5,3)`$ form two bases. Compute each basis by CNOTs, phase all
four coordinates in parallel and undo the change of basis. This returns
the borrowed qubit exactly.

Deleting the $`-z`$ term leaves seven gates and the correct data state.
It also leaves a T gate on the borrowed qubit. The maximally mixed
marginal is unchanged, yet a Bell pair detects joint trace distance
$`\sin(\pi/8)`$. This explains why the return test includes a reference.
Allowing five Hadamards instead admits the
[four-T preparation](16-fixed-depth.md#161-one-initialized-qubit-per-ccz-state)
without any helper.

[References](../REFERENCES.md) · [Manuscript contents](../README.md)
