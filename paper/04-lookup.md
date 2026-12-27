# 4. Exact coherent Boolean lookup

An XOR into an unknown bank leaves an unknown string. We can nevertheless use the **change** in the bank. We use this principle twice, first to evaluate products of hidden bits, then to read an arbitrary truth table.

All vector and matrix arithmetic in this section is binary. Write $`e_x`$ for the bit string with its sole one in position $`x`$. An indicator on $`p`$ bits is the operation

```math
I_p:\quad |x,Y\rangle\longmapsto|x,Y\oplus e_x\rangle
```

for any $`2^p`$-bit bank $`Y`$, with all private helpers returned. We require literal equality on all inputs. This follows the dirty-indicator approach of [Low, Kliuchnikov and Schaeffer](../REFERENCES.md#lks).

## 4.1. Four evaluations cancel the unknown banks

Let $`A`$ and $`B`$ translate separate banks $`Y,X`$ by $`u,v`$ respectively. Suppose $`P`$ adds a bilinear form $`L(Y,X)`$ to an arbitrary target bit. Execute

```math
P,\ A,\ P^\dagger,\ B,\ P,\ A^\dagger,\ P^\dagger,\ B^\dagger .
```

The completed XOR is self-inverse, so the target receives

```math
\begin{aligned}
 &L(Y,X)\oplus L(Y\oplus u,X)\\
 &\ \oplus L(Y\oplus u,X\oplus v)\oplus L(Y,X\oplus v)\\
 &=L(u,v).
\end{aligned}
```

Both banks return exactly. This works simultaneously for many target bits or for a sum of forms on one target. In the applications the shifts are fixed on each vector of a common orthonormal basis of the controlling registers. The argument applies in every such sector. The operators may move controls internally, so we use completed translations and their actual inverses.

## 4.2. Four visits evaluate a polynomial of a shift

Suppose a word $`E`$ applies $`Z\gets Z\oplus F`$ to a bank whose old value is unknown. It preserves the control sector and returns every private helper. We want to add Boolean functions of the **shift** $`F`$ into separate outputs. These include products along paths in [Section 7](07-depth.md).

Expand each function as an XOR of monomials by iterating $`h(t)=h(0)\oplus t(h(0)\oplus h(1))`$ with the other arguments held fixed. For a nonempty monomial supported on coordinates $`S`$, reserve two private arbitrary bit banks of length $`2^{|S|}`$.

1. The operator $`A`$ adds $`e_{Z_S}`$ to the first bank.
2. The operator $`B`$ runs $`E`$, adds the indicator of the displaced $`Z_S`$ to the second bank and reverses $`E`$. Its net shift is $`e_{Z_S\oplus F_S}`$.
3. For $`P`$ use the inner product with complemented indices, $`L(Y,X)=\bigoplus_z Y_z X_{z\oplus\mathbf1}`$. The four evaluations in §4.1 add exactly $`[F_S=\mathbf1]=\prod_{i\in S}F_i`$.

Use X gates for constant terms. For a batch of monomials perform all ordinary indicators of step 1 together, and all displaced indicators of step 2 together. They share only unchanged address bits as CNOT controls, by the elementary table construction in [§5.1](05-clocks.md). Run $`E`$ before the displaced batch and $`E^\dagger`$ after it. Repeat this pair for $`B^\dagger`$. Thus **four visits** suffice for the entire polynomial output, even when supports overlap.

Conjugate each output by a single pair of Hadamards. Each term of its inner products now requires just a cubic phase on two bank bits and the transformed output. Private phase wires in §5.1 keep all physical T targets distinct. For $`L_0`$ monomial occurrences on at most $`t`$ coordinates each, the extra volume is $`L_0\,2^{O(t)}`$ and the extra T-depth is $`O(\log^2(t+2))`$. All helpers return. Using uncomplemented indices instead gives the test $`[F_S=0]`$.

## 4.3. From two indicators to one arbitrary truth table

Here we assume the bound proved in [§7.3](07-depth.md). A complete indicator on $`r`$ address bits has volume $`O(2^r)`$ and T-depth $`O(d(r))`$, with no clean helpers. Its proof only needs §§4.1–4.2, whose elementary tables are built independently in §5.1.

For $`p\le1`$ the table is affine, so Clifford gates suffice. Otherwise split $`x=(a,b)`$ into halves differing by at most one bit. Let $`H=2^{\lfloor p/2\rfloor}`$, $`J=2^{\lceil p/2\rceil}`$ and $`D_{a,b}=f(a,b)`$. Use arbitrary banks $`Y`$ of length $`H`$ and $`X`$ of length $`J`$. Let $`A,B`$ add $`e_a,e_b`$ respectively. For the form

```math
L(Y,X)=Y^{\mathsf T} D X
```

§4.1 adds $`e_a^{\mathsf T}D e_b=f(a,b)`$ to the target and restores both banks. All four indicator occurrences have total volume $`O(\sqrt{2^p})`$ and depth $`O(d(p))`$.

**Example.** With four address bits and $`x=10\,01`$, the shifts mark row 2 and column 1 of a four-by-four table, counting from zero. The old-bank terms include the parities of that row against $`X`$ and that column against $`Y`$. Each appears twice. Exactly one copy of $`D_{2,1}`$ remains. This holds for every initial pair of four-bit strings.

## 4.4. Implementing the bilinear form

Write $`z`$ for the target in its Hadamard basis. The desired sign is

```math
(-1)^{zY^{\mathsf T} D X}
=\prod_{i=0}^{H-1}(-1)^{Y_i z (DX)_i}.
```

Reserve $`H`$ arbitrary bits $`h_i`$. For each of the eight triples $`(\alpha,\beta,\gamma)\in\{0,1\}^3`$, compute the parities

```math
h_i\oplus\alpha Y_i\oplus\beta z\oplus\gamma(DX)_i.
```

Apply T to all these wires for even triple weight and T-dagger for odd weight. Undo the parity computation after each triple. The cubic identity of §5.1 gives exactly the displayed sign with no dependence on the $`h_i`$. The $`H`$ physical T targets are private. CNOTs from a shared bit may be serialized within a Clifford interval.

For $`\gamma=1`$ one linear map $`h\gets h\oplus DX`$ and its inverse supply the entire matrix contribution. [Section 8](08-counts.md) gives their elementary Clifford count. There are eight T layers per $`P`$, $`8H`$ T gates and $`H`$ phase helpers. A final Hadamard restores the target basis. The only potential term larger than $`O(\sqrt{2^p})`$ in the gate count is therefore a constant number of rectangular linear maps.

[Next · Relative signed-clock extraction](05-clocks.md)
