# 15. Coherent state loading

A single circuit can prepare an entire table of states on a quantum address.
The phases of different rows matter because they become relative phases in a
superposition. This is the controlled state preparation problem studied by
[Yuan and Zhang](../REFERENCES.md#controlled-preparation) with arbitrary
one-qubit gates. Here we count native Clifford+T resources and require exact
borrowed return.

## 15.1. One transformation for the whole table

**Corollary.** Let $`l\ge0`$ address qubits specify $`2^l`$ unit vectors
$`\psi_x`$ on $`n\ge1`$ payload qubits. Put $`s=n+l`$, $`A=2^s k`$, $`q=s+B`$
and $`W_k=\min(q,\sqrt A)`$. For $`k\ge6`$ there is a circuit with at most
$`B`$ borrowed wires implementing exactly

```math
\begin{aligned}
&V=\left(\sum_x |x\rangle\langle x|\otimes U_x\right)
\otimes I_b,\\
&\max_x\|U_x|0^n\rangle-\psi_x\|_2<2^{-k}.
\end{aligned}
```

The maximum equals the operator norm error of the two isometries on the entire
input subspace with payload zero. Indeed, different addresses have orthogonal
output supports. The simultaneous upper bounds are

```math
\begin{aligned}
T&=O(k+A/W_k),\\
S&=O(k+A/\log(W_k+2)),\\
D_T&=O(k+d(s)+A/q^2).
\end{aligned}
```

The borrowed lower bounds in
[Theorem 5](02-results.md#26-precision-and-workspace) hold with $`n`$ replaced
by $`s`$ and $`N`$ by $`2^s`$, for independent Haar rows outside a set of
probability $`2^{-\Omega(A)}`$ simultaneously over budgets.

**Construction.** Compute the
[two filters](10-precision.md#103-two-filters-and-a-common-amplification-angle)
separately in each row. The success amplitude is independent of the row.
Append the address to the rotation tables and leave it out of the Walsh
transforms and both amplification reflections. One common sequence of 32 steps
works on all rows. For $`n\le4`$ start directly at the final rotation tree.
Its tables also depend on the address, and the last two Z rotations retain the
specified phases.

If $`n=1`$ and $`l>0`$, use the last address bit in place of the penultimate
output in [the split rotation](10-precision.md#keeping-one-helper-free). The
mean and difference tables omit that bit. It can therefore serve as a
temporary helper during each smaller lookup and is restored before each CNOT.
For $`l=0`$ the rotations in this case are unconditional. Even when an address
wire temporarily changes, each completed table has exactly the required block
structure. This holds on superpositions by linearity.

There are a constant number of tables of at most $`2^{s+O(1)}`$ rows. Apply
[Section 11](11-rotations.md) and [Section 12](12-word-lookup.md) with $`s`$
in the resource estimates. Use $`s+k+12`$ fractional bits per real component
and the same one-unit sample guarantee. The classical bounds transfer with
$`2^s`$ entries, including a single synthesis net shared across rows in the
range $`k\le cs`$ for fixed $`c`$.

## 15.2. Independent rows give a lower bound

For a fixed successful circuit, each row lies in a pure-state cap of radius
$`2^{-k}`$. The product of these cap measures is at most

```math
2^{-2k(2^n-1)2^l}\le 2^{-A}.
```

The entire physical Pauli list of
[§13.1](13-lower-bounds.md#131-counting-at-every-width) determines all row
density matrices at small widths by using each basis address at input. At
unrestricted widths, record also the Z mask on the $`l`$ address wires of each
ordered kernel basis product. Such a product is diagonal. Its expectation on
$`|x,0,0\rangle`$ is its recorded phase on zero times $`(-1)^{z\cdot x}`$ for
the recorded mask $`z`$. The extra cost is $`O(l(T+2s))`$ bits, keeping the
record within $`O((T+2s)^2)`$ bits. Recovering the individual density matrices
suffices for the cap bound. The elementary gate record is unchanged.

For the precision bound use $`s`$ logical wires in
[§13.2](13-lower-bounds.md#132-a-common-denominator-for-all-small-minors).
Take the identity on the address in the output Pauli. For row $`x`$, weight
each input Z string in §13.3 by its eigenvalue on $`|x,0^n\rangle`$. These
signs still give an integral column sum. Exact return repeats each expectation
along the diagonal as in §13.5.

For $`k\ge64s`$, at denominator exponent at most $`m_0=\lfloor k/16\rfloor`$
encode a nonzero pivot column of each pure row density matrix. It determines
the ray by normalization. The total bit cost is at most

```math
2^l\big[n+2\cdot2^n(m_0+2n+4)\big]<A/2 .
```

Taking the cap union proves the precision lower bound. For $`k<64s`$ the
counting estimate $`T=\Omega(\sqrt A)`$ suffices as before. This argument
imposes no lower bound on the complexity of the other columns of any $`U_x`$.

## 15.3. Scope

The count comparison is a worst-case statement at a specified precision and
workspace budget. The depth separation in [Section 14](14-initialization.md)
already occurs for one fixed state as the requested error shrinks. At fixed
error and square-root borrowed width we still lack either a constant-depth
construction at both counts or a lower bound excluding it. The operator norm
statement here concerns the specified preparation subspace. Full prescribed
frames are a different task.

[References](../REFERENCES.md) · [Manuscript contents](../README.md)
