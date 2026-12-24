# 9. Discussion at fixed accuracy

The state preparation bound depends on two features of the model. Clifford gates can be sequential between T layers, and the output register has a known initial state. Only the output needs that initialization. The following comparisons separate the roles of these assumptions.

## 9.1. What changes with initialized workspace?

A useful comparison follows from [Folkertsma and Speelman](../REFERENCES.md#fs), Theorem 1.1 and Corollary 6.4(ii). Their results supply exact implementations of logarithmic-depth bounded-arity circuits at constant depth with fanout and $`2^{O(\log^2 p)}`$ initialized space for input length $`p`$. A fanout gate can be expanded into CNOTs, with no additional T layers. We give the deduction for our parameters here.

Take a $`p`$-bit address with $`M=2^p`$. The following circuit uses $`O(\sqrt M)`$ **initialized** helpers.

1. Split each address half in two. For each of the four fields compute all its equality bits, one per possible value. A single equality has a bounded-arity circuit of depth $`O(\log(p+2))`$ by a balanced tree of Toffolis. Apply the cited result to each such circuit. Copy the controls in the computational basis by CNOT into private zero wires and run all these circuits in parallel. The copies remain coherent. Width and T-count are $`2^{p/4+O(\log^2(p+2))}=o(\sqrt M)`$. Even quadratic elementary Clifford cost in the width of each individual circuit fits this estimate after summation.
2. Combine the equality bits for the first two fields by all pairwise ANDs. Do the same for the other two fields. Use initialized copies of the controls so all Toffolis can act on disjoint triples. This gives the two half-address indicators $`a,b`$ at constant T-depth and $`O(\sqrt M)`$ additional width and gates.
3. For the truth matrix $`D`$ of [§4.3](04-lookup.md#43-from-two-indicators-to-one-arbitrary-truth-table), compute $`Db`$ into a zero bank using [§8.1](08-counts.md#81-a-rectangular-cnot-construction). Compute the coordinatewise products with $`a`$ in parallel and XOR their parity into an arbitrary target. Reverse every calculation except the parity XOR. This erases the temporary records and cancels any phases of the equality calculations.

Thus a clean supply gives exact lookup with constant T-depth, $`O(\sqrt M)`$ T gates and $`O(M/(p+1))`$ elementary gates. Inserting these lookups into [Section 3](03-state-preparation.md) gives **constant T-depth for state preparation with initialized workspace** at the same accuracy and count orders. The number of calls and the suffix synthesis lengths are absolute constants. This deduction gives the clean upper bound for arbitrary targets. [Theorems 7–9](02-results.md#28-initialization-at-fixed-accuracy) compare the two models on specific families.

## 9.2. Which bounds were already known?

[Hopf Frame Compilation, Theorem 3](../REFERENCES.md#hopf-frame-compilation) gives exact Boolean lookup at the same T-depth and T-count orders. Sections 4–7 develop its signed-clock construction for this paper. The rectangular CNOT synthesis in §8.1 gives the scalar gate count directly. Sections 8.5–8.8 handle smaller budgets down to the output wires alone. The [source map](../PROVENANCE.md) separates the common ingredients from the direct state construction.

[Gosset, Kothari and Wu](../REFERENCES.md#gkw) give optimal T-count for state preparation, including its dependence on accuracy. We use their sign-column method at fixed accuracy. The ten output qubits that select the columns also carry the final complex suffix. This lets the amplification error stay entirely within the output register.

[Low, Kliuchnikov and Schaeffer](../REFERENCES.md#lks), Appendix C, already give arbitrary-target lookup with $`O(\sqrt M)`$ T gates and dirty qubits. Their second tradeoff at $`b=\lambda=1`$ gives an ordinary-depth upper bound of $`O(\sqrt M+\log^2 M)`$ in our notation. Ordinary depth includes the intervening Cliffords. An upper bound on it cannot rule out shallow T-depth. Here the contribution is a simultaneous guarantee on T-depth, both counts and the state of the workspace.

The width dependence also has antecedents. Section 5 of [Low, Kliuchnikov and Schaeffer](../REFERENCES.md#lks) counts Pauli rotations and a final Clifford. At fixed error the resulting bound has a subtraction of order $`q^2`$ in the lower bound on the width–T-count product, where $`q`$ is physical width. [Section 8.9](08-counts.md#89-a-common-hard-target-across-budgets) records the images of only the output generators, then compresses their Pauli relations to treat all widths together. [Nie and Zi](../REFERENCES.md#nie-and-zi) give size $`O(2^p/\log(p+m))`$ for a scalar Boolean oracle with $`p`$ input bits and $`m`$ ancillas in their stated range. Their depth metric counts ordinary circuit layers.

**Where the clock construction matters.** For a bank of size $`H=2^s`$, the direct method of §5.1 alone has depth $`O(\log^2(s+2))`$ and volume $`O(H\,\mathrm{poly}(s))`$. Applying the three-block normalization of §7.3 to that method gives linear volume while retaining its depth. Thus even the elementary method suffices when $`N/W^2`$ dominates $`\log^2(n+2)`$. The signed clocks extend the matching depth bounds to much larger widths, including the sublogarithmic example in [Theorem 3](02-results.md#24-the-workspace-tradeoff).

The catalytic constructions of [Folkertsma et al.](../REFERENCES.md#fmss) include diagonal gates at fixed levels of the Clifford hierarchy. A general truth table can have degree increasing with the address length. Applying a fixed-level result to this problem would require additional control of the level dependence.

## 9.3. Limits of a classical degree argument

The optimality analysis of [Dutta et al.](../REFERENCES.md#dutta) uses a decomposition through multicontrolled Toffoli and Toffoli gates. For a circuit of affine gates and $`h`$ parallel Toffoli layers, fix all auxiliary inputs to constants. Each wire is a Boolean polynomial in the remaining input bits. Affine gates preserve the maximum degree and a Toffoli layer can at most double it. Computing AND on $`p`$ inputs therefore requires $`h\ge\lceil\log_2 p\rceil`$.

In a general Clifford+T circuit, Hadamards between phase layers can create superpositions and interfere them later. Individual intermediate wires need not have a Boolean value. The induction on polynomial degree does not give a lower bound on the native T-depth in [Section 2](02-results.md).

## 9.4. What remains open?

At width $`\Theta(\sqrt N)`$, can one achieve constant T-depth with *only borrowed* auxiliary qubits and both optimal counts? More generally, can one remove the additive $`d(n)`$ in Theorem 3? The lower bound from the number of available T sites already matches the construction when $`N/W^2=\Omega(d(n))`$. It leaves a gap close to square-root width. Even an answer for exact scalar lookup would be informative. A positive answer there would transfer to state preparation through Section 3. A lower bound for that particular lookup would still leave other ways to prepare a state.

[Theorem 4](02-results.md#25-deterministic-classical-preprocessing) bounds compilation time in terms of the explicit input table. That table already has $`2^n`$ entries. The clock searches have large constants, the Clifford networks may be deep and the fastest construction uses exponentially many borrowed qubits. An implementation for a particular device would also need to account for connectivity and the cost of Clifford layers. Theorem 1 prescribes a single vector at fixed error. It places no approximation requirement on the remaining columns of the output unitary.

The [cubic phase family](16-fixed-depth.md) gives a different fixed-error question. Without gate caps, exact operator return raises the typical minimum T-depth from one to four. With the [shared Hadamard and T budgets](17-gate-budgets.md), it rises from one to linear. The targets use only polynomially many gates. Neither conclusion rules out a constant-depth preparation of every target at the larger count budgets of Theorem 1.

Can the initialization gap grow at fixed error when gate counts and width are free? [§16.6](16-fixed-depth.md#166-the-cost-of-one-clean-layer) rules out starting from an exact one-layer preparation with clean helpers returned to zero. Exact clean depth two is open. The [minor inequalities](13-lower-bounds.md#136-a-limit-of-the-minor-bounds) used for the one-qubit separation have a specific limitation here.

## 9.5. A conditional lower bound for typical states

One can exclude five layers for a Haar-random state using an external result. This consequence is separate from the cubic separations. Assume the [signed-law theorem for two native layers](../REFERENCES.md#signed-correlations). At error $`1/64`$ and with operator return $`V=U\otimes I_b`$, a Haar-random state needs at least **six** T layers with probability $`1-\exp(-\Omega(N))`$, regardless of borrowed width and counts.

The premise concerns two native T layers with intervening Cliffords. Dress a commuting family of input Pauli probes and one of output probes by a native layer at each end. Their signed, normalized Choi correlations indexed by $`\ell`$ bits have an entrywise $`\eta`$-approximation described by $`\mathrm{poly}(\ell,1+\log(1/\eta))`$ bits, independent of width. We show how to obtain a complete measurement distribution of a prepared state from such a record.

**Cancel the fifth layer.** Pad shorter circuits with empty layers. Transport the physical Z space through the final Clifford to obtain a maximal commuting label space $`L`$. Probes in $`L`$ pull back to Z strings that commute with the fifth layer. Let $`S`$ be the projection of $`L`$ onto the data. Under symplectic orthogonality,

```math
v\in S^\perp
\iff (v,0)\in L^\perp=L .
```

Thus $`S^\perp\subseteq S`$. A maximal commuting subspace of $`S/S^\perp`$ lifts to an $`n`$-dimensional commuting data space. Choose generators $`P_i`$ and lifts $`P_i\otimes B_i`$ in $`L`$. The $`B_i`$ commute since the lifts and the $`P_i`$ do. Superscripts below select products of generators.

For $`a,v\in\mathbb F_2^n`$, choose output probes $`P^a\otimes B^a`$ and input probes $`Z^v\otimes B^a`$. The two families commute separately. Transpose the input observable in the Choi convention, including the signs of any Y factors. By full return the paired borrowed factors cancel from the normalized transfer entries, leaving

```math
m(a,v)=2^{-n}\mathrm{Tr}(P^a U Z^v U^\dagger).
```

Layers one and four dress the probes around layers two and three. The premise applies with $`\ell=2n`$. If independent probe labels are needed, add idle Bell pairs with matching Z probes at both ends, giving transfer factor one.

**Recover the distribution.** Expand the zero-input projector and the joint eigenprojectors of the $`P_i`$. The probabilities for $`U|0^n\rangle`$ in that basis are

```math
p_y=2^{-n}\sum_{a,v}(-1)^{a\cdot y}m(a,v).
```

At $`\eta=2^{-3n}`$ the absolute error is at most $`2^{-2n}`$ per entry, or $`2^{-n-1}`$ in half the $`\ell_1`$ norm. Recording the signed basis generators costs another $`O(n^2)`$ bits.

Fix any predicted vector and basis. Pair the $`N`$ entries in disjoint pairs $`(i,j)`$ with the larger prediction first. By [§8.4](08-counts.md#84-worst-case-lower-bounds), Haar probabilities are $`X_i/\sum_j X_j`$ for independent mean-one exponentials. In each pair $`X_j-X_i\ge1`$ with probability $`1/(2e)`$. By exponential concentration, except with probability $`\exp(-\Omega(N))`$, at least $`N/16`$ pairs have this reversal and the total mass is at most $`3N/2`$. Each reversal costs at least $`1/\sum_j X_j`$ in the sum of absolute errors. Half that sum is therefore at least $`1/48`$, exceeding $`1/64+2^{-n-1}`$ for large $`n`$. Measurement cannot increase trace distance. A union bound over the $`2^{\mathrm{poly}(n)}`$ records and bases proves the conditional claim.

[Next · State preparation at arbitrary precision](10-precision.md)
