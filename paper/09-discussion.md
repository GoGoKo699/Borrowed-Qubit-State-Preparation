# 9. Discussion at fixed accuracy

The state preparation bound depends on two features of the model. Clifford gates can be sequential between T layers, and the output register has a known initial state. Only the output needs that initialization. The following comparisons separate the roles of these assumptions.

## 9.1. What changes with initialized workspace?

A useful comparison follows from [Folkertsma and Speelman](../REFERENCES.md#fs), Theorem 1.1 and Corollary 6.4(ii). Their results supply exact implementations of logarithmic-depth bounded-arity circuits at constant depth with fanout and $`2^{O(\log^2 p)}`$ initialized space for input length $`p`$. A fanout gate can be expanded into CNOTs, with no additional T layers. We give the deduction for our parameters here.

Take a $`p`$-bit address with $`M=2^p`$. The following circuit uses $`O(\sqrt M)`$ **initialized** helpers.

1. Split each address half in two. For each of the four fields compute all its equality bits, one per possible value. A single equality has a bounded-arity circuit of depth $`O(\log(p+2))`$ by a balanced tree of Toffolis. Apply the cited result to each such circuit. Copy the controls in the computational basis by CNOT into private zero wires and run all these circuits in parallel. The copies remain coherent. Width and T-count are $`2^{p/4+O(\log^2(p+2))}=o(\sqrt M)`$. Even quadratic elementary Clifford cost in the width of each individual circuit fits this estimate after summation.
2. Combine the equality bits for the first two fields by all pairwise ANDs. Do the same for the other two fields. Use initialized copies of the controls so all Toffolis can act on disjoint triples. This gives the two half-address indicators $`a,b`$ at constant T-depth and $`O(\sqrt M)`$ additional width and gates.
3. For the truth matrix $`D`$ of [§4.3](04-lookup.md#43-from-two-indicators-to-one-arbitrary-truth-table), compute $`Db`$ into a zero bank using [§8.1](08-counts.md#81-a-rectangular-cnot-construction). Compute the coordinatewise products with $`a`$ in parallel and XOR their parity into an arbitrary target. Reverse every calculation except the parity XOR. This erases the temporary records and cancels any phases of the equality calculations.

Thus a clean supply gives exact lookup with constant T-depth, $`O(\sqrt M)`$ T gates and $`O(M/(p+1))`$ elementary gates. Inserting these lookups into [Section 3](03-state-preparation.md) gives **constant T-depth for state preparation with initialized workspace** at the same accuracy and count orders. The number of calls and the suffix synthesis lengths are absolute constants. This comparison is our deduction from the cited result. It gives no lower bound separating initialized and borrowed circuits.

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

The next sections let the requested precision grow. The [one-qubit separation](14-initialization.md) concerns that regime. It coexists with the fixed-error question above.

[Next · State preparation at arbitrary precision](10-precision.md)
