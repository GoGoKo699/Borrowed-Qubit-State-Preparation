# References

The notes below identify the specific ingredients used in the [manuscript](README.md). The [source history](PROVENANCE.md) records where the earlier versions of the construction can be found.

## Hopf Frame Compilation

Ruge Lin, [Sublogarithmic T-Depth for Quantum State Preparation and Hopf Frames](https://github.com/GoGoKo699/Hopf-Frame-Compilation/tree/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877), Hopf Frame Compilation, v1.1.0 (2026).

The [original statements](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/d4c1278b6dfa73f239ae7bb9055ce597f8c7d877/manuscript/PUBLICATION_SCOPE.md) give the complete-frame theorem (Theorem 2), its state corollary (Theorem 1) and exact lookup (Theorem 3). Our Theorem 2 specializes the lookup to a scalar output and includes an elementary gate bound. The [provenance map](PROVENANCE.md) identifies the clock, routing, rotation and lower-bound arguments used here. The later [fixed-precision frame corollary](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/9fb3ae1c823209bbd30a1503298771cd3b260585/docs/JOINT_RETURN_FRAMES.md) removes the initialized helper with joint operator error. The [exact-return frame theorem](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/9fb3ae1c823209bbd30a1503298771cd3b260585/docs/ZERO_CLEAN_FRAMES.md) uses a separate layerwise construction. Neither later result is an input to this paper.

## Signed correlations

Ruge Lin, [Signed endpoint laws for two arbitrary native T banks](https://github.com/GoGoKo699/Hopf-Frame-Compilation/blob/9fb3ae1c823209bbd30a1503298771cd3b260585/research/depth/TWO_BANK_SIGNED_LAW.md), Hopf Frame Compilation, revision 9fb3ae1.

[§9.5](paper/09-discussion.md#95-a-conditional-lower-bound-for-typical-states) assumes this signed-law theorem for its six-layer lower bound on Haar-typical states. Theorems 1–9 do not use it.

## GKW

David Gosset, Robin Kothari and Kewen Wu, [Quantum State Preparation with Optimal T-Count](https://arxiv.org/pdf/2411.04790), [Quantum 10, 2168 (2026)](https://doi.org/10.22331/q-2026-07-22-2168).

Theorems 1.1 and 4.1 give the T-count comparison and lower bound. See the discussion on page 7 for the simultaneous counts, the ancilla tradeoff and T-depth. Lemmas 3.2, 3.4 and 3.5 and §3.3 give the sign-column, residual and amplification approach behind [Section 3](paper/03-state-preparation.md). For earlier work on reduction to Boolean queries see Gregory Rosenthal, [Efficient Quantum State Synthesis with One Query](https://arxiv.org/abs/2306.01723).

## LKS

Guang Hao Low, Vadym Kliuchnikov and Luke Schaeffer, [Trading T gates for dirty qubits in state preparation and unitary synthesis](https://arxiv.org/pdf/1812.00954).

Appendix C, Theorems 1 and 2, gives the dirty indicator and data lookup constructions behind [Section 4](paper/04-lookup.md). The comparison in [Section 9](paper/09-discussion.md) uses a single output bit. Section 5, equations (13)–(15), gives the Pauli counting argument behind our [width-dependent lower bound](paper/08-counts.md#89-a-common-hard-target-across-budgets).

## Barenco

A. Barenco, C. H. Bennett, R. Cleve, D. P. DiVincenzo, N. Margolus, P. Shor, T. Sleator, J. Smolin and H. Weinfurter, [Elementary gates for quantum computation](https://arxiv.org/abs/quant-ph/9503016).

Lemma 7.3 gives the split of a multicontrolled gate with one extra bit. [§8.7](paper/08-counts.md#87-exact-lookup-with-one-borrowed-bit) only needs a polynomial-cost recursion with exact borrowed return.

## Nie and Zi

Junhong Nie and Wei Zi, [Nearly optimal quantum circuits for Boolean oracles](https://arxiv.org/abs/2607.28402).

See the general total-function size and depth bounds in the abstract for the comparison in [§9.2](paper/09-discussion.md#92-which-bounds-were-already-known).

## Circuit ingredients

* Mikko Möttönen, Juha J. Vartiainen, Ville Bergholm and Martti M. Salomaa, [Transformation of quantum states using uniformly controlled rotations](https://arxiv.org/abs/quant-ph/0407010). Compare the rotation decomposition with the tree in [§3.4](paper/03-state-preparation.md#34-writing-complex-suffixes-with-the-correct-phase). We retain the absolute phase of each block in its last two Z rotations.
* Matthew Amy, Dmitri Maslov, Michele Mosca and Martin Roetteler, [A meet-in-the-middle algorithm for fast synthesis of depth-optimal quantum circuits](https://arxiv.org/abs/1206.0758). Background on meeting forward and backward searches. We used a numerical search on Bloch axes to find candidate words. The [integer certificate](tests/test_axes.py) checks their errors independently. We make no optimality claim for the words.
* Peter Selinger, [Quantum circuits of T-depth one](https://arxiv.org/abs/1210.0974). Background on parallel phases of parities. [§5.1](paper/05-clocks.md#51-elementary-tools-with-borrowed-work) gives the identity for an arbitrary initial value on the phase wire.
* Maxime Remaud and Vivien Vandaele, [Ancilla-free Quantum Adder with Sublinear Depth](https://arxiv.org/abs/2501.16802). Compare Algorithm 3 with the modular ladder in §5.1. We give the carry calculation and the scheduling argument used here.
* Wassily Hoeffding, [Probability Inequalities for Sums of Bounded Random Variables](https://doi.org/10.1080/01621459.1963.10500830). [§5.2](paper/05-clocks.md#52-short-relative-extraction) derives the bounded-sum estimate for selecting the probes.

## PMH

K. N. Patel, I. L. Markov and J. P. Hayes, [Efficient Synthesis of Linear Reversible Circuits](https://arxiv.org/pdf/quant-ph/0302002).

Theorem 1 concerns square reversible maps. [§8.1](paper/08-counts.md#81-a-rectangular-cnot-construction) adapts the blocking idea to a rectangular binary matrix acting between two existing banks.

## FS

Marten Folkertsma and Florian Speelman, [Shallow quantum circuits are deeper than you think](https://arxiv.org/pdf/2612.02413).

Theorem 1.1 and Corollary 6.4(ii) provide the depth reduction with fanout. [§9.1](paper/09-discussion.md#91-what-changes-with-initialized-workspace) derives the initialized-workspace state preparation comparison.

## FMSS

Marten Folkertsma, Ian Mertz, Sergii Strelchuk and Sathyawageeswar Subramanian, [Fast Cliffords When Your Quantum Memory Is Full](https://arxiv.org/abs/2609.40144).

[§9.2](paper/09-discussion.md#92-which-bounds-were-already-known) discusses the scope of the fixed-level catalytic construction.

## Dutta

Suman Dutta, Anik Basu Bhaumik, Anupam Chattopadhyay and Subhamoy Maitra, [Optimal T-depth Quantum Circuits for Implementing Arbitrary Boolean Functions](https://reference-global.com/article/10.2478/qic-2025-0032?tab=article).

See the published definition of optimality through multicontrolled Toffoli and Toffoli decompositions. [§9.3](paper/09-discussion.md#93-limits-of-a-classical-degree-argument) discusses the gate model.

## Walsh

K. de Leeuw, Y. Katznelson and J.-P. Kahane, *Sur les coefficients de Fourier des fonctions continues*, C. R. Acad. Sci. Paris, Sér. A **285**, 1001–1003 (1977). This is an antecedent for majorizing coefficients by a bounded function. [§10.2](paper/10-precision.md#102-a-bounded-walsh-transform) proves the finite dyadic Walsh result used here with a deterministic choice of signs.

## Rotation synthesis

* Jean Bourgain and Alex Gamburd, [A Spectral Gap Theorem in SU(d)](https://arxiv.org/abs/1108.6264), Theorem 1. Aram W. Harrow, Benjamin Recht and Isaac L. Chuang, [Efficient Discrete Approximations of Quantum Gates](https://arxiv.org/abs/quant-ph/0111031), Theorem 1. [§11.1](paper/11-rotations.md#111-a-fixed-alphabet) checks algebraicity and density before applying spectral expansion and the word-length bound.
* Christopher M. Dawson and Michael A. Nielsen, [The Solovay–Kitaev algorithm](https://arxiv.org/abs/quant-ph/0505030). [§12.6](paper/12-word-lookup.md#126-deterministic-synthesis-time) uses a bounded number of balanced commutator refinements starting from a shared net.
* Francisca Vasconcelos, [Depth-Optimal Quantum Compilation](https://arxiv.org/abs/2609.34659). Proposition 2 gives the exact amplification identity of [§11.7](paper/11-rotations.md#117-exact-amplification-and-return-of-the-key). Theorem 8 gives a logarithmic-depth approximation in the bit precision for Z rotations. Here exact amplification of the chosen algebraic word permits exact workspace return. [§14.3](paper/14-initialization.md#143-faster-comparison-at-linear-size) uses [FS](#fs) and a separate summation to keep both width and elementary size linear in the precision for a single rotation.

## Controlled preparation

Soichiro Yamazaki, Seiseki Akibue and Kaoru Sano, [Multi-qubit controlled gate synthesis without T-count overhead in the small-error limit](https://arxiv.org/pdf/2603.14202v3), Theorem 1. For $`p`$ address bits and maximum even individual synthesis cost $`m`$, their multiplexer construction uses $`m+O(\sqrt{2^p(m+1)})`$ T gates with $`O(m+p+1)`$ clean and $`O(\sqrt{2^p(m+1)})`$ dirty auxiliaries, all restored exactly. The square-root T-count scale has this precedent. [Sections 11](paper/11-rotations.md) and [12](paper/12-word-lookup.md) require no initialized helpers, account for every elementary gate and track width and T-depth. We claim no improvement in their leading coefficient.

Pei Yuan and Shengyu Zhang, [Optimal (controlled) quantum state preparation and improved unitary synthesis by quantum circuits with any number of ancillary qubits](https://arxiv.org/abs/2202.11302), Quantum **7**, 956 (2023). Their cost model uses arbitrary single-qubit gates and CNOT and counts ordinary depth. [Section 15](paper/15-loading.md) gives a borrowed-workspace Clifford+T bound for this established task.

## Phase polynomials and scheduling

* Cody Jones, [Novel constructions for the fault-tolerant Toffoli gate](https://arxiv.org/abs/1212.5069), §II. The four-T Toffoli construction is background for the phase correction in [§16.1](paper/16-fixed-depth.md#161-one-initialized-qubit-per-ccz-state). Our task there is to prepare a product of CCZ states without measurements.
* Matthew Amy, Dmitri Maslov and Michele Mosca, [Polynomial-time T-depth Optimization of Clifford+T circuits via Matroid Partitioning](https://arxiv.org/abs/1303.2042). See the scheduling of linear Boolean functions in a phase polynomial. [§17.1](paper/17-gate-budgets.md#171-scheduling-a-minimum-list) needs only a sequence of independent subsets.
* Earl T. Campbell and Mark Howard, [A unified framework for magic state distillation and multi-qubit gate-synthesis with reduced resource cost](https://arxiv.org/pdf/1606.01904#page=16), Example III.3, Eq. (112). Their synthesis matrix for $`\mathrm{CCZ}\otimes T`$ supplies the seven columns used in [§16.2](paper/16-fixed-depth.md#162-parity-lists-for-cubic-phases). We schedule them on mixed triples and keep track of the residual work phase.
* Luke Heyfron and Earl T. Campbell, [An Efficient Quantum Compiler that reduces T count](https://arxiv.org/pdf/1712.01557), Eqs. (7) and (11). The signature tensor records phases modulo diagonal Cliffords. Compare the commuting rotations in [§16.4](paper/16-fixed-depth.md#164-counting-the-commuting-phases) and the repeated differences in [§17.4](paper/17-gate-budgets.md#174-allowing-extra-hadamards).

## Testing the helpers

* Junjie Chen, Yuxuan Yan and You Zhou, [Magic of quantum hypergraph states](https://arxiv.org/pdf/2308.01886#page=7), Definition 3. The [cubic ensemble](paper/02-results.md#28-initialization-at-fixed-accuracy) is the random three-uniform hypergraph ensemble with edge probability one half.
* Bonan Su, Li Zhou, Yuan Feng and Mingsheng Ying, [Borrowing Dirty Qubits in Quantum Programs](https://arxiv.org/pdf/2508.17190#page=9), Theorem 6.1. Compare the Bell test for exact uncomputation with a spanning set of other inputs. [§16.8](paper/16-fixed-depth.md#168-three-layers-with-a-reference) fixes one data input and allows error.
* Holger F. Hofmann, [Complementary classical fidelities as an efficient criterion for the evaluation of experimentally realized quantum operations](https://arxiv.org/abs/quant-ph/0409083), Eqs. (15)–(16). [§16.11](paper/16-fixed-depth.md#1611-complementary-bases) applies the complementary-basis bound to the target component of the circuit, retaining the probability of the data outcome.

## Lampert

Amichai Lampert, [Slice rank and analytic rank for trilinear forms](https://arxiv.org/html/2404.19704v2), Theorem 1.2.

For trilinear forms over any finite field, this theorem bounds slice rank in terms of analytic rank. [§§16.9–16.10](paper/16-fixed-depth.md#169-pairing-the-central-parities) use it for the central parities and for packing biased differences of cubics. [§17.4](paper/17-gate-budgets.md#174-allowing-extra-hadamards) applies it over the binary field when additional Hadamards permit interfering paths. The [minimum-Hadamard argument](paper/17-gate-budgets.md#173-the-price-at-the-hadamard-minimum) is elementary.

## Counting and arithmetic

Uli Walther, [Lecture notes on Abstract Algebra](https://www.math.purdue.edu/~walther/teach/453/2023/453notes.pdf#page=115), Spring 2023, p. 115. The Sylvester determinant and its product formula are the standard identities used in [§13.5](paper/13-lower-bounds.md#135-approximate-return-for-typical-targets). Taking the lowest nonzero coefficient after a shift keeps the multiplicities needed in the return argument.

Gregory Rosenthal, [Efficient Quantum State Synthesis with One Query](https://arxiv.org/abs/2306.01723), Theorems 1.7–1.8. In the stated precision range the optimal total size order $`Nk/n`$ is attainable over a suitable finite basis with ancillary space. [Theorem 5](paper/02-results.md#26-precision-and-workspace) fixes the basis, imposes a workspace budget and attains both count orders on the same circuit.

David Gosset, Vadym Kliuchnikov, Michele Mosca and Vincent Russo, [An algorithm for the T-count](https://arxiv.org/abs/1308.4134), and Michael Beverland, Earl Campbell, Mark Howard and Vadym Kliuchnikov, [Lower bounds on the non-Clifford resources for quantum computations](https://arxiv.org/abs/1904.01124), give background on channel denominators and dyadic bounds. See also the [project antecedents](PROVENANCE.md#precision-and-initialization) for the determinant argument. [Section 13](paper/13-lower-bounds.md) derives the needed layer bound and its application to state preparation.
