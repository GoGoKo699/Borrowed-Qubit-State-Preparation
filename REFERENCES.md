# References

The notes below identify the specific ingredients used in the [manuscript](README.md). The [source history](PROVENANCE.md) records where the earlier versions of the construction can be found.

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
