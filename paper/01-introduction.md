# 1. Introduction

An arbitrary $`n`$-qubit pure state has exponentially many amplitudes. Even at constant error, preparing a worst-case state requires exponentially many T gates. How much of that non-Clifford work has to be sequential if the computer has no spare qubits initialized to zero?

We show that $`2^{O(\sqrt{\log\log(n+4)})}`$ sequential T layers suffice. The same circuit attains the optimal worst-case orders for both T-count and total elementary gate count. It borrows $`O(2^{n/2})`$ qubits. Their joint state can be unknown and entangled with the rest of a computation. The circuit acts exactly as the identity on this workspace. Only the output register needs an initial state.

The distinction between an initialized and a borrowed qubit matters even for a single control. A CNOT into a zero wire records the control bit. A CNOT into a borrowed wire records a change whose starting value is unknown. A second use of the same wire can cancel the starting value. [Low, Kliuchnikov and Schaeffer](../REFERENCES.md#lks) use this principle for table lookup. We extend the idea to a set of quantum counters whose unknown phase labels need not agree.

## 1.1. The resource question

At fixed accuracy, [Gosset, Kothari and Wu](../REFERENCES.md#gkw) give the optimal T-count $`O(2^{n/2})`$ for arbitrary states. Their discussion asks how T-count trades against workspace, whether it can coexist with the optimal total gate count $`O(2^n/n)`$ and raises T-depth as a separate question. We impose both counts on one circuit. We additionally require a sublogarithmic number of T layers and exact return of every borrowed wire.

The initialization constraint is central. With a supply of clean qubits, the flattening theorem of [Folkertsma and Speelman](../REFERENCES.md#fs) leads to a constant-T-depth comparison at the same count orders. [Section 9](09-discussion.md) gives that deduction. Whether constant T-depth is possible at the same counts with only borrowed workspace remains open.

The number of available wires changes the answer at smaller widths. Write $`N=2^n`$. When the total width $`q`$ lies between $`n`$ and $`\sqrt N`$, a Haar-random target requires $`\Omega(N/q)`$ T gates with high probability, so at least order $`N/q^2`$ T layers. We match that depth up to an additive $`2^{O(\sqrt{\log\log(n+4)})}`$ term. For example, at width $`\sqrt N/(\log n)^{1/4}`$ the optimal worst-case T-depth is $`\Theta(\sqrt{\log n})`$. Both count bounds for that width are attained in the same circuit.

## 1.2. How the construction works

**Use the output twice.** First prepare a real vector whose entries are the norms of the target's complex blocks. Ten output wires index an equal-weight average of sign-modulated Walsh columns. A single amplification step moves this average close to the desired real vector with those ten wires close to zero. The same wires then hold the complex amplitudes within each block. We bound the error on the entire vector throughout. This reduces state preparation at fixed accuracy to a constant number of coherent Boolean lookups.

**Read changes in unknown clocks.** An indicator has one output bit per address. To toggle a particular row we count how many positions differ from that row. A separate clock per position makes the count parallel, but the clocks have unrelated unknown eigenvalues. The signed cycle forces their eigenlabels to be odd modulo a power of two. We extract ratios of these odd labels, align the phases and compare two readings of an arbitrary counter. Equality of the readings detects a match independently of both the initial counter value and the clock labels. The clocks factor out exactly at the end.

**Pay for initialization and gates.** Short relative readout temporarily needs initialized qubits. We use a reversible permutation of registers to perform its completed XOR with only arbitrary inputs. A direct construction already gives sublogarithmic T-depth. A recursion on smaller indicators gives the stronger exponent. Finally we split the address in two and group repeated binary patterns in a rectangular CNOT network. This last step preserves the T layers while reducing the total gate count.

**Adapt to the width.** With smaller banks we select a block of the truth table at a time. One pair of indicators serves the entire traversal. With no external wires we first set aside two outputs. They supply the target and helper of a sign operation on the other outputs. They then receive their final amplitudes. Splitting the last rotation into a mean and a difference frees one of the two wires for each lookup. [Section 8](08-counts.md#85-selecting-a-block-of-a-truth-table) gives the construction and the counting argument.

**Generate the circuit from the amplitudes.** A deterministic choice of Walsh signs and a fixed set of single-qubit words turn the input amplitudes into explicit truth tables. [Theorem 4](02-results.md#25-deterministic-classical-preprocessing) bounds the entire classical computation, including the clock choices and the native schedule, by $`N\,\mathrm{poly}(\log N)`$ bit operations on an explicit amplitude table.

The following sections start with the state theorem and then establish the lookup it uses. Readers interested primarily in exact reversible operations can begin with [Theorem 2](02-results.md) and continue to [Section 4](04-lookup.md).

[Next · Computational model and main results](02-results.md)
