# 8. Simultaneously optimal gate counts

The depth proof leaves one potentially expensive operation in each Boolean query. It applies a binary matrix to a bank of arbitrary bits and XORs the result into a second bank. At an address length of $`p`$ bits, writing out the matrix as one CNOT per nonzero entry could take order $`2^p`$ gates. We save a factor of order $`p`$ by treating columns in blocks. This suffices for the entire state preparation circuit.

## 8.1. A rectangular CNOT construction

Let $`D`$ have $`H`$ rows and $`J`$ columns. We implement the linear map

```math
(X,h)\longmapsto(X,h\oplus DX)
```

without any helper wires. The construction adapts the blocking idea of [Patel, Markov and Hayes](../REFERENCES.md#pmh). Put $`q=\max(H,J)`$ and $`u=\max(1,\lfloor(\log_2 q)/2\rfloor)`$. Split the columns into blocks of at most $`u`$ consecutive columns. For a given block, group the rows according to their pattern on that block. Ignore the all-zero pattern.

For each remaining group choose one representative row $`r`$. Every target in the group should receive the same parity of the current control block. Execute three steps.

1. XOR the original $`h_r`$ into all other target bits in that group.
2. XOR the selected control bits into $`h_r`$ to form the required parity on top of its old value.
3. Repeat step 1 using the new $`h_r`$.

For every nonrepresentative the old value of $`h_r`$ occurs twice and cancels. The representative itself has exactly the desired update. This works on arbitrary bank contents, including values left by earlier column blocks. Each block costs at most $`2H+u2^u=O(q)`$ CNOTs. There are $`\lceil J/u\rceil`$ blocks, so the cost is

```math
O\!\left(q+\frac{qJ}{\log_2(q+2)}\right).
```

Reversing the CNOT list has the same cost. This argument counts elementary gates and places no limit on the number of sequential CNOTs within a Clifford interval.

## 8.2. Completing the lookup proof

For the balanced split in [§4.3](04-lookup.md) we have $`HJ=M=2^p`$, $`q=\Theta(\sqrt M)`$ and $`\log_2(q+2)=\Theta(p+1)`$. Each rectangular map costs $`O(M/(p+1))`$ gates.

In the bilinear operation of §4.4, exactly four of the eight parity patterns require $`DX`$. Compute and undo the map for each of these four patterns. The remaining CNOTs and Hadamards cost $`O(H+1)`$ per pattern. The four evaluations together have at most 32 T layers outside the indicators. All phase gates act on distinct private bits within each layer. The rectangular map changes neither this schedule nor the T-count.

The four indicator visits have combined volume $`O(\sqrt M)`$ by [§7.3](07-depth.md). They have combined T-depth $`O(d(p))`$. The two arbitrary banks and the phase bits need $`H+J+H=O(\sqrt M)`$ wires, plus $`O(\sqrt M)`$ private indicator helpers. Since $`\sqrt M=O(M/(p+1))`$, the resulting query has

```math
\begin{aligned}
T,\ b&=O(\sqrt M),\\
G&=O(M/(p+1)),\\
D_T&=O(d(p)).
\end{aligned}
```

The address, both banks and every helper are restored. The four evaluations give exactly the required XOR on the target, so this completes Theorem 2.

## 8.3. One state preparation circuit

[Section 3](03-state-preparation.md) uses a constant number of scalar queries on at most $`n`$ bits, including those inside actual inverses. The finite suffix list can be very large, but its size and all its local synthesis costs are independent of $`n`$. We reuse the borrowed pool only at completed boundaries. The function $`2^p/(p+1)`$ is nondecreasing for integer $`p\ge0`$. Summing the query costs, adding $`O(n)`$ elementary Clifford gates and $`O(1)`$ additional T gates, and including the separate borrowed sign target gives

```math
\begin{aligned}
T,\ b&=O(2^{n/2}),\\
G+T&=O(2^n/n),\\
D_T&=O(d(n)).
\end{aligned}
```

Every step used to reduce the count is exact. In particular the linear maps act only on the banks already allocated in §4. The same circuit therefore satisfies the vector error and exact factorization in Theorem 1.

## 8.4. Worst-case lower bounds

**T-count.** Fix all borrowed inputs to zero. The output then has the form $`U|0^n\rangle\otimes|0^b\rangle`$. For normalized vectors their trace distance is at most their Euclidean distance. Hence [Gosset, Kothari and Wu](../REFERENCES.md#gkw), Theorem 4.1, applies at fixed accuracy and gives $`T=\Omega(\sqrt N)`$. Specializing the borrowed input is valid because the circuit must work on every borrowed state.

**Total count.** A circuit of at most $`s`$ elementary gates touches at most $`2s`$ auxiliary wires. Label them by first use after specializing to zero. Over the fixed one- and two-qubit alphabet, the number of words of length at most $`s`$ is at most

```math
2^{O((s+1)\log_2(n+s+2))}.
```

One output vector within distance $`\eta=1/64`$ of a target must have squared overlap at least $`1-\eta^2`$ with it. For a fixed output and a Haar-uniform target in dimension $`N`$, this event has probability $`(\eta^2)^{N-1}`$. To see this, align the fixed output with the first coordinate. The squared overlap is distributed as $`E_1/\sum_{i=1}^N E_i`$ for independent mean-one exponential variables obtained by normalizing a complex Gaussian vector. Conditioning on $`E_2,\ldots,E_N`$ and integrating the exponential tail gives the stated probability.

Covering every target therefore requires $`(s+1)\log_2(n+s+2)=\Omega(N)`$. For $`s\le N`$ the logarithm is $`O(n)`$, and for $`s>N`$ the desired lower bound holds immediately. Thus $`s=\Omega(N/n)`$, even if the number of available borrowed wires is unrestricted.

These two lower bounds concern worst-case counts. Neither argument gives a growing lower bound on native T-depth.

[Next · Discussion](09-discussion.md)
