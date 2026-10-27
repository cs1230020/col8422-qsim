# Complexity Argument (Written Before Graded Benchmarking)

**Course:** COL8422 Quantum Computing Systems — Project Part 1  
**Deliverable:** Pre-benchmarking theoretical complexity analysis and predicted crossover points against Qiskit Aer statevector.

---

## Baseline to Beat: Qiskit Aer Statevector (fp64)

- **Asymptotic Complexity:**
  - **Memory:** $O(2^n)$ complex amplitudes ($2^n \times 16$ bytes for double precision).
    - $n = 28$: $\approx 4.29\text{ GB}$
    - $n = 30$: $\approx 17.18\text{ GB}$
    - $n = 31$: $\approx 34.36\text{ GB}$
    - $n = 32$: $\approx 68.72\text{ GB}$ (exceeds the 48 GB evaluation memory limit).
  - **Time:** $O(g \cdot 2^n)$ for a circuit with $g$ gates. Each single-qubit gate touches $2^{n-1}$ pairs; two-qubit gates touch $2^{n-2}$ pairs.
- **Hardware Bound on Evaluation Machine (16 cores, 48 GB RAM limit):**
  - Aer statevector runs out of memory (OOM) at $n = 31\text{--}32$.

---

## Backend A: Statevector Simulator (Owner: Member A)

### Assigned Circuit Class
- **Random universal circuits:** Haar-random $U_3$ single-qubit gates followed by a 1D CNOT ladder at each layer, total depth $D = 10n$.
- Total gates: $g \approx 10n^2$ gates.

### Theoretical Cost Model
- **Statevector Representation:** Contiguous complex128 array of length $2^n$.
- **Time Complexity:** $O(n^2 \cdot 2^n)$ floating-point operations. Loops over basis states are parallelized using OpenMP across 16 threads.
- **Memory Complexity:** Exactly $16 \cdot 2^n$ bytes.

### Predicted Crossover Point vs Qiskit Aer
- **Prediction:** Crossover at $n \approx 14\text{--}18$.
- **Mechanism:** For small $n < 14$, Python harness invocation overhead dominates kernel runtime. At $n \ge 14$, our C++ statevector kernel executes tightly compiled OpenMP loops with zero intermediate Python object allocations. Qiskit Aer incorporates dynamic gate fusion and SIMD vectorization; however, on deep universal circuits ($10n$ depth), cache saturation occurs around $n = 20\text{--}24$. We anticipate our backend being competitive with Aer up to $n \approx 28\text{--}30$.
- **Where It Loses and Why:**
  - At $n \ge 31$, the physical memory limit of 48 GB is reached.
  - Universal circuits generate maximal volume-law entanglement and lack algebraic symmetry, so both statevector simulators inevitably hit the $O(2^n)$ exponential scaling wall.

---

## Backend B: Stabilizer / Tableau Simulator (Owner: Member B / Shashank)

### Assigned Circuit Class
- **Random Clifford + near-Clifford:** Random Clifford circuits with $k$ non-Clifford $T$-gates, where $k \in \{0, 5, 10, 20\}$.
- Circuit depth: $O(n)$ gates.

### Theoretical Cost Model
- **Aaronson–Gottesman Tableau:** $2n \times 2n$ binary tableau bit-packed into $64$-bit words.
  - Clifford gates update only columns/rows: single-qubit and two-qubit Clifford operations cost $O(n/64)$ word operations.
  - Pure Clifford runtime: $O(g \cdot n / 64) = O(n^2 / 64)$.
- **Near-Clifford Extension (Destabilizer Basis Decomposition):**
  - State represented as $|\psi\rangle = \sum_x \alpha_x D^x |\phi\rangle$.
  - Each $T$-gate decomposes as $T = e^{i\pi/8}(\cos(\pi/8)I - i\sin(\pi/8)Z)$, doubling the number of basis terms $T \le \min(2^k, 2^n)$.
  - Coefficients below $\epsilon = 10^{-14}$ are pruned.
  - Total time: $O(g \cdot (n/64) + k \cdot 2^k \cdot (n/64))$.
  - Memory: $O(2^k \cdot n / 64)$ bits $\ll 48\text{ GB}$ for $k \le 20$.

### Predicted Crossover Point vs Qiskit Aer
- **For $k = 0$ (Pure Clifford):**
  - Crossover: **$n \approx 8$**.
  - Beyond $n = 10$, the stabilizer runtime is polynomial ($< 1\text{ ms}$ for $n=100$), whereas Qiskit Aer scales exponentially. The stabilizer scales to $n = 1000+$ without memory penalty.
- **For $k = 5$:**
  - Max terms: $\le 32$.
  - Crossover: **$n \approx 12$**.
- **For $k = 10$:**
  - Max terms: $\le 1024$.
  - Crossover: **$n \approx 16$**.
- **For $k = 20$:**
  - Theoretical upper bound is $2^{20} \approx 10^6$ terms, but in practice many $Z_q$ stabilizers commute or share basis states, capping terms at $\approx 1.3 \times 10^5$.
  - Crossover: **$n \approx 24\text{--}26$**.
- **Where It Loses and Why:**
  - If $k > 30$ (approaching universal computation), term count $2^k$ overwhelms the tableau basis tracking, making the simulator asymptotically slower than dense statevector simulation.

---

## Backend C: Matrix Product State (MPS) Simulator (Owner: Member C)

### Assigned Circuit Class
- **Shallow QAOA on a 1D path graph:** MaxCut Hamiltonian on a 1D chain, layers $p \in \{1, 2, 3, 4, 5\}$.
- Gate layout: nearest-neighbor CNOT ladders with single-qubit $R_{ZZ}$ and $R_X$ mixer rotations.

### Theoretical Cost Model
- **Tensor Network Topology:** 1D chain of rank-3 tensors $A^{[k]}_{s_k}$ of dimension $\chi_{k-1} \times \chi_k$.
- **Entanglement Scaling:**
  - QAOA on a 1D chain with nearest-neighbor interactions satisfies an area law for entanglement entropy: $S(A : B) \le 2p \ln 2$.
  - The required bond dimension to represent the state exactly is bounded by $\chi \le 2^p$.
  - For $p = 1$: $\chi \le 2$.
  - For $p = 2$: $\chi \le 4$.
  - For $p = 3$: $\chi \le 8$.
  - For $p = 5$: $\chi \le 32 \le \chi_{\max} = 64$.
- **Time Complexity:**
  - Applying a two-qubit gate on adjacent sites requires contracting two tensors and computing an SVD of a $(2\chi) \times (2\chi)$ matrix: cost $O(\chi^3)$.
  - Total time for $n$ qubits and $p$ layers: $O(p \cdot n \cdot \chi^3) = O(n)$. **Strictly linear in qubit count $n$!**
- **Memory Complexity:**
  - Total memory: $O(n \cdot \chi^2)$ complex numbers. For $n = 100, \chi = 64$, memory is $< 10\text{ MB}$.

### Predicted Crossover Point vs Qiskit Aer
- **Prediction:**
  - For $p = 1, 2$: Crossover at **$n \approx 16\text{--}18$**.
  - For $p = 3$: Crossover at **$n \approx 20$**.
  - For $p = 5$: Crossover at **$n \approx 22$**.
- **Scaling Behavior:** While Qiskit Aer statevector terminates around $n = 31$ due to 48 GB OOM, our MPS backend continues linearly to $n = 100+$ well within the 120-second time budget.
- **Where It Loses and Why:**
  - Circuits with long-range all-to-all entanglement (e.g. QFT on non-product states, random universal circuits) violate the 1D area law. Volume-law entanglement forces bond dimension $\chi \to 2^{n/2}$, causing SVD costs $O(\chi^3) \approx O(2^{1.5n})$ to exceed statevector simulation.

---

## Backend D: Decision Diagram (DD) Simulator (Owner: Member D / Shashank)

### Assigned Circuit Class
- **Bernstein–Vazirani (BV) oracle circuit:** Secret string $s \in \{0, 1\}^n$, with $n = 8\text{--}30$.

### Theoretical Cost Model
- **Representation:** Vector Quantum Multiple-Valued Decision Diagram (QMDD).
  - Terminal node at level $n$. Nodes with identical child edges and normalized weights are merged via unique hash-consing.
  - Real component values snapped to tolerance buckets ($\tau = 10^{-12}$).
- **Structural Symmetry in BV:**
  - At every step of the BV circuit, the register state is a separable product state or an equal superposition over affine linear subspaces.
  - In a vector DD, product states require exactly $1$ node per level: node count is strictly $n + 1$.
- **Time Complexity:**
  - Gate application on a single node takes $O(1)$ operations with memoization. Total circuit evaluation takes $O(n)$ time.
- **Memory Complexity:**
  - Exactly $n + 1$ live nodes: memory is $O(n)$ bytes ($< 50\text{ KB}$ for $n = 40$).

### Predicted Crossover Point vs Qiskit Aer
- **Prediction:** Crossover at **$n \approx 12\text{--}14$**.
- **Scaling Behavior:**
  - At $n = 30$, Qiskit Aer statevector requires $16\text{ GB}$ of RAM and tens of seconds of runtime.
  - Decision diagram executes $n = 30$ in **$< 1\text{ ms}$** using only **$31$ live nodes**, achieving orders-of-magnitude superiority.
- **Where It Loses and Why:**
  - Unstructured Haar-random circuits break symmetry. Without sharing, QMDD generates $2^n - 1$ unique nodes, incurring hash-table lookup and pointer indirection overheads that make it significantly slower than contiguous statevector arrays.

---

## Summary Matrix of Predictions

| Backend | Assigned Circuit Class | Asymptotic Time | Asymptotic Space | Predicted Crossover vs Aer | Primary Bottleneck / Limit |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **Statevector** | Random Universal ($10n$) | $O(n^2 2^n)$ | $O(2^n)$ | $n \approx 14\text{--}18$ | Memory wall at $n = 31$ (48 GB) |
| **Stabilizer** | Clifford + Near-Clifford | $O(n^2 / 64 + k 2^k)$ | $O(2^k n / 64)$ | $n \approx 8$ ($k=0$), $n \approx 24$ ($k=20$) | Fails when $k > 30$ $T$-gates |
| **MPS** | 1D QAOA ($p \le 5$) | $O(n \cdot p \cdot \chi^3)$ | $O(n \cdot \chi^2)$ | $n \approx 16\text{--}20$ ($p \le 3$) | Fails under volume-law entanglement |
| **DD** | Bernstein–Vazirani (BV) | $O(n)$ | $O(n)$ | $n \approx 12$ | Fails under random unstructured gates |
