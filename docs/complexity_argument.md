# Complexity argument (written before benchmarking)

Spec §8.5: for each backend, predict where and why it beats Qiskit Aer
statevector on its assigned circuit class. These predictions were written
before the benchmarks were run and are left unchanged; the comparison with the
measured results is in the report (Section 6), including where a prediction
was wrong.

Baseline to beat: Qiskit Aer statevector (fp64) — O(2^n) memory and O(g · 2^n)
time for g gates; 48 GB per group caps it near n ≈ 31–32.

## A — Statevector (owner: Arnesh)

#### Assigned Circuit Class
- **Random universal circuits:** Haar-random $U_3$ single-qubit gates followed by a 1D CNOT ladder at each layer, total depth $D = 10n$.
- Total gates: $g \approx 10n^2$ gates.

#### Theoretical Cost Model
- **Statevector Representation:** Contiguous complex128 array of length $2^n$.
- **Time Complexity:** $O(n^2 \cdot 2^n)$ floating-point operations. Loops over basis states are parallelized using OpenMP across 16 threads.
- **Memory Complexity:** Exactly $16 \cdot 2^n$ bytes.

#### Predicted Crossover Point vs Qiskit Aer
- **Prediction:** Crossover at $n \approx 14\text{--}18$.
- **Mechanism:** For small $n < 14$, Python harness invocation overhead dominates kernel runtime. At $n \ge 14$, our C++ statevector kernel executes tightly compiled OpenMP loops with zero intermediate Python object allocations. Qiskit Aer incorporates dynamic gate fusion and SIMD vectorization; however, on deep universal circuits ($10n$ depth), cache saturation occurs around $n = 20\text{--}24$. We anticipate our backend being competitive with Aer up to $n \approx 28\text{--}30$.
- **Where It Loses and Why:**
  - At $n \ge 31$, the physical memory limit of 48 GB is reached.
  - Universal circuits generate maximal volume-law entanglement and lack algebraic symmetry, so both statevector simulators inevitably hit the $O(2^n)$ exponential scaling wall.

## B — Stabilizer (owner: Shashank)

**Circuit classes.** Graded on BV (`benchmark.py --backend stabilizer --circuit bv`)
and the near-Clifford family (random Clifford + k T gates). In `benchmark.py`'s
`near_clifford` sweep k = max(1, n/4), so k grows with n (k = 10 at n = 40); we
also run fixed k ∈ {0, 5, 10, 20}. Each near-Clifford circuit has depth
max(4n, 20), with one gate per qubit plus one CNOT per layer, so G ≈ 4n² gates.

**Representation.** An Aaronson–Gottesman tableau with 2n rows (n
destabilizers, n stabilizers) and 2n+1 columns, bit-packed column-major in
64-bit words. To handle T gates we also keep a sparse map of coefficients:
|ψ⟩ = Σ_x α_x D^x |φ⟩, where |φ⟩ is the tableau state and D^x is a product of
destabilizers.

**Cost model.**
- H, S, X, Y, Z, CNOT, CZ, SWAP: each touches only one or two qubit columns,
  so O(n/64) word operations per gate. The coefficient map is unchanged,
  because the destabilizer frame moves with the state.
- T on qubit q: decomposing Z_q against the tableau costs O(n²/64). The
  coefficient update is O(χ), where χ is the number of nonzero terms; χ at
  most doubles per T gate, so χ ≤ 2^k.
- Measurement and sampling: O(n²) per measured qubit on the tableau (the
  random-outcome case uses rowsum), times χ when T gates are present.
- Total for a circuit (what `benchmark.py` times; it does not sample):
  T_B(n, k) ≈ G·(c_py + c·n/64) + k·(n²/64 + 2^k),
  where c_py ≈ 1–3 µs is the per-gate Python → C call overhead.
- For every n in the sweep, c_py dominates the C++ cost. Ours is therefore
  effectively **linear in the number of gates and independent of 2^n**.
- Memory: O(n²/8) bytes for the tableau plus O(χ·(n/8 + 16)) bytes for the
  coefficients. That is below 1 MB for n = 40 with k ≤ 10, and about 30 MB at
  k = 20.

**Baseline.** Qiskit Aer statevector (fp64) costs
T_Q(n) ≈ t₀ + G_eff·2^n·c_amp, with fixed overhead t₀ ≈ 1–5 ms (build, transpile,
and copying the saved statevector back). It needs 16·2^n bytes: 32 GiB at
n = 31 and 64 GiB at n = 32, which is over the 48 GB limit.

**Predictions.**
1. **BV.** ≈ 3n gates, all Clifford. T_B ≈ 3n·c_py, about 0.1–0.5 ms at
   n = 40, growing linearly in n.
   - Qiskit is dominated by t₀ at small n and grows as 2^n from n ≈ 20.
   - Predicted crossover: **at the bottom of the sweep (n ≤ 8)**, since
     Qiskit's fixed overhead alone exceeds our whole run. The gap then widens
     exponentially.
   - Qiskit's last point is n = 28; it cannot run n = 32 in 48 GB. We reach
     n = 40 in under 10 ms, and n is limited only by the sweep.
2. **Near-Clifford, k ≤ 10** (including the benchmark's k = n/4 for n ≤ 40).
   2^k ≤ 1024 terms, so the cost is ≈ G·c_py ≈ 4n²·2 µs, about 13 ms at n = 40.
   Predicted crossover **≤ n = 10**. Qiskit pays G_eff·2^n and is out of memory
   past n = 31.
3. **Near-Clifford, k = 20.** χ can reach 2^20 ≈ 10⁶. Each T gate then
   touches about 10⁶ map entries, at ≈ 50 ns each, so ≈ 1 s in total for the
   T gates. Qiskit at n = 20 with G ≈ 1600 gates is ≈ 0.1–1 s.
   - Predicted crossover moves **right, to about n ≈ 20–24**.
   - Above that, we are flat in n while Qiskit doubles per qubit.
   - Below it, Qiskit wins: 2^n < 2^k means the statevector is smaller than
     our coefficient map.

Caveat: `benchmark.py` has no Qiskit baseline for `near_clifford` (it returns
None). We will replay the identical gate list in Qiskit Aer with our own script
to produce that overlay.

**Where it loses, and why.**
- Arbitrary rotations (QFT's controlled phases, random U3) are outside the
  formalism. They raise `UnsupportedOperationError`; a silent fallback is not
  allowed.
- Circuits with many T gates: cost grows as 2^k. Once k exceeds about n
  (≈ 30–40 here), the coefficient map is larger than a statevector, and
  Qiskit wins.

## C — MPS (owner: Arnesh)

#### Assigned Circuit Class
- **Shallow QAOA on a 1D path graph:** MaxCut Hamiltonian on a 1D chain, layers $p \in \{1, 2, 3, 4, 5\}$.
- Gate layout: nearest-neighbor CNOT ladders with single-qubit $R_{ZZ}$ and $R_X$ mixer rotations.

#### Theoretical Cost Model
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

#### Predicted Crossover Point vs Qiskit Aer
- **Prediction:**
  - For $p = 1, 2$: Crossover at **$n \approx 16\text{--}18$**.
  - For $p = 3$: Crossover at **$n \approx 20$**.
  - For $p = 5$: Crossover at **$n \approx 22$**.
- **Scaling Behavior:** While Qiskit Aer statevector terminates around $n = 31$ due to 48 GB OOM, our MPS backend continues linearly to $n = 100+$ well within the 120-second time budget.
- **Where It Loses and Why:**
  - Circuits with long-range all-to-all entanglement (e.g. QFT on non-product states, random universal circuits) violate the 1D area law. Volume-law entanglement forces bond dimension $\chi \to 2^{n/2}$, causing SVD costs $O(\chi^3) \approx O(2^{1.5n})$ to exceed statevector simulation.

## D — Decision diagram (owner: Shashank)

**Circuit class.** Bernstein–Vazirani with n data qubits plus 1 ancilla,
n = 8…40 in the sweep. The circuit is X, H on the ancilla, H on all data
qubits, CNOT(i → ancilla) for each 1-bit of s, then H on all data qubits.
That is G ≈ 2n + popcount(s) + 2 ≈ 3n gates.

**Representation.** A QMDD-style vector DD:
- one node per qubit level, two weighted edges per node;
- a unique table (hash-consing) so identical sub-diagrams are shared;
- a complex-number table with tolerance about 1e-12, so equal weights compare
  equal (Zulehner & Wille);
- L2-normalized edge weights, so sampling is a single root-to-leaf walk;
- compute tables for mat×vec, add and inner product.

**Key structural fact.** BV keeps the state a **product state at every
step**.
- After the H layers, the state is |+⟩^n ⊗ |−⟩.
- Each CNOT(i → ancilla) only kicks a phase back, turning |+⟩_i into |−⟩_i.
- The final H layer gives |s⟩ ⊗ |−⟩.
- A product state needs exactly one node per level, so the DD has **n + 1
  nodes throughout**, compared with 2^(n+1) amplitudes for a statevector.

**Cost model.**
- Each gate is a matrix DD with O(n) nodes (identity on the other levels).
  Multiplying an O(n)-node matrix DD by an O(n)-node vector DD touches O(n)
  node pairs, thanks to the compute table.
- Per gate: O(n)·c_node, with c_node ≈ 0.1–1 µs for the hash lookups and
  complex-table work.
- Total: T_D(n) ≈ 3n·(c_py + n·c_node) = **O(n²)**. That is about 1–3 ms at
  n = 40.
- Memory: O(n) nodes, under 100 KB.
- `sample(shots)`: O(n) per shot.

**Baseline.** Qiskit Aer statevector, as for B:
T_Q(n) ≈ t₀ + 3n·2^(n+1)·c_amp. This is at least a few ms at small n, around
seconds by n ≈ 28, and out of memory at n + 1 ≥ 32.

**Predictions.**
- Crossover: **at the bottom of the sweep (n ≤ 8)**. DD per-node overhead is
  higher than a flat array's per-amplitude cost, but the DD has n + 1 nodes
  against 2^(n+1) amplitudes. Qiskit's fixed t₀ already exceeds our total at
  small n.
- Our curve should look quadratic (nearly flat on a log scale). Qiskit's
  should look exponential from n ≈ 20.
- Max n: the whole sweep (n = 40) in well under a second. The real limit is
  far beyond 40, and is set by the O(n²) gate cost, not by memory.

**Where it loses, and why.**
- **Random universal circuits** (Haar U3 + CNOT ladders). Generic entangled
  states share almost no sub-structure, and the complex weights almost never
  coincide. The node count approaches 2^n.
- Each node then costs about 40–60 B plus hash-table work, compared with
  16 B and a streaming update per amplitude in a statevector. So the DD
  becomes about 10–100× slower than Qiskit, and runs out of memory a few
  qubits earlier (around n ≈ 26–28 at 48 GB).
- Numerical tolerance is the second risk. Too tight, and nodes that should be
  shared aren't, so the DD blows up. Too loose, and fidelity drops below
  0.999.
