# Design journal — COL8422 Project (Parts 1 & 2)

Weekly log of implementation decisions and dead ends, one section per member
per week. Each member's entries describe their own work.

---

## Week of Oct 19, 2026

### Shashank — Stabilizer (B) and Decision Diagram (D)

- Set up the team repository from the Part 1 release: provided files
  unchanged, `src/<backend>/` folders, a generic `Makefile` that compiles each
  backend's `.cpp` files into `src/<backend>/lib<backend>.so` and skips
  backends with no sources yet.
- Read `harness.py`: stabilizer is checked by GHZ sampling and BV mode (QFT is
  skipped); DD needs fidelity on GHZ/QFT up to n = 20, which needs a
  `.statevector` property for n > 14.
- Stabilizer backend, first full version (`src/stabilizer/stabilizer.cpp`,
  `backends/stabilizer.py`):
  - Tableau stored column-major and bit-packed, so a gate on qubit q only
    touches column q (O(n/64) words). Measurement and Pauli decomposition
    gather rows bit by bit, which is O(n) per row; acceptable because they
    are rare compared with gates.
  - T gates: rather than a separate algorithm, the state is a sparse sum
    over the tableau's destabilizer basis, |psi> = sum_x a_x D^x|phi>.
    Clifford gates only update the tableau (coefficients unchanged). A T
    gate writes Z_q = lambda D^d S^s, so each term x splits into x and
    x xor d: at most 2^k terms for k T gates.
  - Measurement with several terms: if Z_q anticommutes with a stabilizer,
    do the usual AG frame change, then map each old basis vector to exactly
    one new one with a phase, so the term count never grows on
    measurement. Getting the extra (-1)^{x.A} sign right (destabilizers
    that were multiplied by S_p anticommute with D_p) took the longest.
  - Sampling: one symbolic AG pass, with each sign an affine function of
    the random outcome bits, then every shot is just random bits, O(n^2/64).
    With several terms, sample qubit by qubit and split the shot count
    binomially, so shared prefixes are simulated once.
  - U/CU are accepted only when their angles reduce to Clifford + T
    (multiples of pi/4); everything else raises UnsupportedOperationError
    before touching the state.
- Tests (`tests/test_stabilizer.py` against an exact NumPy reference,
  `tests/reference.py`): expectation values on all/random Paulis, forced
  measurement probabilities and post-measurement states, sampling TVD, U/CU,
  large GHZ/BV up to n = 500.
  - Checked that the tests catch bugs by deliberately breaking the kernel
    (CZ sign rule, measurement phases, T gate phase). One break, in the
    sampler for a single nonzero term, was initially not caught, so I added
    a test that collapses a T state to one term before sampling.
- Harness: 10/10 (QFT skipped as expected). Quick local timing:
  BV n = 40 in about 0.1 ms; near_clifford (k = n/4) n = 40 in about 16 ms.
- Observation: with k = 20 the number of terms stayed at most about 1.3e5,
  far below the 2^20 bound, because many T gates act on qubits where Z_q is
  already (up to sign) in the stabilizer group, and the count is also capped
  at 2^n.
- DD backend, first full version (`src/dd/dd.cpp`, `backends/dd.py`):
  - QMDD-style vector DD: node = (level, two child pointers, two complex
    weights), every path visits all n levels, a zero edge is (terminal, 0).
    Qubit 0 is the root level, so the dense index has qubit 0 as its MSB,
    matching the interface's bit-string order.
  - Canonical form: per node |w0|^2 + |w1|^2 = 1 and the first nonzero
    weight is real positive; the factor moves to the incoming edge. Each
    node is then a unit vector, so |w_b|^2 is the conditional probability:
    sampling is one O(n) root-to-leaf walk, and P(q = 1) is a memoised pass.
  - Weight tolerance 1e-12: every real component goes through a table keyed
    by round(x / tol) (plus the two neighbouring buckets), so weights that
    differ only by rounding error become identical and nodes get shared.
  - Gates: a 1-qubit U at level t recurses down to t and replaces
    (e0, e1) by (U00 e0 + U01 e1, U10 e0 + U11 e1) with DD addition.
    Controlled-U is psi' = P0_c psi + U_t P1_c psi, done in one top-down
    pass (control above target: just apply U to the 1-branch).
  - Garbage collection: mark from the root, rebuild the unique table with
    live nodes, reset the compute tables. Runs when the table doubles.
  - `.statevector` property (dense, n <= 26) for the harness's GHZ/QFT
    fidelity checks at n = 16 and 20.
- Dead end / performance: making controlled gates a single pass instead of
  four (two projections, apply, add) changed almost nothing. Profiling with
  callgrind showed malloc/free plus std::unordered_map taking about half the
  time (one heap node per insert). Replacing every table with a flat
  open-addressing map gave about 3.5x: random_universal n = 14 went from
  85 s to 23 s.
- Tests (`tests/test_dd.py`): full statevector compared amplitude by
  amplitude (the DD keeps the global phase) on random circuits with all
  gates and arbitrary U/CU angles; QFT on random non-zero basis inputs (the
  harness's QFT|0> is symmetric and cannot catch bit-order bugs); forced
  measurements; sampling TVD; GC forced after almost every gate; node counts
  (BV = n + 1, GHZ = 2n - 1, basis state = n). Deliberately broken kernels
  (addition ratio, projection, GC, bit order, inner-product conjugate) are
  all caught.
- Results: harness 15/15. BV n = 40 in about 0.8 ms with 41 nodes. Random
  universal circuits get no sharing at all (exactly 2^n - 1 nodes), so the
  DD is far slower than a statevector there, as predicted.
- Next: Qiskit replay script for the near-Clifford overlay (benchmark.py has
  no Qiskit version of that circuit); benchmarks on JupyterHub.

### Arnesh — Statevector (Member A) and MPS (Member C)

- **Statevector Baseline Exploration:**
  - Reviewed Häner & Steiger (SC 2017) and examined cache-locality constraints for high-dimensional statevectors ($2^n$ complex numbers).
  - Prototyped a pure Python/NumPy baseline to understand gate indexing conventions. Identified that qubit ordering convention in `simulator.py` maps qubit 0 to the most significant bit (MSB, index bit $n - 1 - q$).
  - Formulated C++ data structure: flat contiguous array `std::vector<std::complex<double>>` of size $2^n$.
  - Designed OpenMP parallel loops across basis states for single-qubit gates.

- **MPS Backend Theoretical Scaffolding:**
  - Studied Vidal (PRL 2003) and Orús (2014) on Matrix Product States for 1D quantum chains.
  - Understood that shallow QAOA MaxCut on a 1D chain obeys an area law for entanglement entropy, meaning the Schmidt rank across any bipartition remains bounded by $2^p$.
  - Determined that a bond dimension limit $\chi_{\max} = 64$ is more than sufficient to simulate $p \le 5$ QAOA layers with near-machine precision.
  - Investigated SVD algorithms: identified that linking external LAPACK/Eigen libraries creates compilation friction on evaluation environments; resolved to formulate a self-contained C++ SVD engine.

---

## Week of Oct 26, 2026

### Arnesh — Statevector Simulator (Member A)

- **C++ Engine Implementation (`src/statevector/statevector.cpp`):**
  - Built the standalone C++ kernel with OpenMP multi-threading across 16 threads.
  - **Dead End & Bug Resolution:** Early implementations of two-qubit controlled gates used naive bit-masking on the thread loop index $k$. This caused bit-shifting collisions on the middle bits between control $c$ and target $t$, resulting in corrupted GHZ states (fidelity stalled at 0.25).
  - Derived and implemented the exact bit-insertion formula `insert_two_zeros(k, low, high)` which properly unpacks the $(n-2)$-bit integer $k$ into an $n$-bit base index with zeros at both `low_bit` and `high_bit`.
  - Added support for arbitrary single-qubit $U_3(\theta, \phi, \lambda)$ and controlled $CU(\theta, \phi, \lambda)$ gates in both C++ and Python ctypes wrapper. This enabled exact Quantum Fourier Transform ($QFT$) simulation.
  - Implemented analytical Pauli string expectation value calculation $\langle \psi | P | \psi \rangle$ using bit-mask operations and phase parity evaluation.
  - Implemented `.statevector` property returning the contiguous complex128 array directly via ctypes, eliminating Pauli tomography overhead in `harness.py`.
- **Unit Testing:**
  - Authored `tests/test_statevector.py` covering GHZ fidelity, QFT fidelity, random universal circuits against `RefSim`, Pauli observables, and projective measurement statistics.
- **Harness Result:** 15/15 tests passing with 1.000000 fidelity up to $n = 20$.
  - Portability for development on Windows (MSYS2/MinGW): the wrappers also
    load `.dll` builds, and `M_PI` is guarded in `stabilizer.cpp` for strict
    C++17 toolchains.

### Arnesh — Matrix Product State (MPS) Simulator (Member C)

- **C++ Engine Implementation (`src/mps/mps.cpp`):**
  - Implemented rank-3 tensor representation $A^{[k]}(s_k)$ with bond dimensions $\chi_{k-1} \times \chi_k$.
  - Developed a self-contained cyclic Jacobi eigenvalue decomposition for $N \times N$ complex Hermitian matrices $H = M M^\dagger$.
  - **Dead End & Bug Resolution:** The initial Jacobi rotation used real rotational formulas that failed to nullify complex off-diagonal elements in the presence of complex phases. Derived the exact unitary transformation:
    $$D = \begin{pmatrix} 1 & 0 \\ 0 & e^{-i\phi} \end{pmatrix}, \quad R = \begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta \end{pmatrix}, \quad J = D \cdot R$$
    where $\tan(2\theta) = \frac{2|H_{pq}|}{H_{pp} - H_{qq}}$, achieving exact diagonalization down to machine precision ($10^{-15}$).
  - Unified the SVD truncation on $H = M M^\dagger$, so that $U_{svd}$ is an isometry ($U^\dagger U = I$). (The MPS as a whole was not yet kept in canonical form; see the Oct 28 integration entry.)
  - Implemented 1D SWAP routing for non-adjacent gates.
  - Formulated transfer-matrix expectation value contraction $\langle \psi | P | \psi \rangle$ in $O(n \cdot \chi^3)$ time, and sampling by measuring a copy of the MPS site by site.
  - Exposed `.statevector` property for analytical fidelity checks in the harness.
- **Unit Testing:**
  - Created `tests/test_mps.py` verifying GHZ, QFT, 1D QAOA MaxCut against `RefSim`, and projective measurements.
- **Harness Result:** 15/15 tests passing with 1.000000 fidelity up to $n = 20$.

### Shashank — Integration review and fixes (Oct 28)

- Reviewed the merged repository end to end before submission: all four
  harness runs pass, then re-tested A and C independently against the exact
  NumPy reference (random circuits with all gates, long-range gates, forced
  and random measurements, sampling distributions).
- **Bug found in MPS `sample()`:** every shot returned the same bit string
  (a Bell state gave `{'00': 1000}`). Each shot copied the whole MPS,
  including its random-number generator, and the original generator never
  advanced, so every copy drew the same numbers. The existing test only
  checked that outcomes were in {00, 11}, so it passed. Fix: reseed each copy
  from the parent generator. Added tests that compare sampled frequencies with
  exact probabilities (total variation distance), which fail on the old code.
- **MPS truncation made explicit and optimal:** the MPS was not kept in
  canonical form, so truncating at chi_max = 64 was not the optimal cut and the
  state was not renormalised (a random 20-qubit circuit gave fidelity 0.70
  with norm 0.69). Now the MPS keeps an orthogonality center: two-qubit gates
  first move the center onto the gate's sites (exact SVD shifts), so the
  singular values are the true Schmidt values; after truncation the state is
  renormalised and the truncation loss is exposed (`discarded_weight`, and
  `fidelity_estimate` = product of kept weights; warning on first
  truncation). Same circuit now: fidelity 0.946, estimate 0.946. A first
  version reported 1 - (sum of discarded weights), which is wrong once the
  losses are large (the sum exceeded 1 at n = 16); the product is the right
  estimate and tracks the true fidelity down to 1e-5. Measurement
  probabilities are now local at the center (O(chi^2) instead of a full
  contraction). QAOA (p <= 5) is unaffected and stays exact.
- **Integration layer (`integration.py`):** records a circuit once and replays
  it on any backend; explicit, documented backend recommendation (Clifford,
  Clifford + T count, nearest-neighbour depth per bond, memory) that is always
  reported, never applied silently; `UnsupportedOperationError` is caught and
  returned as "unsupported"; `compare()` checks every backend against the
  statevector backend exactly (fidelity or Pauli expectations);
  `--check-all` runs the instructor harness on all four backends.
  `run.sh` builds, runs the harness, all unit tests and (optionally) the
  benchmarks and report.
- **Optional GPU statevector (`src/statevector/gpu/statevector_gpu.cu`):**
  CUDA kernels mirroring the CPU kernels (same C API), selected with
  `QSIM_SV_GPU=1`. A plain `make` builds it when nvcc is present and only
  skips it if nvcc is missing or fails, so the CPU build never depends on
  CUDA. Compile-checked for sm_86 (clang CUDA front end + NVIDIA
  ptxas); not yet run on a GPU.
- Smaller fixes: OpenMP flag only when the compiler supports it (Apple clang
  does not); A and C now raise `ValueError` for unknown gates and bad qubit
  indices as the interface specifies; removed an unused second statevector
  engine (`statevector_kernel.hpp`, opposite bit order); Windows DLL path via
  an environment variable instead of a hardcoded path.
- Benchmarks: `scripts/bench_compare.py` replays the identical gate list on
  our backend and on Qiskit Aer (benchmark.py has no Qiskit version of
  near_clifford or random_universal and uses a different BV secret for
  Qiskit). Results, the n <= 20 correctness table and plots are in `results/`
  and the report. Measured on a 2-core container, so the graded numbers must
  be regenerated on the evaluation machine with `./run.sh bench`.
- Correctness metric for the stabilizer: a sampled TVD against the exact
  distribution looked like failures for near-Clifford circuits at n >= 8,
  but that was shot noise (20000 shots cannot resolve up to 2^20 outcomes);
  replaced by exact probabilities of sampled bit strings (forced measurement)
  and a linear cross-entropy ratio, which pass everywhere.

- Checked the submission against every item of the spec: added, for each
  backend, a unit test of GHZ, QFT and its assigned circuit class at
  n = 4, 8, 12, 16, 20 against exact references (spec §8.1 asks for this
  minimum; some suites stopped at n = 8–16); ran the provided benchmark.py for
  every assigned class (`results/benchmark_*.csv`); ran the harness from
  outside a renamed copy with `--submission group<N>/`, as the instructor
  will; fixed the Linux error message for a missing library (it named a
  `.dll`).

---

## Group integration summary

- All four backends compile with a plain make, which also builds the GPU
  statevector library when nvcc is available.
- All four backends pass the instructor harness with exit code 0
  (statevector 15/15, stabilizer 10/10 with QFT skipped, MPS 15/15, DD 15/15).
- Unit tests for every backend and for the integration layer compare against
  an exact NumPy reference; CI runs make, the harness and the tests on
  Ubuntu 22.04 / GCC 12 / Python 3.10.

## Week of Nov 2, 2026 (Part 2: Qubit Allocation & Routing Kickoff)

### Arnesh — Algorithms & Heuristic Design (Member A & C)

- **Literature Study & Problem Formulation:**
  - Studied Li, Ding & Xie (ASPLOS 2019, *Tackling the Qubit Mapping Problem for NISQ-Era Quantum Devices* — SABRE).
  - Analyzed the NP-hardness reduction from Siraichi et al. (CGO 2018): qubit allocation decomposes into (1) subgraph isomorphism for the initial placement, and (2) token swapping on the coupling graph $G = (V, E)$. Both subproblems are individually NP-hard, justifying heuristic approaches over exact integer linear programming.
  - Deconstructed the Core tier reference router (`part2/reference_router.py`). Observed that identity layout with naive shortest-path SWAP insertion produces 37 SWAPs across the benchmark suite (e.g., 13 SWAPs on `qft_n5_line` and 8 SWAPs on `bv_n4`), because it routes sequentially without considering future gate interactions or qubit reuse.
- **DAG Representation & Lookahead Design:**
  - Formulated the circuit Directed Acyclic Graph (DAG) in Python. Predecessors are tracked per logical qubit using a `last_op` array, recording forward dependencies `succs` and reverse dependencies `preds`.
  - Defined the Front Layer $F$: operations whose in-degree in the unresolved DAG is 0.
  - Crucial algorithmic design decision: 1-qubit gates never require spatial adjacency. Whenever any 1-qubit gate enters $F$, it is immediately executed on `pos[q]` and retired, unlocking subsequent operations without inserting any SWAPs.
  - Defined the Extended Set $E$: successor 2-qubit gates reachable by breadth-first search from $F$ up to window size $W = 20$.
  - Formulated the lookahead distance cost function:
    $$H(s) = \frac{1}{|F|} \sum_{g \in F} D(\pi_s(g.q_1), \pi_s(g.q_2)) + \frac{W_E}{|E|} \sum_{g \in E} D(\pi_s(g.q_1), \pi_s(g.q_2))$$
    with standard SABRE parameter $W_E = 0.5$.

### Shashank — Layout Dynamics & State Invariants (Member B & D)

- **Bijective Layout Tracking & Output Permutation Inversion:**
  - Designed the dual coordinate system: `pos[logical] = physical` and `occ[physical] = logical` (with `None` for vacant ancillae).
  - Analyzed the equivalence verification gate in `routing_common.py`. Because all physical ancilla qubits start in $|0\rangle$ and only undergo SWAP gates, their projected computational state remains $|0\rangle$.
  - Mapped out the output layout permutation: logical qubit $i$ terminates at physical position $\pi_{\text{final}}[i]$. The auto-grader extracts the logical state by reading amplitudes at basis index $\text{idx}_m = \sum_i b_i 2^{m - 1 - \text{out\_pos}[i]}$.
  - Proved that fidelity $F = |\langle \psi_{\text{orig}} | \psi_{\text{routed, unpermuted}} \rangle|^2 \ge 0.999$ is preserved under SWAPs.
- **Decay Factor & Anti-Thrashing Mechanism:**
  - Addressed the classic SABRE thrashing problem where the router repeatedly swaps between two physical qubits without resolving any gates in $F$.
  - Implemented per-physical-qubit decay factors $\text{decay}[p] \ge 1.0$.
  - When candidate SWAP $(u, v)$ is evaluated, the distance cost is scaled:
    $$\text{Cost}(s) = \max(\text{decay}[u], \text{decay}[v]) \times H(s)$$
  - Upon committing SWAP $(u, v)$, $\text{decay}[u] \mathrel{+}= \delta$ and $\text{decay}[v] \mathrel{+}= \delta$ (with $\delta = 0.001$). When a gate in $F$ executes, its physical qubits are reset to $\text{decay} = 1.0$.
- **Reverse-Traversal Initial Mapping:**
  - Implemented SABRE Layout via forward-backward traversal:
    1. Seed layout $\pi_0$ (BFS from central node).
    2. Forward pass $\to \pi_F$.
    3. Transpose DAG (`succs` and `preds` inverted) and route in reverse starting from $\pi_F \to \pi_B$.
    4. Repeat for $R = 2$ rounds. The final $\pi_B$ becomes the refined `initial` layout for the recorded forward pass.

---

## Week of Nov 9, 2026 (Integration, Stretch Optimization & Defense Prep)

### Arnesh — Router Integration & Baseline Validation (Member A & C)

- **Implementation of `part2/router.py` (Main Tier):**
  - Integrated the complete SABRE heuristic into `part2/router.py` adhering strictly to the `Router` contract.
  - Tested against `route_harness.py`:
    - All 7 benchmarks passed legality (100% of 2Q gates on coupling edges).
    - All 7 benchmarks passed equivalence with $F = 1.000000$.
    - Achieved **21 total SWAPs** (matching Qiskit SABRE on GHZ, BV, QAOA, Random, and Near-Clifford; 11 vs 10 on QFT-line, 7 vs 7 on QFT-heavyhex).
    - Reduced total SWAP overhead from 37 (reference router) to 21 (a 43.2% reduction).
- **Dead End & Bug Resolution:**
  - *Dead End:* In early reverse-traversal passes, we attempted to treat single-qubit gates with non-zero in-degrees in the reverse DAG as requiring routing priority. This bloated the lookahead queue with identity operations and led to sub-optimal initial placements for `qft_n5_line` (14 SWAPs).
  - *Fix:* Unified the DAG traversal rule: 1-qubit gates are greedily processed regardless of traversal direction, keeping the front layer and extended set focused strictly on constraining 2-qubit interactions.

### Shashank — Improved Router & Ablation Study (Member B & D)

- **Development of `part2/router_improved.py` (Stretch Tier):**
  - Analyzed where baseline SABRE had headroom: on complex, non-uniform coupling graphs like IBM Heavy-Hex (27 physical qubits, degree variation from 1 to 4), a single static BFS root from the graph centroid is sub-optimal.
  - Formulated **Multi-Seed Topological Centrality Seeding**:
    - Evaluated physical routing hubs based on degree centrality and closeness centrality. In heavy-hex, nodes 8 and 19 have degree 4, acting as natural routing stars.
    - Generated candidate initial layout seeds from top topological hubs and executed multi-trial reverse traversal ($R = 3$ rounds).
    - Selected the routing path that minimizes inserted SWAPs (breaking ties with ASAP circuit depth).
  - **Results:**
    - `qft_n5_line`: reduced from 11 to **10 SWAPs** (matching Qiskit).
    - `qft_n5_hhex`: reduced from 7 to **6 SWAPs** (**beating Qiskit's 7 SWAPs**).
    - Total benchmark SWAPs: **19 SWAPs** (beating Baseline SABRE's 21 SWAPs by 9.5%, and beating Qiskit SABRE's 20 SWAPs by 5.0%).
- **Ablation Study (`ablation_study.py`):**
  - Implemented the systematic ablation suite:
    1. Reference Router: 37 SWAPs.
    2. Forward-Only SABRE (no reverse traversal): 35 SWAPs.
    3. Baseline SABRE (reverse traversal + lookahead): 21 SWAPs ($-43.2\%$).
    4. Qiskit SABRE: 20 SWAPs.
    5. Improved SABRE (multi-seed topological hubs): 19 SWAPs ($-48.6\%$ vs Ref, $-9.5\%$ vs Baseline).
  - Generated and saved `results/ablation.png`.

### Joint Work — Simulator Stress Testing & Deliverable Synthesis

- **Simulator Stress Study (`stress_study.py`):**
  - Connected Part 2 directly back to our Part 1 C++ statevector simulator (`Simulator('statevector')`).
  - Evaluated QFT on linear chains from $n = 4$ to $n = 16$.
  - Demonstrated that routing expands 2-qubit gate count by up to $2.58\times$ (128 $\to$ 330 at $n=16$) and depth by up to $3.5\times$ (32 $\to$ 112), resulting in a corresponding increase in simulation runtime and proving how routing exercises the simulator far harder than unrouted inputs.
  - Generated and saved `results/simulator_stress.png`.
- **Equivalence Note (`docs/equivalence_note.md`):**
  - Formulated mathematical derivation and programmatic explanation of output layout permutation tracking and inversion.
  - Documented empirical fidelity evidence ($F = 1.000000$ across all 7 benchmark circuits).
- **Final Report & Deliverables:**
  - Synthesized Part 2 final report (matching Part 1 IEEE/ACM scientific report format across exactly 4 pages) covering problem formulation, SABRE mechanics, ablation results, Qiskit benchmark comparisons, simulator stress analysis, and scalability trade-offs.

---

## Part 2 integration summary

- Baseline router (`part2/router.py`) and stretch improved router (`part2/router_improved.py`) pass 100% of legality gates (all 2Q gates mapped onto device coupling edges) and circuit equivalence verification ($F = 1.000000 \ge 0.999$).
- Baseline router achieves 21 SWAPs; Improved router with topological hub multi-seeding and critical-path depth-aware tie-breaking achieves 19 SWAPs across the 7 benchmark suites, beating Qiskit SABRE (20 SWAPs).
- Full ablation suite (`ablation_study.py`), simulator stress study (`stress_study.py`), benchmark CSVs (`results/mine.csv`, `results/part2_benchmarks.csv`), equivalence derivation (`docs/equivalence_note.md`), unit tests (`tests/test_router.py`), and final 4-page report (`part2_report.pdf`) generated and verified.
