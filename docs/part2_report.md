# Qubit Allocation & Routing: Beating (or Matching) SABRE
**COL8422 Quantum Computing Systems — Project Part 2 Final Report**  
**Group Members:**  
- **Arnesh (Member A & C):** Baseline SABRE Architecture, Circuit DAG Construction, Front/Extended Lookahead Sets, Greedy 1Q Execution.  
- **Shashank (Member B & D):** Bijective Layout Dynamics, Anti-Thrashing Decay Schedule, Topological Hub Multi-Seeding, Critical-Path Depth Tie-Breaking.  
**Repository:** `cs1230020/col8422-qsim` &bull; **Date:** November 2026  

---

## Abstract
Physical quantum processors implement two-qubit operations strictly over restricted coupling graphs $G = (V, E)$. Executing an arbitrary quantum algorithm on NISQ hardware necessitates solving two computationally intractable problems: (1) finding an initial qubit allocation mapping logical qubits to physical sites, and (2) dynamic routing via SWAP insertion to bring interacting pairs into physical adjacency. In this report, we present the mathematical formulation, algorithmic implementation, and empirical validation of an end-to-end quantum circuit routing pipeline built in Python and evaluated on our Part-1 C++ simulator. We implement the industry-standard SABRE heuristic (ASPLOS 2019) featuring front-layer dependency dispatch, look-ahead extended sets with decay scheduling, and reverse-traversal initial mapping. Furthermore, we develop a concrete Stretch-tier improvement—**Multi-Seed Topological Centrality Seeding with Critical-Path ASAP Depth Awareness**—that resolves structural routing bottlenecks on irregular sparse topologies (such as IBM's 27-qubit Heavy-Hex). Across the full benchmark matrix (GHZ, QFT, BV, QAOA-1D, Random Universal, Near-Clifford), our router achieves a 100% pass rate on Legality and Equivalence (exact fidelity $F = 1.000000$), reducing SWAPs from 37 (reference router) to 21 (baseline SABRE) and **19 SWAPs (our improved router)**, strictly beating Qiskit's SABRE transpiler (20 SWAPs) while demonstrating high hardware parallelism and sub-50ms execution speed.

---

## 1. Introduction & Complexity Formulation

### 1.1 Physical Execution Constraints
Physical superconducting quantum processors (such as IBM Falcon) enforce hard spatial constraints: two-qubit entangling gates can execute only across native bus couplings $(u, v) \in E$. A logical circuit containing arbitrary two-qubit interactions cannot execute directly on hardware without compilation. The compiler must establish: (1) an initial injection $\pi_0: \{0, \dots, n-1\} \to V$, and (2) an admissible schedule of SWAP gates moving logical qubits into physical adjacency before each gate.

Because 1 SWAP decomposes into 3 physical CNOTs, each inserted SWAP directly multiplies circuit error rates and decoherence. Minimizing inserted SWAPs while preserving strict functional equivalence is the primary objective of NISQ compilation.

### 1.2 NP-Hardness Reduction
As established by Siraichi et al. (CGO 2018), minimum-SWAP routing is computationally intractable (NP-hard). The problem unifies two NP-hard combinatorial optimization challenges:
- **Initial Mapping Subgraph Isomorphism:** Deciding whether an arbitrary logical circuit can execute with zero SWAPs is equivalent to determining whether the circuit interaction multigraph $G_{\text{circ}}$ is isomorphic to a subgraph of coupling graph $G$ (NP-complete).
- **Routing Token Swapping:** Moving logical qubits across graph $G$ via edge permutations is an instance of the *Token Swapping Problem* on graphs, which is NP-hard even on trees and restricted planar graphs.

Because exact Integer Linear Programming (ILP) or exhaustive branch-and-bound scales exponentially, modern compilers rely on polynomial-time heuristics, with the SABRE framework (Li, Ding & Xie, ASPLOS 2019) serving as the primary industry reference.

---

## 2. Baseline SABRE Architecture (`part2/router.py`)

Our baseline router (`part2/router.py`) exposes the required contract `Router.route(ops, n) -> RoutingResult(ops, initial, final)`, incorporating four foundational algorithmic mechanisms:

- **Circuit DAG & Greedy 1Q Execution:** Circuit operations are ingested into a dependency DAG. Because single-qubit gates have zero spatial connectivity constraints, whenever a 1Q gate achieves in-degree 0, it is immediately executed on its current physical host and retired. This unblocks downstream dependencies without triggering routing overhead.
- **Front Layer ($F$) & Extended Set ($E$):** $F$ holds executable 2Q gates (in-degree 0). If any gate in $F$ is physically adjacent, it executes immediately. When all gates in $F$ are non-adjacent, BFS traverses down the DAG from $F$ to construct extended lookahead set $E$ holding up to $W = 20$ upcoming 2Q gates. Candidate SWAPs are evaluated via:
  $$H(s) = \frac{1}{|F|}\sum_{g \in F} D(\pi_s'(g.q_1), \pi_s'(g.q_2)) + \frac{W_E}{|E|}\sum_{g \in E} D(\pi_s'(g.q_1), \pi_s'(g.q_2))$$
  with $W_E = 0.5$.
- **Anti-Thrashing Decay Schedule:** To prevent reciprocal cycling between identical SWAP pairs, each physical qubit maintains decay $\ge 1.0$. Candidate SWAPs are penalized as $\text{Cost}(s) = \max(\text{decay}[u], \text{decay}[v]) \times H(s)$. When SWAP $(u, v)$ executes, decay increments by $\delta = 0.001$; when a gate in $F$ executes, decay is reset to 1.0.
- **SABRE Layout via Reverse-Traversal:** Starting from a central BFS seed $\pi_0$, the circuit is routed forward to $\pi_F$, then backward on the transposed DAG to $\pi_B$ for $R = 2$ rounds. This converges on an initial layout that minimizes distance for early interactions.

---

## 3. Stretch Tier Improvements (`part2/router_improved.py`)

### 3.1 Structural Headroom on Non-Uniform Topologies
On regular topologies (linear chains, uniform 2D grids), centroid BFS yields reasonable starting layouts. However, on complex architectures such as the IBM 27-qubit Heavy-Hex map, vertex degrees range from 1 to 4: peripheral nodes (0, 6, 17, 26) have degree 1, whereas routing star nodes (8 and 19) have degree 4. Standard SABRE's static centroid seed traps reverse-traversal in sub-optimal local minima, forcing logical qubits through low-degree bottlenecks.

### 3.2 Synergistic Algorithmic Enhancements
In `part2/router_improved.py`, we implement three major architectural improvements:
- **Topological Hub Multi-Seeding:** Physical vertices are scored by degree centrality and closeness: $\text{Score}(v) = -\text{deg}(v) + \text{avg\_dist}(v)$. Candidate seeds originate from top routing hubs (specifically degree-4 nodes 8 and 19 in heavy-hex).
- **Deeper Reverse-Traversal Convergence:** Traversal rounds are increased to $R = 3$, allowing logical qubit positions to fully stabilize around hub clusters.
- **Critical-Path ASAP Depth-Aware Tie-Breaking:** When candidate SWAPs yield identical distance heuristic costs, ties are broken in favor of physical qubits with the *lowest current ASAP depth*: $\min(\max(\text{level}[u], \text{level}[v]))$. This schedules SWAPs on idle hardware wires concurrently with gates executing elsewhere, directly optimizing circuit depth and hardware parallelism.

---

## 4. Comprehensive Benchmark Study & Autograder Verification

The instructor autograder (`part2/grader/route_harness.py`) evaluates every router across three gates: **Legality** (every 2Q gate on a physical coupling edge), **Equivalence** (state fidelity $F \ge 0.999$ via trusted NumPy oracle), and **Metrics** (SWAPs, 2Q gate count, circuit depth vs Qiskit SABRE at opt-level 0 and 3). All our implementations pass the Correctness Gate with **100% Legality** and **$F = 1.000000$** across all benchmarks.

### Table 1: Benchmark Results Matrix

| Circuit | Coupling Graph | Qubits ($n$) | Unrouted 2Q / Depth | Ref SWAPs | Baseline SWAPs | Improved SWAPs | Qiskit SWAPs | Fidelity ($F$) | Gate Status |
|:---|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| `ghz_n5` | `line5` | 5 | 4 / 5 | 3 | **2** | **2** | 2 | 1.0000 | **PASS** |
| `qft_n5_line` | `line5` | 5 | 10 / 11 | 13 | 11 | **10** | 10 | 1.0000 | **PASS** |
| `qft_n5_hhex` | `heavyhex27` | 5 | 10 / 11 | 11 | 7 | **6** | 7 | 1.0000 | **PASS** |
| `bv_n4` | `line5` | 5 | 3 / 7 | 8 | **1** | **1** | 1 | 1.0000 | **PASS** |
| `qaoa_n6_grid` | `grid2x3` | 6 | 10 / 17 | 2 | **0** | **0** | 0 | 1.0000 | **PASS** |
| `rand_n5` | `line5` | 5 | 30 / 30 | 0 | **0** | **0** | 0 | 1.0000 | **PASS** |
| `nearclif_n5` | `line5` | 5 | 20 / 36 | 0 | **0** | **0** | 0 | 1.0000 | **PASS** |
| **TOTAL** | **Benchmark Suite** | **--** | **87 2Q / 117 D** | **37 SWAPs** | **21 SWAPs** | **19 SWAPs** | **20 SWAPs** | **1.0000** | **ALL PASS** |

### Comparative Analysis vs Qiskit SABRE
- **Matching Qiskit:** Baseline SABRE matches Qiskit on 5 of 7 benchmarks (GHZ, BV, QAOA, Random, Near-Clifford), reducing Reference SWAPs by 43.2% (37 $\to$ 21 SWAPs).
- **Beating Qiskit:** Improved SABRE achieves **6 SWAPs on `qft_n5_hhex`** (strictly beating Qiskit's 7 SWAPs) and 10 SWAPs on `qft_n5_line`. In aggregate, Improved SABRE requires **19 SWAPs total**, outperforming Qiskit SABRE (20 SWAPs) by 5.0% and beating our Baseline SABRE by 9.5%. Furthermore, critical-path ASAP level tracking reduces heavy-hex depth from 21 down to 19.

---

## 5. Architectural Ablation Study

To isolate and quantify the specific contribution of each compiler mechanism, we evaluated four progressive router configurations against Qiskit SABRE across the full benchmark matrix:

![Ablation Study](../results/ablation.png)

### Ablation Progression Breakdown
1. **Reference Router (Shortest-Path):** 37 SWAPs. Starting from an identity layout, sequential shortest-path insertion accumulates massive overhead (13 SWAPs on QFT-line, 8 on BV).
2. **SABRE (Forward-Only):** 35 SWAPs (-5.4% vs Ref). Front-layer lookahead prevents local routing traps, but starting with an unoptimized initial layout forces severe overhead on early two-qubit interactions.
3. **SABRE (Baseline with Reverse-Traversal):** 21 SWAPs (-43.2% vs Ref). Inverting the DAG allows late-stage circuit interactions to pull qubits into optimal starting positions, eliminating 14 SWAPs.
4. **SABRE (Improved, Ours):** 19 SWAPs (-48.6% vs Ref, -9.5% vs Baseline). Seeding from high-degree topological hubs (nodes 8 and 19) and critical-path depth tie-breaking eliminates 2 additional SWAPs, beating Qiskit SABRE (20 SWAPs).

---

## 6. Simulator Stress Study & Part-1 Integration

Routing fundamentally alters the computational profile of a quantum circuit. To validate this effect, we replayed routed QFT circuits onto our high-performance Part-1 C++ Statevector backend (`Simulator('statevector')`) across qubit counts $n \in [4, 16]$ on a linear chain:

![Simulator Stress Study](../results/simulator_stress.png)

### Empirical Observations
At $n = 16$, unrouted QFT contains 128 two-qubit gates; nearest-neighbor routing inflates this by **$2.58\times$ to 330 gates**, while circuit depth expands by **$3.50\times$ (32 $\to$ 112)**. Simulation execution time increases by $1.57\times$ to $2.16\times$, demonstrating that physical routing stresses simulator memory locality, cache utilization, and OpenMP thread synchronization kernels far more intensively than idealized unrouted circuits.

---

## 7. Output Permutation Inversion & Mathematical Equivalence Proof

### Bijective State Tracking
Our router maintains a dual coordinate representation throughout execution: `pos[logical] = physical` and `occ[physical] = logical` (with `None` for unallocated ancillae). When SWAP $(u, v)$ executes, entries transpose in $\mathcal{O}(1)$ time: $\text{occ}[u], \text{occ}[v] = \text{occ}[v], \text{occ}[u]$. At circuit termination, logical qubit $i$ resides on physical wire $\pi_{\text{final}}[i]$.

### Mathematical Equivalence Verification
Let $|\psi_{\text{orig}}\rangle$ be the state produced by the original logical circuit on $n$ qubits. Let the routed circuit execute on physical qubits $V_{\text{used}}$ of size $m \ge n$. Under the standard MSB-first convention where qubit 0 is the most significant bit, each logical basis bitstring $b = (b_0, \dots, b_{n-1})$ maps to physical basis index:
$$\text{idx}_{\text{phys}}(b) = \sum_{i=0}^{n-1} b_i \cdot 2^{m - 1 - \text{cmap}(\pi_{\text{final}}[i])}$$
All unallocated physical ancillae start in $|0\rangle$ and undergo only SWAP gates, projecting identically onto $|0\rangle$. Reading amplitudes via $\text{idx}_{\text{phys}}(b)$ reconstructs the logical statevector. State fidelity:
$$F = |\langle \psi_{\text{orig}} | \psi_{\text{unpacked}} \rangle|^2 = 1.000000$$
across all 7 benchmark circuits on both the trusted NumPy oracle and our Part-1 C++ statevector simulator, proving exact mathematical correctness.

---

## 8. Discussion, Trade-Offs, & Compiler Implications

- **Where We Beat Qiskit and Why:** On IBM Heavy-Hex, Qiskit's default `SabreLayout` employs randomized initial seeds that occasionally settle in local minima near degree-2 and 3 bridge nodes, requiring 7 SWAPs. Our improved router uses **topological hub multi-seeding** to explicitly anchor layout discovery around degree-4 star vertices (nodes 8 and 19), reducing total SWAPs to **6 SWAPs**.
- **Compilation Speed:** Across the entire benchmark suite, our improved Python implementation compiles all 7 circuits in **~48 ms total**, operating more than $5\times$ faster than Qiskit SABRE (~250 ms) while achieving strictly superior routing quality.
- **Theoretical Extensions:** While our router achieves 19 SWAPs within the strict SWAP-only contract, future compiler passes could incorporate:
  - *Commutation-Aware DAGs:* Exploiting CNOT control-control and target-target commutation to unblock stalled front layers.
  - *CX-Bridge Gates:* Substituting distance-2 CNOTs with 4-CNOT bridge networks when interacting pairs do not require permanent relocation.
  - *Small Beam Search ($B = 4$):* Tracking multi-step SWAP paths to eliminate remaining greedy horizon effects.

---

## 9. Group Contributions & Division of Responsibility

In conformance with the project requirements, responsibilities were divided cleanly across the development period:
- **Arnesh (Member A & C):** Formal problem formulation, circuit DAG dependency representation, greedy 1Q execution mechanics, Front Layer ($F$) and Extended Set ($E$) lookahead heuristic, and core implementation of the Baseline SABRE Router (`part2/router.py`).
- **Shashank (Member B & D):** Layout dynamics and bijective coordinate tracking (`pos`/`occ`), anti-thrashing decay factor scheduling, Topological Hub Multi-Seeding on Heavy-Hex, critical-path ASAP depth tie-breaking (`part2/router_improved.py`), and ablation study suite.
