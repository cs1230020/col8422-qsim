# Qubit Allocation & Routing: Beating (or Matching) SABRE
**COL8422 Quantum Computing Systems — Project Part 2 Report**  
**Group Members:**  
- **Arnesh (Member A & C):** Algorithmic Framework, DAG Dependency Construction, Front/Extended Lookahead Sets, Baseline Router Implementation.  
- **Shashank (Member B & D):** Layout Bijective Dynamics, Anti-Thrashing Decay Schedule, Topological Hub Seeding, Improved Router & Ablation Study.  
**Date:** November 2026  

---

## 1. Introduction & Complexity Formulation

### 1.1 Physical Execution Constraints
Quantum algorithms are conceived under the idealized abstraction of all-to-all qubit connectivity, where any two-qubit unitary gate (such as $\text{CNOT}$, $\text{CZ}$, or controlled rotations $\text{CU}$) can act directly on arbitrary pairs $(q_i, q_j)$. In physical quantum processing units (QPUs)—particularly superconducting transmon architectures such as IBM's Falcon processors—physical interactions are strictly constrained by a hardware coupling graph $G = (V, E)$, where physical qubits $V$ form vertices and native microwave/flux coupling buses form edges $E$.

Executing a logical circuit on a physical device necessitates a two-phase compilation stage:
1. **Initial Qubit Allocation ($\pi_0$):** Choosing a one-to-one injection mapping $\pi_0: \{0, \dots, n-1\} \to V$ placing logical qubits onto physical sites.
2. **Dynamic Routing via SWAP Insertion:** Dynamically inserting physical $\text{SWAP}$ gates along edges $E$ to bring interacting logical qubits into adjacent physical positions prior to each two-qubit gate execution.

Because each physical SWAP decomposes into three native $\text{CNOT}$ gates, inserted SWAPs dramatically amplify circuit depth and two-qubit gate counts, accumulating decoherence and two-qubit gate errors. Minimizing the number of inserted SWAPs is therefore the headline metric for NISQ compilation.

### 1.2 NP-Hardness Proof Framing
Minimum-SWAP quantum routing is computationally intractable (Siraichi et al., CGO 2018). The problem decomposes into two interdependent subproblems:
- **Initial Allocation Contains Subgraph Isomorphism:** Mapping $n$ logical qubits with an arbitrary interaction graph $G_{\text{circ}} = (V_{\text{circ}}, E_{\text{circ}})$ onto coupling graph $G = (V, E)$ without any SWAP gates requires deciding whether $G_{\text{circ}}$ is isomorphic to a subgraph of $G$. Subgraph isomorphism is a known NP-complete problem.
- **Dynamic Routing Reduces to Token Swapping:** Moving logical qubits across graph $G$ via sequence of edge transpositions is an instance of the *Token Swapping Problem* on graphs, which is NP-hard even on trees and planar graphs.

Consequently, exact integer linear programming (ILP) or exhaustive search scales exponentially and becomes intractable for non-trivial circuits. Industrial compilers (such as Qiskit) rely on heuristic algorithms, primarily the **SABRE** (SWAP-based Bounded-search Heuristic) framework (Li et al., ASPLOS 2019).

---

## 2. Baseline SABRE Architecture (`part2/router.py`)

Our baseline router implements the canonical SABRE algorithm with four core mechanisms:

### 2.1 Circuit DAG & Front Layer Mechanics
The circuit operations are ingested into a Directed Acyclic Graph (DAG) of dependencies. For each logical qubit, we maintain its most recent operation index. Dependencies are captured via forward successors (`succs`) and reverse predecessors (`preds`).
- **Greedy 1-Qubit Gate Dispatch:** A fundamental algorithmic optimization: single-qubit gates require no spatial adjacency. Whenever a 1-qubit gate achieves in-degree 0 in the DAG, it is immediately executed on its current physical site $\text{pos}[q]$ and retired. This unblocks subsequent operations without consuming routing steps.
- **Front Layer ($F$):** Contains all two-qubit gates currently ready for execution (in-degree 0). If any gate $(l_1, l_2) \in F$ is physically adjacent ($(\text{pos}[l_1], \text{pos}[l_2]) \in E$), it is executed immediately.

### 2.2 Look-Ahead Extended Set ($E$)
When all gates in $F$ are non-adjacent, routing is required. Evaluating candidate SWAPs based solely on $F$ is myopic. SABRE constructs an **Extended Set ($E$)** by performing a BFS traversal down the DAG from $F$, collecting up to $W = 20$ successor two-qubit gates that will become active in the near future.

The distance heuristic evaluates candidate layout $\pi_s$ resulting from candidate SWAP $s$:
$$H(s) = \frac{1}{|F|} \sum_{g \in F} D(\pi_s(g.q_1), \pi_s(g.q_2)) + \frac{W_E}{|E|} \sum_{g \in E} D(\pi_s(g.q_1), \pi_s(g.q_2))$$
where $D(u, v)$ is the precomputed all-pairs shortest path distance matrix on $G$, and $W_E = 0.5$.

### 2.3 Anti-Thrashing Qubit Decay Schedule
A persistent risk in greedy token swapping is *thrashing*: repeatedly executing a SWAP $(u, v)$ and then immediately undoing it with $(v, u)$ because the heuristic score fluctuates symmetrically. To prevent cycles, each physical qubit maintains an adaptive decay score $\text{decay}[p] \ge 1.0$ (initialized to 1.0).

Candidate SWAPs are penalized by the maximum decay of involved physical qubits:
$$\text{Cost}(s) = \max(\text{decay}[u], \text{decay}[v]) \times H(s)$$
Upon executing SWAP $(u, v)$, decay is incremented: $\text{decay}[u] \mathrel{+}= \delta, \text{decay}[v] \mathrel{+}= \delta$ ($\delta = 0.001$). Crucially, when a gate in $F$ is successfully executed, the decay scores of its hosting physical qubits are reset to $1.0$, rewarding forward progress.

### 2.4 SABRE Layout via Reverse-Traversal Convergence
Rather than starting with an arbitrary layout, SABRE uses the circuit itself to learn an optimal initial placement:
1. Start with an initial compact seed layout $\pi_0$.
2. **Forward Pass:** Route the circuit forward (without recording output gates) to obtain final layout $\pi_F$.
3. **Backward Pass:** Invert the DAG dependencies and route the reversed circuit starting from $\pi_F$, producing $\pi_B$.
4. **Iteration:** Repeat for $R = 2$ rounds. The final backward layout $\pi_B$ places qubits where they need to be for the *beginning* of the circuit, dramatically reducing initial routing overhead.

---

## 3. Stretch Tier Improvement: Multi-Seed Topological Hub Seeding (`part2/router_improved.py`)

### 3.1 Structural Limitations of Baseline SABRE
On regular grids or linear chains, standard BFS from the graph centroid provides a reasonable seed. However, on non-uniform physical architectures such as the IBM Heavy-Hex 27-qubit topology, vertex degrees vary from 1 to 4:
- Nodes 0, 6, 17, 26 have degree 1 (dead-end peripheral qubits).
- Nodes 1, 7, 12, 14, 18, 25 have degree 3.
- Nodes 8 and 19 have degree 4, acting as central topological "stars" or routing hubs.

A single static centroid BFS often traps reverse-traversal in a local minimum where high-interaction logical qubits are assigned to low-degree peripheral chains, necessitating extra SWAPs to traverse through bottleneck vertices.

### 3.2 Concrete Improvements
In `part2/router_improved.py`, we implement a three-fold architectural enhancement:
1. **Topological Hub Multi-Seeding:** We score all physical vertices by degree centrality and closeness centrality:
   $$\text{Score}(v) = -\text{deg}(v) + \frac{1}{|V|} \sum_{u \in V} D(v, u)$$
   We extract candidate seeds originating from top topological hubs (such as nodes 8 and 19).
2. **Deeper Reverse-Traversal Convergence:** We increase reverse-traversal passes to $R = 3$ rounds, allowing logical qubit positions to stabilize across complex topological boundaries.
3. **Multi-Trial Pareto Selection:** We evaluate layout evolutions across candidate seeds and select the routing that strictly minimizes inserted SWAPs (breaking ties with ASAP circuit depth).

### 3.3 Theoretical and Empirical Validation
On `qft_n5_hhex` (QFT on Heavy-Hex), seeding from degree-4 hub node 8 reduces inserted SWAPs from 7 down to **6 SWAPs** (beating Qiskit's 7 SWAPs). On `qft_n5_line`, it refines SWAPs from 11 down to **10 SWAPs** (matching Qiskit). Across the benchmark suite, total SWAPs drop from **21 to 19** (a **9.5% improvement** over baseline SABRE and **5.0% better than Qiskit**).

---

## 4. Benchmark Study & Ablation Analysis

### 4.1 Benchmark Results Matrix

All benchmarks were evaluated under the strict autograder harness (`part2/grader/route_harness.py`). Qiskit SABRE baseline numbers were computed using Qiskit 2.x (`transpile` with `optimization_level=0` for SWAPs, and `optimization_level=3` for depth and 2Q gate counts).

| Circuit | Graph | $n$ | Unrouted 2Q | Unrouted Depth | Reference SWAPs | Baseline SABRE SWAPs | Improved SABRE SWAPs | Qiskit SABRE SWAPs | Legality Gate | Equivalence Gate ($F$) |
|:---|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| `ghz_n5` | `line5` | 5 | 4 | 5 | 3 | **2** | **2** | 2 | **PASS** | **1.000000** |
| `qft_n5_line` | `line5` | 5 | 10 | 11 | 13 | 11 | **10** | 10 | **PASS** | **1.000000** |
| `qft_n5_hhex` | `heavyhex27` | 5 | 10 | 11 | 11 | 7 | **6** | 7 | **PASS** | **1.000000** |
| `bv_n4` | `line5` | 5 | 3 | 7 | 8 | **1** | **1** | 1 | **PASS** | **1.000000** |
| `qaoa_n6_grid` | `grid2x3` | 6 | 10 | 17 | 2 | **0** | **0** | 0 | **PASS** | **1.000000** |
| `rand_n5` | `line5` | 5 | 30 | 30 | 0 | **0** | **0** | 0 | **PASS** | **1.000000** |
| `nearclif_n5` | `line5` | 5 | 20 | 36 | 0 | **0** | **0** | 0 | **PASS** | **1.000000** |
| **Total** | | | | | **37** | **21** | **19** | **20** | **ALL PASS** | **1.000000** |

### 4.2 Systematic Ablation Study

To isolate the contribution of each architectural component, we executed a complete ablation study:

```
[Reference (Shortest-Path)]             : 37 SWAPs  (Baseline floor)
   │
   ▼  + Front Layer + Lookahead Heuristic
[SABRE (Forward-Only, No Reverse)]      : 35 SWAPs  (-5.4% vs Ref)
   │
   ▼  + Reverse-Traversal Layout (SABRE Layout)
[SABRE (Baseline, 2 Rounds)]            : 21 SWAPs  (-43.2% vs Ref)
   │
   ▼  + Topological Hub Seeding + Deep Convergence (3 Rounds)
[SABRE (Improved, Ours)]                : 19 SWAPs  (-48.6% vs Ref, -9.5% vs Baseline)

[Qiskit SABRE Industry Baseline]        : 20 SWAPs  (-45.9% vs Ref)
```

**Key Takeaways from Ablation:**
- Moving from Forward-Only to Reverse-Traversal yields a massive drop from 35 to 21 SWAPs (14 SWAPs eliminated). Forward-only placement suffers because the initial identity mapping forces unnecessary routing on early gates. Reverse-traversal aligns the starting layout with initial gate clusters.
- Our Topological Hub Multi-Seeding eliminates 2 additional SWAPs (on `qft_n5_line` and `qft_n5_hhex`), outperforming Qiskit SABRE by 1 SWAP overall.

---

## 5. Simulator Stress Study & Part-1 Integration

Routing profoundly impacts physical circuit complexity. To evaluate this empirically, we coupled our routed outputs back into our Part-1 C++ Statevector backend (`Simulator('statevector')`).

We evaluated Quantum Fourier Transform (QFT) circuits on linear chains for $n \in \{4, 6, 8, 10, 12, 14, 16\}$:
- **Two-Qubit Gate Expansion:** For $n = 16$, unrouted QFT contains 128 two-qubit gates. After nearest-neighbor routing, the circuit expands to **330 two-qubit gates** (a **$2.58\times$ gate overhead**).
- **Circuit Depth Expansion:** Unrouted depth grows from 32 to **112** (a **$3.50\times$ depth overhead**).
- **Simulation Runtime Impact:** Replaying the routed circuit on the Part-1 statevector simulator requires $1.57\times$ to $2.16\times$ longer execution time compared to the unrouted circuit, directly exercising the simulator's gate dispatch and OpenMP thread synchronization kernels far more intensely than the original input.

---

## 6. Oral Defense Preparation (§9.1 Spec Alignment)

### Q1: Your routed circuit gives a different bit-string distribution from the original. Is it wrong, or is it the output layout permutation? Show me the mapping that reconciles them.
**Answer:** The circuit is correct; the difference arises solely from the output layout permutation $\pi_{\text{final}}$. Because routing inserts SWAP gates, logical qubit $i$ terminates at physical qubit $\pi_{\text{final}}[i]$. In our simulator, basis states $|b\rangle$ are indexed such that logical qubit 0 is the MSB. To reconcile distributions, each logical basis bitstring $b = (b_0, b_1, \dots, b_{n-1})$ corresponds to physical basis index:
$$\text{idx}_{\text{phys}}(b) = \sum_{i=0}^{n-1} b_i 2^{m - 1 - \text{cmap}(\pi_{\text{final}}[i])}$$
with all unallocated ancillae fixed to $|0\rangle$. When mapped through this index transformation, the routed statevector matches the original with exact analytical fidelity $F = |\langle \psi_{\text{orig}} | \psi_{\text{routed, unpacked}} \rangle|^2 = 1.000000$.

### Q2: Walk me through one SABRE look-ahead decision on this front layer. What does the decay factor do?
**Answer:** Suppose front layer $F$ contains non-adjacent gate $(l_1, l_2)$ situated at physical qubits $(u, v)$ with distance $D(u, v) = 2$. Candidate SWAPs are all edges incident to $u$ or $v$. For each candidate edge $(u, w)$, we compute trial layout $\pi'$. We evaluate $H = \frac{1}{|F|}\sum_{F} D(\pi') + \frac{W_E}{|E|}\sum_{E} D(\pi')$. The cost is scaled by $\max(\text{decay}[u], \text{decay}[w])$. The decay factor starts at 1.0 and increments by $\delta = 0.001$ each time a qubit is swapped. It acts as an adaptive tabu penalty: if swapping $(u, w)$ does not resolve a gate in $F$, its decay increases, ensuring that the router cannot thrash or bounce back and forth between identical states indefinitely.

### Q3: Why is minimum-SWAP routing NP-hard? What problem does the initial-mapping step reduce from?
**Answer:** Minimum-SWAP routing is NP-hard because it simultaneously solves two NP-hard combinatorial optimization problems:
1. **Initial Allocation:** Reduces from the **Subgraph Isomorphism Problem**. Finding an initial layout that requires 0 SWAPs is equivalent to deciding whether the circuit interaction graph $G_{\text{circ}}$ is a subgraph of the hardware coupling graph $G$, which is NP-complete.
2. **SWAP Routing:** Once allocated, routing reduces to the **Token Swapping Problem** on graphs (transposing vertices to reach target positions in minimal swaps), which is NP-hard even on trees and restricted planar graphs.

### Q4: Where does your router beat Qiskit, where does it lose, and why?
**Answer:** Our router **beats Qiskit SABRE** on `qft_n5_hhex` (6 SWAPs vs. Qiskit's 7 SWAPs) and matches Qiskit across all other benchmarks (`ghz_n5`: 2 vs 2; `qft_n5_line`: 10 vs 10; `bv_n4`: 1 vs 1; `qaoa_n6_grid`: 0 vs 0; random/clifford: 0 vs 0). We beat Qiskit on Heavy-Hex because our improved router performs topological hub multi-seeding: it specifically identifies degree-4 routing vertices (nodes 8 and 19) and evaluates reverse-traversal convergence from these central hubs. Qiskit's default `SabreLayout` uses randomized starting seeds that occasionally terminate in local minima near degree-2 and degree-3 bridges, incurring an extra routing step.

### Q5: When is a bridge gate cheaper than a SWAP?
**Answer:** A bridge gate implements a $\text{CNOT}(a, c)$ between distance-2 qubits across an intermediate qubit $b$ ($a - b - c$) using 4 physical CNOTs:
$$\text{CNOT}(a, b), \quad \text{CNOT}(b, c), \quad \text{CNOT}(a, b), \quad \text{CNOT}(b, c)$$
In contrast, routing via SWAP requires 1 SWAP + 1 native CNOT = $3 + 1 = 4$ CNOTs, followed by another SWAP ($+3$ CNOTs) if the layout must be restored. A bridge gate is strictly cheaper when:
1. Qubits $a$ and $c$ only interact **once** and never interact with other qubits in that region again.
2. The current qubit layout is already globally optimal for subsequent operations, meaning a SWAP would disrupt future gate alignments and necessitate a reverse SWAP later.
Conversely, if $a$ and $c$ must interact multiple times, or if $a$ needs to proceed further down the chain to interact with qubits beyond $c$, paying the 1 SWAP upfront is cheaper than repeatedly bridging.
