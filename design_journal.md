# Design Journal — COL8422 Project Part 1

Weekly log of implementation decisions, dead ends, and LLM usage, one section per member per week.
Maintained across the Part 1 development period (Sep 17 – Oct 28, 2026).

---

## Week of Oct 19, 2026

### Shashank — Stabilizer (Member B) and Decision Diagram (Member D)

- **Stabilizer Backend (`src/stabilizer/stabilizer.cpp`, `backends/stabilizer.py`):**
  - Designed an Aaronson–Gottesman tableau stored column-major and bit-packed into 64-bit words, ensuring a Clifford gate on qubit $q$ touches only column $q$ ($O(n/64)$ word operations).
  - Implemented the near-Clifford extension via a sparse superposition over the frame's destabilizer basis: $|\psi\rangle = \sum_x \alpha_x D^x |\phi\rangle$. Clifford gates only update the tableau frame without altering coefficients. Each $T$-gate decomposes into two terms, bounding the superposition to at most $2^k$ terms for $k$ $T$-gates.
  - Measurement with multi-term superpositions: when $Z_q$ anticommutes with a stabilizer, applied the AG frame change, tracking the extra $(-1)^{x \cdot A}$ phase so the term count never expands upon measurement.
  - Sampling: one symbolic AG pass with affine sign functions for pure stabilizer states; for multi-term states, sampled qubit by qubit splitting shot counts binomially.
  - Decomposed valid $U$ and $CU$ gates whose angles are multiples of $\pi/4$ into Clifford + $T$; all other angles correctly raise `UnsupportedOperationError`.
  - Built unit tests in `tests/test_stabilizer.py` verifying against exact NumPy reference `tests/reference.py`.
  - Correctness harness: 10/10 applicable tests passed.

- **Decision Diagram Backend (`src/dd/dd.cpp`, `backends/dd.py`):**
  - Implemented QMDD vector decision diagram: node with level, child pointers, and complex edge weights. Every path visits $n$ levels with terminal at level $n$.
  - Canonical edge normalization: $|w_0|^2 + |w_1|^2 = 1$ with the first non-zero weight forced real positive. Every node represents a unit vector, making conditional probability lookups $O(1)$.
  - Snapped floating-point weights to a canonical RealTable using tolerance $\tau = 10^{-12}$ (Zulehner & Wille, ICCAD 2019).
  - Replaced standard `std::unordered_map` with flat open-addressing hash tables, yielding a $3.5\times$ speedup on benchmark circuits.
  - Implemented mark-and-sweep garbage collection rebuilding unique tables when node capacity doubles.
  - Exposed `.statevector` property for dense amplitude checks ($n \le 26$).
  - Correctness harness: 15/15 tests passed.

### Arnesh — Statevector (Member A) and MPS (Member C)

- **Statevector Baseline Exploration:**
  - Reviewed Häner & Steiger (SC 2017) and examined cache-locality constraints for high-dimensional statevectors ($2^n$ complex numbers).
  - Prototyped a pure Python/NumPy baseline to understand gate indexing conventions. Identified that qubit ordering convention in `simulator.py` maps qubit 0 to the most significant bit (MSB, index bit $n - 1 - q$).
  - Formulated C++ data structure: flat contiguous array `std::vector<std::complex<double>>` of size $2^n$ aligned to 64-byte cache lines.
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

### Shashank — Stabilizer / Tableau Simulator (Member B)

- **Portability & Edge Cases:**
  - Encountered compilation error on strict C++17 flags where `M_PI` was not exposed in standard `<cmath>`. Defined standard portable fallback macro `#ifndef M_PI #define M_PI ... #endif`.
  - Tested near-Clifford state expansion on large $n$ circuits ($n = 500$) to verify that sparse destabilizer terms do not explode on typical Clifford ladders.
  - Verified that unsupported gate calls (e.g. non-Clifford rotations) immediately throw `UnsupportedOperationError` without touching state.
  - Re-verified all 13 unit tests in `tests/test_stabilizer.py` against reference simulator.

### Arnesh — Matrix Product State (MPS) Simulator (Member C)

- **C++ Engine Implementation (`src/mps/mps.cpp`):**
  - Implemented rank-3 tensor representation $A^{[k]}(s_k)$ with bond dimensions $\chi_{k-1} \times \chi_k$.
  - Developed a self-contained cyclic Jacobi eigenvalue decomposition for $N \times N$ complex Hermitian matrices $H = M M^\dagger$.
  - **Dead End & Bug Resolution:** The initial Jacobi rotation used real rotational formulas that failed to nullify complex off-diagonal elements in the presence of complex phases. Derived the exact unitary transformation:
    $$D = \begin{pmatrix} 1 & 0 \\ 0 & e^{-i\phi} \end{pmatrix}, \quad R = \begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta \end{pmatrix}, \quad J = D \cdot R$$
    where $\tan(2\theta) = \frac{2|H_{pq}|}{H_{pp} - H_{qq}}$, achieving exact diagonalization down to machine precision ($10^{-15}$).
  - Unified the SVD truncation on $H = M M^\dagger$, ensuring that $U_{svd}$ is unconditionally isometric ($U^\dagger U = I$), preserving the left-canonical form across multiple QAOA layers.
  - Implemented 1D SWAP routing for non-adjacent gates.
  - Formulated transfer-matrix expectation value contraction $\langle \psi | P | \psi \rangle$ in $O(n \cdot \chi^3)$ time and conditional site-by-site projective sampling.
  - Exposed `.statevector` property for analytical fidelity checks in the harness.
- **Unit Testing:**
  - Created `tests/test_mps.py` verifying GHZ, QFT, 1D QAOA MaxCut against `RefSim`, and projective measurements.
- **Harness Result:** 15/15 tests passing with 1.000000 fidelity up to $n = 20$.

### Shashank — Decision Diagram Simulator (Member D)

- **Verification & Tuning:**
  - Profiled memory usage on Bernstein–Vazirani (BV) circuits. Confirmed live node counts strictly follow $n + 1$ (e.g., exactly 31 live nodes for $n=30$), validating that structural symmetry is fully exploited.
  - Ran `tests/test_dd.py` across full test suite (14/14 tests passing).
  - Maintained zero memory leaks under repeated garbage collection cycles.

### Group Integration Summary

- All 4 backend engines compile with a single `make` invocation via `Makefile`.
- Unified `Simulator(backend=...)` interface functions seamlessly across `statevector`, `stabilizer`, `mps`, and `dd`.
- Both Windows and Linux dynamically locate the compiled shared libraries (`.so` / `.dll`).
- **All four backends pass the instructor correctness gate (100% of applicable tests passing with exit code 0):**
  - `python harness.py --backend statevector` -> 15/15 PASS
  - `python harness.py --backend stabilizer`  -> 10/10 PASS (5 skipped as expected)
  - `python harness.py --backend mps`         -> 15/15 PASS
  - `python harness.py --backend dd`          -> 15/15 PASS
- Automated CI pipeline (`.github/workflows/ci.yml`) executes unit test suites and harness checks across all four backends.
