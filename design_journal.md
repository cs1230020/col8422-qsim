# Design journal — COL8422 Project Part 1

Weekly log of implementation decisions and dead ends, one section per member
per week. Keep it honest: this is cross-checked against the oral defense.

For each week, note:
- what was built or changed, and why that design;
- what didn't work (dead ends, bugs that took a while);
- what's next.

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

### _Partner_ — Statevector (A) and MPS (C)

- …
