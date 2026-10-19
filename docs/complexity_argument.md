# Complexity argument (written before benchmarking)

Spec §8.5: predict where and why each backend beats Qiskit Aer statevector on
its assigned circuit class. This is graded against the measured results, so
fill it in and **commit it before running the graded benchmarks**. The commit
timestamp is the evidence.

Baseline to beat: Qiskit Aer statevector (fp64) — O(2^n) memory and O(g · 2^n)
time for g gates; 48 GB per group caps it near n ≈ 31–32.

## A — Statevector (owner: _Partner_)
- Circuit class: random universal (Haar U3 + CNOT ladder, depth 10n)
- Cost model:
- Predicted crossover (n):
- Where it loses and why:

## B — Stabilizer (owner: Shashank)
- Circuit class: random Clifford + k T-gates, k ∈ {0, 5, 10, 20}
- Cost model:
- Predicted crossover (n, per k):
- Where it loses and why:

## C — MPS (owner: _Partner_)
- Circuit class: shallow QAOA on a 1D chain, p = 1…5
- Cost model:
- Predicted crossover (n, per p):
- Where it loses and why:

## D — Decision diagram (owner: Shashank)
- Circuit class: Bernstein–Vazirani, n = 8…30
- Cost model:
- Predicted crossover (n):
- Where it loses and why:
