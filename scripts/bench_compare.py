"""Scaling benchmarks: our backend vs Qiskit Aer statevector on the SAME gate list.

benchmark.py has no Qiskit baseline for near_clifford and random_universal,
and draws a different BV secret for Qiskit than for the student backend. Here
every circuit is recorded once (integration.Circuit) and replayed on both.

Timing: our backend = median of 3 runs (initialise + all gates), like
benchmark.py. Qiskit = AerSimulator(method="statevector") run + result with
save_statevector (as benchmark.py), median of up to 3 runs. A series stops
when one point exceeds the 120 s budget; Qiskit also stops at --qiskit-max-n
(memory: 16·2^n bytes, plus a copy for the returned statevector).

Writes results/scaling_<backend>_<circuit>[_<variant>].csv and
results/ENVIRONMENT.txt.

    python scripts/bench_compare.py --all [--qiskit-max-n 30]
    python scripts/bench_compare.py --backend dd --circuit bv
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import platform
import statistics
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import circuits  # noqa: E402
from integration import Circuit  # noqa: E402
from simulator import Simulator  # noqa: E402

RESULTS = ROOT / "results"
BUDGET = 120.0


def build(circuit: str, n: int, variant: str) -> Circuit:
    rng = np.random.default_rng(2024_10_01 + n)
    if circuit == "ghz":
        return Circuit.record(n, lambda s: circuits.ghz(s, n), circuit)
    if circuit == "bv":
        secret = int(rng.integers(1, 2 ** min(n, 62)))
        return Circuit.record(n + 1, lambda s: circuits.bv_circuit(s, n, secret), circuit)
    if circuit == "qaoa_1d":
        p = int(variant[1:]) if variant else 2
        g, b = list(rng.uniform(0, math.pi, p)), list(rng.uniform(0, math.pi / 2, p))
        return Circuit.record(n, lambda s: circuits.qaoa_1d(s, n, p, g, b), circuit)
    if circuit == "near_clifford":
        k = max(1, n // 4) if not variant else int(variant[1:])
        return Circuit.record(n, lambda s: circuits.near_clifford(s, n, rng, k), circuit)
    if circuit == "random_universal":
        return Circuit.record(n, lambda s: circuits.random_universal(s, n, rng, depth_factor=5), circuit)
    raise ValueError(circuit)


def to_qiskit(c: Circuit):
    from qiskit import QuantumCircuit
    qc = QuantumCircuit(c.n)
    for g, qs, p in c.ops:
        if g in ("H", "X", "Y", "Z", "S", "T"):
            getattr(qc, g.lower())(qs[0])
        elif g == "U":
            qc.u(p["theta"], p["phi"], p["lam"], qs[0])
        elif g == "CNOT":
            qc.cx(*qs)
        elif g == "CZ":
            qc.cz(*qs)
        elif g == "SWAP":
            qc.swap(*qs)
        elif g == "CU":
            qc.cu(p["theta"], p["phi"], p["lam"], 0.0, *qs)
    qc.save_statevector()
    return qc


def time_ours(backend: str, c: Circuit, reps: int = 3) -> float:
    ts = []
    for _ in range(reps):
        sim = Simulator(backend)
        t0 = time.perf_counter()
        sim.initialize(c.n)
        c.replay(sim)
        ts.append(time.perf_counter() - t0)
        if ts[-1] > 10:
            break
    return statistics.median(ts)


_AER = None


def time_qiskit(c: Circuit, reps: int = 3) -> float:
    global _AER
    from qiskit_aer import AerSimulator
    if _AER is None:
        _AER = AerSimulator(method="statevector")
    qc = to_qiskit(c)
    ts = []
    for _ in range(reps):
        t0 = time.perf_counter()
        _AER.run(qc).result()
        ts.append(time.perf_counter() - t0)
        if ts[-1] > 10:
            break
    return statistics.median(ts)


def n_values(n_max: int, extra=()) -> list[int]:
    ns, n = [], 4
    while n <= n_max:
        ns.append(n)
        n += 2 if n < 20 else 4
    return ns + [x for x in extra if x > n_max]


def sweep(backend: str, circuit: str, variant: str, ns: list[int], qiskit_max_n: int) -> Path:
    RESULTS.mkdir(exist_ok=True)
    tag = f"{backend}_{circuit}" + (f"_{variant}" if variant else "")
    path = RESULTS / f"scaling_{tag}.csv"
    rows, q_alive, ours_alive = [], True, True
    print(f"\n== {tag}")
    for n in ns:
        if not ours_alive:
            break
        c = build(circuit, n, variant)
        t = time_ours(backend, c)
        q = float("nan")
        if q_alive and c.n <= qiskit_max_n:
            q = time_qiskit(c)
            if q > BUDGET / 2:
                q_alive = False
        rows.append({"backend": backend, "circuit": circuit, "variant": variant, "n": n,
                     "qubits": c.n, "gates": len(c.ops), "time_s": t, "qiskit_time_s": q})
        print(f"  n={n:>4} qubits={c.n:>4} gates={len(c.ops):>6}  ours={t:10.5f}s  qiskit={q:10.5f}s", flush=True)
        if t > BUDGET:
            ours_alive = False
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return path


PLAN = [
    # backend, circuit, variant, n_max, extra n beyond the step-2/4 grid
    ("statevector", "random_universal", "", 26, ()),
    ("statevector", "ghz", "", 28, ()),
    ("stabilizer", "bv", "", 40, (100, 200, 500, 1000)),
    ("stabilizer", "near_clifford", "", 40, (60, 80, 100)),
    ("stabilizer", "near_clifford", "k0", 40, (100, 200)),
    ("stabilizer", "near_clifford", "k5", 40, (100,)),
    ("stabilizer", "near_clifford", "k10", 40, (100,)),
    ("stabilizer", "near_clifford", "k20", 40, (60,)),
    ("mps", "qaoa_1d", "p1", 40, (100,)),
    ("mps", "qaoa_1d", "p2", 40, (100,)),
    ("mps", "qaoa_1d", "p3", 40, (100,)),
    ("mps", "qaoa_1d", "p5", 40, (100,)),
    ("dd", "bv", "", 40, (100, 200, 500)),
]


def write_environment(qiskit_max_n: int) -> None:
    lines = [f"machine: {platform.node()} ({platform.platform()})",
             f"cpu cores visible: {os.cpu_count()}",
             f"python: {platform.python_version()}"]
    try:
        import qiskit
        import qiskit_aer
        lines.append(f"qiskit {qiskit.__version__}, qiskit-aer {qiskit_aer.__version__}")
    except ImportError:
        lines.append("qiskit not installed")
    try:
        with open("/proc/meminfo") as fh:
            lines.append(fh.readline().strip())
    except OSError:
        pass
    lines.append(f"qiskit series capped at n <= {qiskit_max_n} qubits; budget {BUDGET:.0f} s per point")
    lines.append(f"date: {time.strftime('%Y-%m-%d %H:%M:%S %Z')}")
    (RESULTS / "ENVIRONMENT.txt").write_text("\n".join(lines) + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--backend")
    ap.add_argument("--circuit")
    ap.add_argument("--variant", default="")
    ap.add_argument("--n-max", type=int, default=40)
    ap.add_argument("--qiskit-max-n", type=int, default=30)
    a = ap.parse_args(argv)
    RESULTS.mkdir(exist_ok=True)
    write_environment(a.qiskit_max_n)
    if a.all:
        for backend, circuit, variant, n_max, extra in PLAN:
            sweep(backend, circuit, variant, n_values(n_max, extra), a.qiskit_max_n)
    else:
        sweep(a.backend, a.circuit, a.variant, n_values(a.n_max), a.qiskit_max_n)
    return 0


if __name__ == "__main__":
    sys.exit(main())
