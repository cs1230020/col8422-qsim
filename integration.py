"""COL8422 — Integration layer over the four backends.

Everything goes through the common interface (`simulator.Simulator`). This
module adds what the spec asks of the integration layer:

* `Circuit`: a recorded gate list, so one circuit can be replayed on any
  backend (and on Qiskit for baselines).
* `recommend(circuit)`: an explicit, rule-based choice of backend with the
  reason, based on the circuit's structure (Clifford / Clifford+T count /
  nearest-neighbour / size). It is advice that is always printed, never a
  hidden switch.
* `run(circuit, backend)`: runs on one backend and reports cleanly. If the
  backend raises UnsupportedOperationError the error is caught and returned in
  the result (never silently replaced by another backend). With
  `backend="auto"` the recommended backend is used and that choice is
  reported in the result.
* `compare(circuit)`: runs the same circuit on all four backends and reports,
  per backend, success / unsupported / error, the time, and exact agreement
  with the statevector backend (state fidelity, or Pauli expectations for the
  stabilizer backend).
* `check_all()`: runs the instructor harness for all four backends.

Command line:
    python integration.py --check-all
    python integration.py --circuit ghz --n 12 [--backend auto|statevector|...]
    python integration.py --demo
"""

from __future__ import annotations

import argparse
import math
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import circuits  # noqa: E402
from simulator import Simulator, UnsupportedOperationError  # noqa: E402

BACKENDS = ("statevector", "stabilizer", "mps", "dd")
_PI4 = math.pi / 4
_TOL = 1e-9


# ---------------------------------------------------------------------------
# Recorded circuits
# ---------------------------------------------------------------------------

@dataclass
class Circuit:
    n: int
    ops: list = field(default_factory=list)   # (gate, qubits tuple, params dict)
    name: str = "circuit"

    # The recorder implements just the gate calls of the interface.
    def apply_1q_gate(self, gate, qubit, **params):
        self.ops.append((gate, (qubit,), dict(params)))

    def apply_2q_gate(self, gate, ctrl, tgt, **params):
        self.ops.append((gate, (ctrl, tgt), dict(params)))

    @classmethod
    def record(cls, n: int, build: Callable, name: str = "circuit") -> "Circuit":
        c = cls(n=n, name=name)
        build(c)
        return c

    def replay(self, sim) -> None:
        for g, qs, p in self.ops:
            if len(qs) == 1:
                sim.apply_1q_gate(g, qs[0], **p)
            else:
                sim.apply_2q_gate(g, qs[0], qs[1], **p)


def named_circuit(name: str, n: int, seed: int = 0) -> Circuit:
    """The benchmark circuits of circuits.py, recorded. BV uses n data qubits + 1."""
    rng = np.random.default_rng(seed)
    if name == "ghz":
        return Circuit.record(n, lambda s: circuits.ghz(s, n), name)
    if name == "qft":
        return Circuit.record(n, lambda s: circuits.qft(s, n), name)
    if name == "bv":
        secret = int(rng.integers(1, 2 ** min(n, 62)))
        return Circuit.record(n + 1, lambda s: circuits.bv_circuit(s, n, secret), name)
    if name == "qaoa_1d":
        p = 2
        g, b = list(rng.uniform(0, math.pi, p)), list(rng.uniform(0, math.pi / 2, p))
        return Circuit.record(n, lambda s: circuits.qaoa_1d(s, n, p, g, b), name)
    if name == "near_clifford":
        return Circuit.record(n, lambda s: circuits.near_clifford(s, n, rng, max(1, n // 4)), name)
    if name == "random_universal":
        return Circuit.record(n, lambda s: circuits.random_universal(s, n, rng, depth_factor=5), name)
    raise ValueError(f"unknown circuit {name!r}")


# ---------------------------------------------------------------------------
# Structure analysis and backend recommendation
# ---------------------------------------------------------------------------

def _k(angle: float) -> int | None:
    """angle = k*pi/4 -> k mod 8, else None."""
    x = angle / _PI4
    k = round(x)
    return int(k) % 8 if abs(x - k) <= _TOL else None


def t_cost(op) -> int | None:
    """Number of T gates the stabilizer backend needs for this gate, or None if
    the gate is outside Clifford + T. Mirrors backends/stabilizer.py."""
    g, _, p = op
    if g in ("H", "X", "Y", "Z", "S", "CNOT", "CZ", "SWAP"):
        return 0
    if g == "T":
        return 1
    if g == "U":
        ks = [_k(p["lam"]), _k(p["theta"]), _k(p["phi"])]
        return None if None in ks else sum(k & 1 for k in ks)
    if g == "CU":
        th, ph, la = p["theta"], p["phi"], p["lam"]
        ks = [_k((la + ph) / 2), _k((la - ph) / 2),
              _k(-th / 2), _k(-(ph + la) / 2), _k(th / 2), _k(ph)]
        return None if None in ks else sum(k & 1 for k in ks)
    return None


@dataclass
class Profile:
    n: int
    gates: int
    two_qubit: int
    t_count: int | None        # None: has gates outside Clifford + T
    nearest_neighbour: bool
    max_gates_per_bond: int    # most 2-qubit gates acting across one chain bond


def profile(c: Circuit) -> Profile:
    t_total, nn, two = 0, True, 0
    per_bond = [0] * max(1, c.n - 1)
    for op in c.ops:
        tc = t_cost(op)
        t_total = None if (t_total is None or tc is None) else t_total + tc
        if len(op[1]) == 2:
            two += 1
            a, b = op[1]
            if abs(a - b) != 1:
                nn = False
            else:
                per_bond[min(a, b)] += 1
    return Profile(c.n, len(c.ops), two, t_total, nn, max(per_bond))


def recommend(c: Circuit) -> tuple[str, str]:
    """Explicit rules (documented in the report). Returns (backend, reason)."""
    p = profile(c)
    if p.t_count == 0:
        return "stabilizer", "all gates are Clifford: polynomial-time tableau simulation"
    if p.t_count is not None and p.t_count <= 20:
        return "stabilizer", f"Clifford + {p.t_count} T gates: at most 2^{p.t_count} stabilizer terms"
    # Each 2-qubit gate across a bond can at most double (controlled gates) its
    # bond dimension in practice; <= 12 gates per bond keeps chi near or below
    # the MPS limit of 64 = 2^6 (e.g. QAOA with p <= 6 layers).
    if p.nearest_neighbour and p.max_gates_per_bond <= 12 and p.n > 20:
        return "mps", (f"nearest-neighbour 1D chain, at most {p.max_gates_per_bond} 2-qubit gates "
                       "per bond: low bond dimension")
    if p.n <= 28:
        return "statevector", f"generic gates and n = {p.n} fits in memory (16·2^n bytes)"
    return "dd", (f"n = {p.n} is too large for a dense statevector; a decision diagram "
                  "is exact and stays small if the state is structured")


# ---------------------------------------------------------------------------
# Running and reporting
# ---------------------------------------------------------------------------

@dataclass
class RunResult:
    backend: str
    status: str                 # "ok" | "unsupported" | "error"
    seconds: float = 0.0
    counts: dict | None = None
    message: str = ""
    chosen_by: str = "user"     # "user" or "auto: <reason>"


def run(c: Circuit, backend: str = "auto", shots: int = 1000) -> RunResult:
    chosen = "user"
    if backend == "auto":
        backend, reason = recommend(c)
        chosen = f"auto: {reason}"
    t0 = time.perf_counter()
    try:
        sim = Simulator(backend)
        sim.initialize(c.n)
        c.replay(sim)
        counts = sim.sample(shots) if shots else None
        return RunResult(backend, "ok", time.perf_counter() - t0, counts, "", chosen)
    except UnsupportedOperationError as e:
        return RunResult(backend, "unsupported", time.perf_counter() - t0, None, str(e), chosen)
    except Exception as e:  # noqa: BLE001 — report every failure cleanly
        return RunResult(backend, "error", time.perf_counter() - t0, None,
                         f"{type(e).__name__}: {e}", chosen)


def _agreement(sim, ref_sim, n: int, rng: np.random.Generator) -> str:
    """Exact agreement with the statevector backend: state fidelity when the
    backend exposes amplitudes, else the worst error over random Pauli
    expectation values (stabilizer)."""
    sv = getattr(type(sim), "statevector", None)
    if sv is not None and n <= 20:
        a, b = np.asarray(sim.statevector), np.asarray(ref_sim.statevector)
        return f"fidelity vs statevector = {abs(np.vdot(a, b)) ** 2:.6f}"
    paulis = ["".join(rng.choice(list("IXYZ"), size=n)) for _ in range(40)]
    err = max(abs(sim.expectation(p) - ref_sim.expectation(p)) for p in paulis)
    return f"max |<P>| error over 40 random Paulis = {err:.1e}"


def compare(c: Circuit) -> list[RunResult]:
    """Same circuit on all four backends; agreement checked against statevector."""
    res, sims = [], {}
    for b in BACKENDS:
        t0 = time.perf_counter()
        try:
            sim = Simulator(b)
            sim.initialize(c.n)
            c.replay(sim)
            sims[b] = sim
            res.append(RunResult(b, "ok", time.perf_counter() - t0))
        except UnsupportedOperationError as e:
            res.append(RunResult(b, "unsupported", time.perf_counter() - t0, None, str(e)))
        except Exception as e:  # noqa: BLE001
            res.append(RunResult(b, "error", time.perf_counter() - t0, None, f"{type(e).__name__}: {e}"))
    ref = sims.get("statevector")
    rng = np.random.default_rng(1)
    for r in res:
        if r.status == "ok" and ref is not None and r.backend != "statevector":
            r.message = _agreement(sims[r.backend], ref, c.n, rng)
    return res


def print_results(c: Circuit, res: list[RunResult]) -> None:
    rec = recommend(c)
    print(f"\n  {c.name}: n = {c.n}, {len(c.ops)} gates; recommended backend: {rec[0]} ({rec[1]})")
    print(f"  {'backend':<12} {'status':<12} {'time (s)':>9}  note")
    for r in res:
        print(f"  {r.backend:<12} {r.status:<12} {r.seconds:>9.4f}  {r.message}")


def check_all() -> int:
    """Instructor harness on all four backends; exit status 0 only if all pass."""
    worst = 0
    for b in BACKENDS:
        proc = subprocess.run([sys.executable, str(ROOT / "harness.py"), "--backend", b],
                              cwd=ROOT, capture_output=True, text=True)
        line = next((l.strip() for l in proc.stdout.splitlines() if "Correctness gate" in l),
                    proc.stderr.strip().splitlines()[-1] if proc.stderr.strip() else "no output")
        print(f"  {b:<12} exit {proc.returncode}  {line}")
        worst = max(worst, proc.returncode)
    return worst


def check_part2() -> int:
    """Instructor route harness on baseline and improved routers."""
    harness_path = ROOT / "part2" / "grader" / "route_harness.py"
    if not harness_path.exists():
        print("  part2 route harness not found")
        return 1
    proc = subprocess.run([
        sys.executable, str(harness_path),
        "--router", "router",
        "--improved", "router_improved",
        "--csv", str(ROOT / "results" / "mine.csv")
    ], cwd=ROOT, capture_output=True, text=True)
    summary_lines = [l.strip() for l in proc.stdout.splitlines() if "Improvement:" in l or "total SWAPs" in l or "gate: ALL PASS" in l]
    summary = " | ".join(summary_lines) if summary_lines else ("OK" if proc.returncode == 0 else "FAIL")
    print(f"  {'part2-route':<12} exit {proc.returncode}  {summary}")
    return proc.returncode


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check-all", action="store_true", help="run harness.py for all four backends")
    ap.add_argument("--part2", action="store_true", help="run route_harness.py for Part 2 routers")
    ap.add_argument("--check-all-parts", action="store_true", help="run both Part 1 and Part 2 harnesses")
    ap.add_argument("--circuit", choices=["ghz", "qft", "bv", "qaoa_1d", "near_clifford", "random_universal"])
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("--backend", default="all", help="auto | all | " + " | ".join(BACKENDS))
    ap.add_argument("--demo", action="store_true", help="compare all backends on every circuit at n=10")
    a = ap.parse_args(argv)
    if a.check_all:
        return check_all()
    if a.part2:
        return check_part2()
    if a.check_all_parts:
        w1 = check_all()
        w2 = check_part2()
        return max(w1, w2)
    if a.demo:
        for name in ("ghz", "qft", "bv", "qaoa_1d", "near_clifford", "random_universal"):
            c = named_circuit(name, 10)
            print_results(c, compare(c))
        return 0
    if a.circuit:
        c = named_circuit(a.circuit, a.n)
        if a.backend == "all":
            print_results(c, compare(c))
        else:
            r = run(c, a.backend)
            print(f"  {c.name} n={c.n} on {r.backend} [{r.chosen_by}]: {r.status} in {r.seconds:.4f} s {r.message}")
        return 0
    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
