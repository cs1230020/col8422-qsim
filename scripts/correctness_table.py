"""Correctness report: every backend x every benchmark circuit class, n <= 20.

Reference: exact NumPy statevector (tests/reference.py), independent of all
four backends. Metric:
  * statevector, MPS, DD: state fidelity |<ref|psi>|^2 from the `.statevector`
    property (MPS also reports its discarded truncation weight);
  * stabilizer (no amplitudes): exact probabilities of sampled bit strings via
    forced measurement, the linear cross-entropy ratio of a 20000-shot sample,
    and the worst |<P>| error over 100 random Pauli strings (see
    stabilizer_metric). Gates outside Clifford+T are reported as
    "unsupported" (UnsupportedOperationError), as the spec requires.
A (backend, circuit) series stops after a point that took longer than 60 s.

Writes results/correctness_table.csv and results/correctness_table.md.
"""

from __future__ import annotations

import csv
import math
import sys
import time
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))

import circuits  # noqa: E402
from reference import RefSim  # noqa: E402
from simulator import Simulator, UnsupportedOperationError  # noqa: E402

SIZES = [4, 8, 12, 16, 20]
CIRCUITS = ["ghz", "qft", "bv", "qaoa_1d", "near_clifford", "random_universal"]
BACKENDS = ["statevector", "stabilizer", "mps", "dd"]
SLOW = 60.0


def build(name: str, n: int):
    """Returns (n_qubits, apply(sim)) with a fixed seed per (circuit, n)."""
    rng_seed = 7000 + n
    if name == "ghz":
        return n, lambda s: circuits.ghz(s, n)
    if name == "qft":
        return n, lambda s: circuits.qft(s, n)
    if name == "bv":
        secret = int(np.random.default_rng(rng_seed).integers(1, 2 ** n))
        return n + 1, lambda s: circuits.bv_circuit(s, n, secret)
    if name == "qaoa_1d":
        r = np.random.default_rng(rng_seed)
        g, b = list(r.uniform(0, math.pi, 2)), list(r.uniform(0, math.pi / 2, 2))
        return n, lambda s: circuits.qaoa_1d(s, n, 2, g, b)
    if name == "near_clifford":
        return n, lambda s: circuits.near_clifford(s, n, np.random.default_rng(rng_seed), max(1, n // 4))
    if name == "random_universal":
        return n, lambda s: circuits.random_universal(s, n, np.random.default_rng(rng_seed), depth_factor=5)
    raise ValueError(name)


def stabilizer_metric(sim, ref: RefSim, nq: int, apply) -> tuple[str, bool]:
    """Exact and noise-robust checks for a backend without amplitudes:
    (1) exact probability of 10 sampled bit strings, computed on fresh copies
        of the state by forced sequential measurement (project), vs the
        reference probability;
    (2) linear cross-entropy ratio mean_{x~sample} p_ref(x) / sum_x p_ref(x)^2,
        which is 1 for a correct sampler however spread out the distribution
        (a plain TVD is dominated by shot noise once the support exceeds the
        number of shots);
    (3) worst |<P>| error over 100 random Pauli strings."""
    shots = 20000
    counts = sim.sample(shots)
    probs = ref.probs()
    xeb = sum(c * probs[int(b, 2)] for b, c in counts.items()) / shots / float(np.sum(probs ** 2))
    rng = np.random.default_rng(1)
    err_p = 0.0
    for b in list(counts)[:10]:
        s2 = Simulator("stabilizer")
        s2.initialize(nq)
        apply(s2)
        p = 1.0
        for q, ch in enumerate(b):
            p *= s2.project(q, int(ch))
        err_p = max(err_p, abs(p - probs[int(b, 2)]))
    err = 0.0
    for _ in range(100):
        pstr = "".join(rng.choice(list("IXYZ"), size=nq))
        err = max(err, abs(sim.expectation(pstr) - ref.expectation(pstr)))
    ok = err_p < 1e-9 and abs(xeb - 1) < 0.1 and err < 1e-9
    return f"XEB={xeb:.3f}; max|dp(x)|={err_p:.1e}; max|dP|={err:.1e}", ok


def main() -> int:
    only = None
    if "--only" in sys.argv:
        only = set(sys.argv[sys.argv.index("--only") + 1].split(","))
    keep = []
    if only and (ROOT / "results" / "correctness_table.csv").exists():
        with open(ROOT / "results" / "correctness_table.csv") as fh:
            keep = [r for r in csv.DictReader(fh) if r["backend"] not in only]
            for r in keep:
                r["n"] = int(r["n"])
    rows = []
    refs = {}
    for circ in CIRCUITS:
        for n in SIZES:
            nq, apply = build(circ, n)
            t0 = time.perf_counter()
            ref = RefSim(nq)
            apply(ref)
            refs[(circ, n)] = ref
            print(f"reference {circ} n={n} ({time.perf_counter() - t0:.1f} s)", flush=True)
        for backend in BACKENDS:
            if only and backend not in only:
                continue
            slow = False
            for n in SIZES:
                nq, apply = build(circ, n)
                ref = refs[(circ, n)]
                row = {"backend": backend, "circuit": circ, "n": n, "qubits": nq}
                if slow:
                    row.update(status="skipped", metric="", seconds="",
                               note=f"previous size took > {SLOW:.0f} s")
                    rows.append(row)
                    continue
                t0 = time.perf_counter()
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        sim = Simulator(backend)
                        sim.initialize(nq)
                        apply(sim)
                    dt = time.perf_counter() - t0
                    if backend == "stabilizer":
                        metric, ok = stabilizer_metric(sim, ref, nq, apply)
                        note = ""
                    else:
                        a = np.asarray(sim.statevector)
                        f = abs(np.vdot(ref.psi.reshape(-1), a)) ** 2
                        metric = f"F={f:.6f}"
                        ok = f >= 0.999
                        note = ""
                        if backend == "mps":
                            note = f"max bond={sim.max_bond_dim}, fidelity estimate={sim.fidelity_estimate:.2e}"
                    row.update(status="PASS" if ok else "FAIL", metric=metric, seconds=f"{dt:.3f}", note=note)
                    slow = dt > SLOW
                except UnsupportedOperationError as e:
                    row.update(status="unsupported", metric="", seconds=f"{time.perf_counter() - t0:.3f}",
                               note=str(e).split(":")[0])
                    slow = True  # same answer at every size
                rows.append(row)
                print(f"  {backend:<12} {circ:<17} n={n:>2}  {row['status']:<11} {row['metric']} {row['note']}",
                      flush=True)
    rows = keep + rows
    rows.sort(key=lambda r: (BACKENDS.index(r["backend"]), CIRCUITS.index(r["circuit"]), int(r["n"])))
    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    with open(out / "correctness_table.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["backend", "circuit", "n", "qubits", "status", "metric", "seconds", "note"])
        w.writeheader()
        w.writerows(rows)
    lines = ["| backend | circuit | " + " | ".join(f"n={n}" for n in SIZES) + " |",
             "|---|---|" + "---|" * len(SIZES)]
    for backend in BACKENDS:
        for circ in CIRCUITS:
            cells = []
            for n in SIZES:
                r = next(x for x in rows if x["backend"] == backend and x["circuit"] == circ and int(x["n"]) == n)
                cells.append(r["metric"] or r["status"])
            lines.append(f"| {backend} | {circ} | " + " | ".join(cells) + " |")
    (out / "correctness_table.md").write_text("\n".join(lines) + "\n")
    print("\nwritten results/correctness_table.csv and .md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
