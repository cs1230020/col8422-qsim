# COL8422 Project Part 2 -- Simulator Stress Study
# Evaluates Part-1 Statevector simulator performance on unrouted vs routed QFT circuits.
# Authors: Arnesh (Member A & C), Shashank (Member B & D)

from __future__ import annotations

import os
import sys
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_PART2 = os.path.abspath(os.path.join(_HERE, "part2"))
_PART1 = os.path.abspath(_HERE)
for p in (_PART2, _PART1):
    if p not in sys.path:
        sys.path.insert(0, p)

import matplotlib.pyplot as plt
import numpy as np

import circuits as C
import routing_common as rc
from part2.router import Router as BaselineRouter
from simulator import Simulator


def run_stress_study():
    qubit_range = [4, 6, 8, 10, 12, 14, 16]
    orig_times = []
    routed_times = []
    orig_2q = []
    routed_2q = []
    orig_depth = []
    routed_depth = []

    print("\n=== SIMULATOR STRESS STUDY (QFT on Linear Chain) ===")
    print(f"{'n':<4} {'Orig 2Q':<9} {'Routed 2Q':<11} {'Orig Depth':<12} {'Routed Depth':<14} {'Orig(ms)':<10} {'Routed(ms)':<12} {'Overhead':<10}")
    print("-" * 88)

    for n in qubit_range:
        ops_orig = rc.capture(C.qft, n)
        edges = rc.line_edges(n)
        r = BaselineRouter(edges)
        res = r.route(ops_orig, n)

        gc_orig = rc.gate_counts(ops_orig)
        gc_routed = rc.gate_counts(res.ops)
        d_orig = rc.circuit_depth(ops_orig)
        d_routed = rc.circuit_depth(res.ops)

        orig_2q.append(gc_orig["2q"])
        routed_2q.append(gc_routed["2q"])
        orig_depth.append(d_orig)
        routed_depth.append(d_routed)

        # Warmup and average timing
        reps = 3
        # Unrouted timing
        t_unrouted_list = []
        for _ in range(reps):
            sim1 = Simulator("statevector")
            sim1.initialize(n)
            t0 = time.perf_counter()
            rc.replay(ops_orig, sim1)
            t_unrouted_list.append((time.perf_counter() - t0) * 1000.0)
        t_orig = np.median(t_unrouted_list)
        orig_times.append(t_orig)

        # Routed timing
        t_routed_list = []
        for _ in range(reps):
            sim2 = Simulator("statevector")
            sim2.initialize(n)
            t0 = time.perf_counter()
            rc.replay(res.ops, sim2)
            t_routed_list.append((time.perf_counter() - t0) * 1000.0)
        t_routed = np.median(t_routed_list)
        routed_times.append(t_routed)

        ratio = t_routed / t_orig if t_orig > 0 else 1.0
        print(f"{n:<4} {gc_orig['2q']:<9} {gc_routed['2q']:<11} {d_orig:<12} {d_routed:<14} {t_orig:<10.2f} {t_routed:<12.2f} {ratio:<10.2f}x")

    # Plot results
    os.makedirs("results", exist_ok=True)
    plt.style.use("seaborn-v0_8-whitegrid" if "seaborn-v0_8-whitegrid" in plt.style.available else "default")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))

    # Left plot: Simulator execution time vs n
    ax1.plot(qubit_range, orig_times, "o-", color="#1976d2", linewidth=2, label="Unrouted QFT (Part-1 Statevector)")
    ax1.plot(qubit_range, routed_times, "s--", color="#d32f2f", linewidth=2, label="Routed QFT (Part-1 Statevector)")
    ax1.set_xlabel("Number of Qubits (n)", fontsize=11, fontweight="bold")
    ax1.set_ylabel("Execution Time (ms)", fontsize=11, fontweight="bold")
    ax1.set_title("Part-1 Simulator Execution Time vs Qubit Count", fontsize=12, fontweight="bold")
    ax1.set_xticks(qubit_range)
    ax1.legend(loc="upper left", frameon=True, fontsize=10)

    # Right plot: Two-qubit gate count and circuit depth expansion
    ax2.plot(qubit_range, orig_2q, "^-", color="#388e3c", linewidth=2, label="Unrouted 2Q Gates")
    ax2.plot(qubit_range, routed_2q, "v--", color="#f57c00", linewidth=2, label="Routed 2Q Gates (with SWAPs)")
    ax2.plot(qubit_range, orig_depth, ":", color="#7b1fa2", linewidth=1.5, label="Unrouted Depth")
    ax2.plot(qubit_range, routed_depth, "-.", color="#c2185b", linewidth=1.5, label="Routed Depth")
    ax2.set_xlabel("Number of Qubits (n)", fontsize=11, fontweight="bold")
    ax2.set_ylabel("Count / Depth", fontsize=11, fontweight="bold")
    ax2.set_title("Circuit Expansion under Nearest-Neighbor Routing", fontsize=12, fontweight="bold")
    ax2.set_xticks(qubit_range)
    ax2.legend(loc="upper left", frameon=True, fontsize=9.5)

    plt.tight_layout()
    out_png = "results/simulator_stress.png"
    plt.savefig(out_png, dpi=300)
    plt.close()
    print(f"\nSaved simulator stress plot to {out_png}")


if __name__ == "__main__":
    run_stress_study()
