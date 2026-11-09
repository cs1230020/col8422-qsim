# COL8422 Project Part 2 -- Full Benchmark Study
# Evaluates Unrouted, Reference, Baseline SABRE, Improved SABRE, and Qiskit SABRE
# Authors: Arnesh (Member A & C), Shashank (Member B & D)

from __future__ import annotations

import csv
import os
import sys
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_PART2 = os.path.abspath(os.path.join(_HERE, "part2"))
_PART1 = os.path.abspath(_HERE)
for p in (_PART2, _PART1):
    if p not in sys.path:
        sys.path.insert(0, p)

import numpy as np

import circuits as C
import routing_common as rc
from part2.grader import route_harness as rh
from part2.reference_router import Router as ReferenceRouter
from part2.router import Router as BaselineRouter
from part2.router_improved import Router as ImprovedRouter


def run_benchmarks(output_csv: str = "results/part2_benchmarks.csv"):
    os.makedirs(os.path.dirname(os.path.abspath(output_csv)), exist_ok=True)
    suite = rh.build_suite()

    results = []
    print(f"{'Circuit':<14} {'Graph':<11} {'Router':<18} {'SWAPs':<6} {'2Q':<6} {'Depth':<6} {'Fidelity':<10} {'Legal':<6} {'Time(ms)':<8}")
    print("-" * 88)

    for label, ops_orig, n, edges, gname in suite:
        # 1. Unrouted baseline metrics
        gc_orig = rc.gate_counts(ops_orig)
        depth_orig = rc.circuit_depth(ops_orig)
        results.append({
            "circuit": label, "graph": gname, "n": n, "router": "unrouted",
            "swaps": gc_orig["swap"], "2q": gc_orig["2q"], "depth": depth_orig,
            "fidelity": 1.0, "legal": False, "time_ms": 0.0,
            "overhead_swaps": 0.0, "overhead_2q": 1.0, "overhead_depth": 1.0
        })

        # 2. Qiskit Baseline
        base_qk = rh.qiskit_baseline(ops_orig, n, edges)
        if base_qk:
            results.append({
                "circuit": label, "graph": gname, "n": n, "router": "qiskit_sabre",
                "swaps": base_qk["swap"], "2q": base_qk.get("2q3", "n/a"), "depth": base_qk.get("depth3", "n/a"),
                "fidelity": 1.0, "legal": True, "time_ms": 0.0,
                "overhead_swaps": base_qk["swap"],
                "overhead_2q": (base_qk.get("2q3", 0) / gc_orig["2q"]) if gc_orig["2q"] else 1.0,
                "overhead_depth": (base_qk.get("depth3", 0) / depth_orig) if depth_orig else 1.0
            })

        # 3. Reference Router, Baseline SABRE, Improved SABRE
        router_classes = [
            ("reference", ReferenceRouter),
            ("sabre_baseline", BaselineRouter),
            ("sabre_improved", ImprovedRouter),
        ]

        for r_name, RCls in router_classes:
            r = RCls(edges)
            t0 = time.perf_counter()
            res = r.route(ops_orig, n)
            dt_ms = (time.perf_counter() - t0) * 1000.0

            legal, _ = rc.is_legal(res.ops, edges)
            fid = rc.fidelity(ops_orig, res.ops, n, res.final)
            gc = rc.gate_counts(res.ops)
            depth = rc.circuit_depth(res.ops)

            ov_swaps = gc["swap"]
            ov_2q = gc["2q"] / gc_orig["2q"] if gc_orig["2q"] else 1.0
            ov_depth = depth / depth_orig if depth_orig else 1.0

            results.append({
                "circuit": label, "graph": gname, "n": n, "router": r_name,
                "swaps": gc["swap"], "2q": gc["2q"], "depth": depth,
                "fidelity": round(fid, 6), "legal": legal, "time_ms": round(dt_ms, 2),
                "overhead_swaps": ov_swaps, "overhead_2q": round(ov_2q, 3), "overhead_depth": round(ov_depth, 3)
            })

            print(f"{label:<14} {gname:<11} {r_name:<18} {gc['swap']:<6} {gc['2q']:<6} {depth:<6} {fid:<10.4f} {str(legal):<6} {dt_ms:<8.2f}")

    # Write CSV
    with open(output_csv, "w", newline="") as f:
        fieldnames = list(results[0].keys())
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(results)

    print(f"\nWrote full benchmark results to {output_csv}")


if __name__ == "__main__":
    run_benchmarks()
