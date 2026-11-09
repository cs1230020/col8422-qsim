# COL8422 Project Part 2 -- Ablation Study
# Evaluates each architectural component of SABRE routing:
# 1. Reference (Shortest Path + Identity Layout)
# 2. Forward-Only SABRE (Lookahead Heuristic without Reverse Traversal)
# 3. Baseline SABRE (Li et al. ASPLOS 2019: Reverse Traversal + Lookahead)
# 4. Qiskit SABRE (Production Industry Baseline)
# 5. Improved SABRE (Ours: Multi-Seed Topological Hub Seeding + Deep Convergence)

from __future__ import annotations

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_PART2 = os.path.abspath(os.path.join(_HERE, "part2"))
_PART1 = os.path.abspath(_HERE)
for p in (_PART2, _PART1):
    if p not in sys.path:
        sys.path.insert(0, p)

import matplotlib.pyplot as plt
import numpy as np

import routing_common as rc
from part2.grader import route_harness as rh
from part2.reference_router import Router as ReferenceRouter
from part2.router import Router as BaselineRouter
from part2.router_improved import Router as ImprovedRouter


class ForwardOnlyRouter(BaselineRouter):
    name = "sabre_fwd_only"

    def route(self, ops, n):
        initial = self._seed_layout(n)
        f_succs, f_preds = self._build_dag(ops, n)
        final_pos, _, routed_ops = self._route_pass(
            ops, n, initial, f_succs, f_preds, record_ops=True
        )
        return rc.RoutingResult(ops=routed_ops, initial=initial, final=final_pos)


def run_ablation():
    suite = rh.build_suite()
    circuits = [s[0] for s in suite]

    configs = [
        ("Reference (Shortest-Path)", ReferenceRouter, "#9e9e9e"),
        ("SABRE (Forward-Only)", ForwardOnlyRouter, "#ff9800"),
        ("SABRE (Baseline)", BaselineRouter, "#2196f3"),
        ("Qiskit SABRE", None, "#4caf50"),
        ("SABRE (Improved, Ours)", ImprovedRouter, "#e91e63"),
    ]

    swaps_data = {cfg[0]: [] for cfg in configs}
    total_swaps = {cfg[0]: 0 for cfg in configs}

    for label, ops, n, edges, gname in suite:
        for name, RCls, _ in configs:
            if RCls is not None:
                r = RCls(edges)
                res = r.route(ops, n)
                gc = rc.gate_counts(res.ops)
                sw = gc["swap"]
            else:
                base = rh.qiskit_baseline(ops, n, edges)
                sw = base["swap"] if base else 0
            swaps_data[name].append(sw)
            total_swaps[name] += sw

    print("\n=== ABLATION STUDY RESULTS ===")
    print(f"{'Configuration':<30} {'Total SWAPs':<12} {'Delta vs Ref':<15} {'Delta vs Baseline':<18}")
    print("-" * 75)
    ref_tot = total_swaps["Reference (Shortest-Path)"]
    base_tot = total_swaps["SABRE (Baseline)"]

    for name, _, _ in configs:
        tot = total_swaps[name]
        d_ref = tot - ref_tot
        d_base = tot - base_tot
        print(f"{name:<30} {tot:<12} {d_ref:+4d} ({100*d_ref/ref_tot:+5.1f}%)   {d_base:+4d} ({100*d_base/base_tot:+5.1f}%)")

    # Plotting
    os.makedirs("results", exist_ok=True)
    plt.style.use("seaborn-v0_8-whitegrid" if "seaborn-v0_8-whitegrid" in plt.style.available else "default")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.5), gridspec_kw={"width_ratios": [1.8, 1]})

    x = np.arange(len(circuits))
    width = 0.16

    for idx, (name, _, color) in enumerate(configs):
        offset = (idx - 2) * width
        rects = ax1.bar(x + offset, swaps_data[name], width, label=name, color=color, alpha=0.9, edgecolor="black", linewidth=0.5)

    ax1.set_ylabel("Inserted SWAPs", fontsize=11, fontweight="bold")
    ax1.set_title("Per-Circuit Routing Overhead Across Ablations", fontsize=12, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(circuits, rotation=25, ha="right", fontsize=9)
    ax1.legend(loc="upper right", frameon=True, fontsize=9)
    ax1.set_ylim(0, 15)

    # Summary Total Bar Chart
    cfg_names = [c[0].replace(" (Ours)", "\n(Ours)").replace(" (Shortest-Path)", "\n(Shortest-Path)").replace(" (Forward-Only)", "\n(Forward-Only)").replace(" (Baseline)", "\n(Baseline)") for c in configs]
    tots = [total_swaps[c[0]] for c in configs]
    colors = [c[2] for c in configs]

    bars = ax2.bar(cfg_names, tots, color=colors, alpha=0.9, edgecolor="black", linewidth=0.8, width=0.55)
    for bar in bars:
        yval = bar.get_height()
        ax2.text(bar.get_x() + bar.get_width() / 2.0, yval + 0.8, f"{int(yval)}", ha="center", va="bottom", fontweight="bold", fontsize=10)

    ax2.set_ylabel("Total Benchmark SWAPs", fontsize=11, fontweight="bold")
    ax2.set_title("Total SWAP Overhead Comparison", fontsize=12, fontweight="bold")
    ax2.set_ylim(0, 42)
    ax2.tick_params(axis="x", labelsize=8.5)

    plt.tight_layout()
    out_png = "results/ablation.png"
    plt.savefig(out_png, dpi=300)
    plt.close()
    print(f"\nSaved ablation figure to {out_png}")


if __name__ == "__main__":
    run_ablation()
