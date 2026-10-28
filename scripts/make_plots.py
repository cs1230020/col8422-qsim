"""Scaling plots from results/scaling_*.csv -> results/*.png (used by the report).

fig_scaling.png   one panel per backend on its assigned circuit: ours vs Qiskit Aer
fig_stabilizer_k.png  stabilizer on near-Clifford circuits with k = 0, 5, 10, 20 T gates
fig_mps_p.png     MPS on 1D QAOA with p = 1, 2, 3, 5 layers
Log-scale time axis; Qiskit is dashed with open markers and every series has its
own marker shape, so identity never depends on colour alone.
"""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"

# Reference categorical palette (validated: lightness, chroma, CVD separation).
C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
MARKERS = ["o", "s", "^", "D"]

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": AXIS,
    "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.titlesize": 8.5, "axes.titleweight": "bold", "axes.titlecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 200,
})


def load(tag: str):
    p = RES / f"scaling_{tag}.csv"
    if not p.exists():
        return None
    with open(p) as fh:
        rows = list(csv.DictReader(fh))
    n = [int(r["n"]) for r in rows]
    t = [float(r["time_s"]) for r in rows]
    q = [float(r["qiskit_time_s"]) for r in rows]
    return n, t, q


def crossover(n, t, q):
    """Smallest n from which ours is faster at every measured Qiskit point."""
    pts = [(a, b, c) for a, b, c in zip(n, t, q) if not math.isnan(c)]
    for i, (a, _, _) in enumerate(pts):
        if all(b < c for _, b, c in pts[i:]):
            return a
    return None


def style(ax, xlabel="n (qubits; BV: data qubits)"):
    ax.set_yscale("log")
    ax.grid(True, which="major", color=GRID, linewidth=0.5)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("time (s)")


def label_end(ax, x, y, text, color, above=False):
    # ours: right of / below its last point; Qiskit: left of / above its last point
    off, ha, va = ((-7, 0), "right", "center") if above else ((4, -2), "left", "top")
    ax.annotate(text, (x, y), xytext=off, textcoords="offset points", ha=ha, va=va,
                fontsize=5.5, color=INK2)


def plot_pair(ax, tag, title, ours_name, n_max=40):
    ax.tick_params(labelsize=5.5)
    d = load(tag)
    if d is None:
        ax.set_visible(False)
        return None
    n_all, t_all, q_all = d
    x = crossover(n_all, t_all, q_all)
    keep = [i for i, v in enumerate(n_all) if v <= n_max]
    n = [n_all[i] for i in keep]
    t = [t_all[i] for i in keep]
    q = [q_all[i] for i in keep]
    ax.plot(n, t, color=C[0], lw=1.5, marker="o", ms=2.5, label="our backend")
    qn = [a for a, c in zip(n, q) if not math.isnan(c)]
    qt = [c for c in q if not math.isnan(c)]
    ax.plot(qn, qt, color=C[1], lw=1.5, ls="--", marker="s", ms=2.5, mfc="white", label="Qiskit Aer statevector")
    label_end(ax, n[-1], t[-1], ours_name, C[0])
    if qn:
        label_end(ax, qn[-1], qt[-1], "Qiskit", C[1], above=True)
    if x is not None and x > min(n):
        ax.axvline(x, color=MUTED, lw=0.8, ls=":")
        ax.annotate(f"n={x}", xy=(x, 0.96), xycoords=("data", "axes fraction"),
                    xytext=(2, 0), textcoords="offset points", fontsize=5.5, color=INK2, va="top")
    ax.set_title(title, loc="left")
    style(ax)
    ax.set_xlim(min(n) - 1, max(n) + 6)
    return x
def main() -> int:
    fig, axes = plt.subplots(2, 2, figsize=(3.6, 3.9))
    xs = {}
    xs["statevector"] = plot_pair(axes[0][0], "statevector_random_universal", "A  SV · random", "SV")
    xs["stabilizer"] = plot_pair(axes[0][1], "stabilizer_near_clifford", "B  stab. · near-Cl.", "stab.")
    xs["mps"] = plot_pair(axes[1][0], "mps_qaoa_1d_p2", "C  MPS · QAOA p=2", "MPS")
    xs["dd"] = plot_pair(axes[1][1], "dd_bv", "D  DD · BV", "DD")
    for ax in axes.flat:
        ax.title.set_fontsize(6.8)
        ax.xaxis.label.set_fontsize(6)
        ax.yaxis.label.set_fontsize(6)
        ax.set_xlabel("n")
    h, lab = axes[0][1].get_legend_handles_labels()
    fig.legend(h, lab, loc="upper center", ncol=2, frameon=False, fontsize=6.3)
    fig.tight_layout(rect=(0, 0, 1, 0.95), h_pad=0.6, w_pad=0.4)
    fig.savefig(RES / "fig_scaling.png")
    plt.close(fig)

    for fname, tags, labels, title, qtag in (
        ("fig_stabilizer_k.png", ["stabilizer_near_clifford_k0", "stabilizer_near_clifford_k5",
                                  "stabilizer_near_clifford_k10", "stabilizer_near_clifford_k20"],
         ["k = 0", "k = 5", "k = 10", "k = 20"], "Stabilizer on Clifford + k T gates",
         "stabilizer_near_clifford_k20"),
        ("fig_mps_p.png", ["mps_qaoa_1d_p1", "mps_qaoa_1d_p2", "mps_qaoa_1d_p3", "mps_qaoa_1d_p5"],
         ["p = 1", "p = 2", "p = 3", "p = 5"], "MPS on 1D QAOA with p layers", "mps_qaoa_1d_p5"),
    ):
        fig, ax = plt.subplots(figsize=(3.4, 2.9))
        for i, (tag, lab) in enumerate(zip(tags, labels)):
            d = load(tag)
            if d is None:
                continue
            n, t, _ = d
            ax.plot(n, t, color=C[i], lw=2, marker=MARKERS[i], ms=3.5, label=lab)
        d = load(qtag)
        if d is not None:
            n, _, q = d
            qn = [a for a, c in zip(n, q) if not math.isnan(c)]
            qt = [c for c in q if not math.isnan(c)]
            ax.plot(qn, qt, color=MUTED, lw=1.5, ls="--", marker="s", ms=3, mfc="white",
                    label=f"Qiskit Aer ({labels[-1]})")
        ax.set_title(title, loc="left")
        style(ax, "n (qubits)")
        h, lab = ax.get_legend_handles_labels()
        fig.legend(h, lab, loc="lower center", ncol=3, frameon=False, fontsize=6.5)
        fig.tight_layout(rect=(0, 0.14, 1, 1))
        fig.savefig(RES / fname)
        plt.close(fig)

    # Where the structured backends lose: dense random circuits (correctness run)
    cp = RES / "correctness_table.csv"
    if cp.exists():
        with open(cp) as fh:
            rows = [r for r in csv.DictReader(fh) if r["circuit"] == "random_universal"]
        fig, (a1, a2) = plt.subplots(2, 1, figsize=(3.4, 4.4))
        for i, (b, lab) in enumerate((("statevector", "statevector"), ("mps", "MPS (χmax = 64)"), ("dd", "DD"))):
            pts = [(int(r["n"]), float(r["seconds"])) for r in rows
                   if r["backend"] == b and r["seconds"] not in ("", None)]
            if pts:
                a1.plot([p[0] for p in pts], [p[1] for p in pts], color=C[[0, 2, 3][i]], lw=2,
                        marker=MARKERS[i], ms=3.5, label=lab)
        a1.set_title("Random universal circuits: time", loc="left")
        a1.set_xticks([4, 8, 12, 16, 20])
        style(a1, "n (qubits)")
        a1.legend(loc="upper left", frameon=False, fontsize=6.5)
        f, e = [], []
        for r in rows:
            if r["backend"] == "mps" and r["metric"].startswith("F="):
                f.append((int(r["n"]), float(r["metric"][2:])))
                est = r["note"].split("fidelity estimate=")[-1] if "fidelity estimate=" in r["note"] else "nan"
                e.append((int(r["n"]), float(est)))
        if f:
            a2.plot([p[0] for p in f], [p[1] for p in f], color=C[2], lw=2, marker="^", ms=4, label="measured fidelity")
            a2.plot([p[0] for p in e], [p[1] for p in e], color=MUTED, lw=1.5, ls="--", marker="o", ms=3.5,
                    mfc="white", label="fidelity_estimate")
        a2.set_yscale("log")
        a2.grid(True, color=GRID, linewidth=0.5)
        a2.set_xlabel("n (qubits)")
        a2.set_ylabel("fidelity")
        a2.set_title("MPS on random circuits: fidelity", loc="left")
        a2.set_xticks([4, 8, 12, 16, 20])
        a2.legend(loc="lower left", frameon=False, fontsize=6.5)
        fig.tight_layout()
        fig.savefig(RES / "fig_loses.png")
        plt.close(fig)

    with open(RES / "crossover.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["backend", "measured_crossover_n"])
        for k, v in xs.items():
            w.writerow([k, "" if v is None else v])
    print("plots written:", ", ".join(p.name for p in sorted(RES.glob("fig_*.png"))))
    print("crossover:", xs)
    return 0


if __name__ == "__main__":
    sys.exit(main())
