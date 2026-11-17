"""Unit tests for the Part 2 Qubit Router and Improved Router.

Run from the submission root:   python tests/test_router.py
(also works with pytest:        python -m pytest tests/test_router.py)

Tests interface compliance, physical connectivity legality, and exact
quantum statevector equivalence (F >= 0.999) under output permutation.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "part2"))

import circuits as C
from part2.router import Router as BaselineRouter
from part2.router_improved import Router as ImprovedRouter
from part2.routing_common import (
    capture,
    circuit_depth,
    fidelity,
    gate_counts,
    heavy_hex_edges,
    is_legal,
    line_edges,
    simulate,
)

FIDELITY_MIN = 0.999


def _verify_routing(router_cls, name, ops, n_qubits, edges, max_swap_bound=None):
    router = router_cls(edges)
    res = router.route(ops, n_qubits)

    # 1. Structural checks
    assert res is not None, f"[{name}] route() returned None"
    assert hasattr(res, "ops") and hasattr(res, "initial") and hasattr(res, "final"), (
        f"[{name}] RoutingResult missing required fields"
    )

    # 2. Legality check: all 2Q gates must lie on edges of coupling graph
    legal = is_legal(res.ops, edges)
    assert legal, f"[{name}] Legality check failed on edges"

    # 3. Equivalence check: statevector fidelity with output permutation
    f = fidelity(ops, res.ops, n_qubits, res.final)
    assert f >= FIDELITY_MIN, f"[{name}] Fidelity gate failed: F = {f:.6f} < {FIDELITY_MIN}"

    # 4. SWAP count check
    counts = gate_counts(res.ops)
    swaps = counts.get("swap", 0)
    if max_swap_bound is not None:
        assert swaps <= max_swap_bound, f"[{name}] SWAP count {swaps} exceeded bound {max_swap_bound}"

    return swaps, f, circuit_depth(res.ops)


def test_router_interfaces():
    print("Testing router interface contracts ...")
    edges = line_edges(3)
    base = BaselineRouter(edges)
    imp = ImprovedRouter(edges)
    assert hasattr(base, "route"), "BaselineRouter missing .route() method"
    assert hasattr(imp, "route"), "ImprovedRouter missing .route() method"
    print("  PASS")


def test_baseline_router_benchmarks():
    print("Testing Baseline Router on canonical topologies ...")
    # GHZ on Line 4
    ops_ghz = capture(C.ghz, 4)
    swaps_ghz, f_ghz, _ = _verify_routing(BaselineRouter, "GHZ-4-Line", ops_ghz, 4, line_edges(4), max_swap_bound=2)

    # BV on Line 5 (4 data + 1 ancilla)
    ops_bv = capture(C.bv_circuit, 4, 0b1011)
    swaps_bv, f_bv, _ = _verify_routing(BaselineRouter, "BV-4-Line", ops_bv, 5, line_edges(5), max_swap_bound=3)

    # QFT on Line 5
    ops_qft = capture(C.qft, 5)
    swaps_qft, f_qft, _ = _verify_routing(BaselineRouter, "QFT-5-Line", ops_qft, 5, line_edges(5), max_swap_bound=12)

    assert f_ghz >= FIDELITY_MIN
    assert f_bv >= FIDELITY_MIN
    assert f_qft >= FIDELITY_MIN
    print(f"  GHZ-4: {swaps_ghz} SWAPs (F={f_ghz:.6f})")
    print(f"  BV-4:  {swaps_bv} SWAPs (F={f_bv:.6f})")
    print(f"  QFT-5: {swaps_qft} SWAPs (F={f_qft:.6f})")
    print("  PASS")


def test_improved_router_beats_or_matches_baseline():
    print("Testing Improved Router multi-seed hub optimization ...")
    # QFT on Line 5
    ops_qft = capture(C.qft, 5)
    swaps_base_qft, _, _ = _verify_routing(BaselineRouter, "Base-QFT-Line", ops_qft, 5, line_edges(5))
    swaps_imp_qft, f_imp_qft, _ = _verify_routing(ImprovedRouter, "Imp-QFT-Line", ops_qft, 5, line_edges(5))
    assert swaps_imp_qft <= swaps_base_qft, f"Improved {swaps_imp_qft} > Baseline {swaps_base_qft}"

    # QFT on Heavy-Hex 27
    hhex, _ = heavy_hex_edges()
    swaps_base_hh, _, _ = _verify_routing(BaselineRouter, "Base-QFT-HHex", ops_qft, 5, hhex)
    swaps_imp_hh, f_imp_hh, _ = _verify_routing(ImprovedRouter, "Imp-QFT-HHex", ops_qft, 5, hhex)
    assert swaps_imp_hh <= swaps_base_hh, f"Improved {swaps_imp_hh} > Baseline {swaps_base_hh}"

    print(f"  Line-5 QFT:     Baseline={swaps_base_qft}, Improved={swaps_imp_qft} SWAPs (F={f_imp_qft:.6f})")
    print(f"  Heavy-Hex QFT:  Baseline={swaps_base_hh}, Improved={swaps_imp_hh} SWAPs (F={f_imp_hh:.6f})")
    print("  PASS")


def test_permutation_inversion():
    print("Testing bijection and permutation inversion correctness ...")
    n = 4
    edges = line_edges(n)
    ops = capture(C.ghz, n)
    res = ImprovedRouter(edges).route(ops, n)

    # Initial and final mappings must contain valid unique physical qubits
    assert len(set(res.initial)) == n
    assert len(set(res.final)) == n

    # Analytical fidelity with identity vs correct permutation
    f_perm = fidelity(ops, res.ops, n, res.final)
    assert f_perm >= FIDELITY_MIN
    print(f"  Permutation fidelity verified: F={f_perm:.6f}")
    print("  PASS")


if __name__ == "__main__":
    t0 = time.time()
    test_router_interfaces()
    test_baseline_router_benchmarks()
    test_improved_router_beats_or_matches_baseline()
    test_permutation_inversion()
    print(f"\nAll Router tests passed in {time.time() - t0:.2f}s.")
