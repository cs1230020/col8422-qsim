"""Tests for the integration layer (integration.py).

Run from the submission root:   python tests/test_integration.py
"""

from __future__ import annotations

import math
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import integration as I  # noqa: E402


def test_recommendations():
    assert I.recommend(I.named_circuit("ghz", 50))[0] == "stabilizer"
    assert I.recommend(I.named_circuit("bv", 40))[0] == "stabilizer"
    nc = I.named_circuit("near_clifford", 16)
    assert I.profile(nc).t_count == 4 and I.recommend(nc)[0] == "stabilizer"
    assert I.recommend(I.named_circuit("qaoa_1d", 40))[0] == "mps"
    assert I.recommend(I.named_circuit("qft", 12))[0] == "statevector"
    assert I.recommend(I.named_circuit("random_universal", 40))[0] == "dd"


def test_t_cost_matches_stabilizer_backend():
    # U/CU whose angles reduce to Clifford + T are accepted by the stabilizer
    # backend exactly when t_cost() is not None.
    from backends.stabilizer import StabilizerSimulator
    from simulator import UnsupportedOperationError
    angles = [k * math.pi / 8 for k in range(-8, 9)]
    for th in angles[::2]:
        for ph in angles[::3]:
            for la in angles[::3]:
                for gate, qs in (("U", (0,)), ("CU", (0, 1))):
                    op = (gate, qs, {"theta": th, "phi": ph, "lam": la})
                    sim = StabilizerSimulator()
                    sim.initialize(2)
                    try:
                        if gate == "U":
                            sim.apply_1q_gate("U", 0, theta=th, phi=ph, lam=la)
                        else:
                            sim.apply_2q_gate("CU", 0, 1, theta=th, phi=ph, lam=la)
                        ok = True
                    except UnsupportedOperationError:
                        ok = False
                    assert ok == (I.t_cost(op) is not None), (op, ok)


def test_unsupported_is_reported_not_replaced():
    c = I.named_circuit("qft", 6)
    r = I.run(c, "stabilizer", shots=10)
    assert r.status == "unsupported" and r.backend == "stabilizer" and r.counts is None
    r = I.run(c, "auto", shots=10)
    assert r.status == "ok" and r.chosen_by.startswith("auto:")


def test_all_backends_agree():
    for name in ("ghz", "bv", "qft", "qaoa_1d", "near_clifford"):
        c = I.named_circuit(name, 8)
        for r in I.compare(c):
            assert r.status in ("ok", "unsupported"), (name, r)
            if r.status == "ok" and r.backend != "statevector":
                val = float(r.message.split("=")[-1])
                if "fidelity" in r.message:
                    assert val > 1 - 1e-9, (name, r)
                else:
                    assert val < 1e-9, (name, r)


def test_check_part2():
    res = I.check_part2()
    assert res == 0, f"check_part2 returned non-zero exit code: {res}"


TESTS = [v for k, v in sorted(globals().items()) if k.startswith("test_")]

if __name__ == "__main__":
    failed = 0
    for t in TESTS:
        t0 = time.perf_counter()
        try:
            t()
            print(f"PASS  {t.__name__}  ({time.perf_counter() - t0:.2f}s)")
        except Exception as exc:  # noqa: BLE001
            failed += 1
            print(f"FAIL  {t.__name__}: {type(exc).__name__}: {exc}")
    print(f"\n{len(TESTS) - failed}/{len(TESTS)} tests passed")
    sys.exit(1 if failed else 0)
