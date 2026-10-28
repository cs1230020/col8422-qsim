"""Unit tests for the statevector backend (Member A).

Run from the submission root:   python tests/test_statevector.py
(also works with pytest:        python -m pytest tests/test_statevector.py)

Randomized circuits are replayed on the exact NumPy reference
(tests/reference.py), comparing amplitude by amplitude and fidelity.
"""

from __future__ import annotations

import math
import random
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))

from backends.statevector import StatevectorSimulator  # noqa: E402
from circuits import (bv_circuit, bv_expected_outcome, ghz, ghz_statevector,  # noqa: E402
                      qft, qft_statevector, random_universal)
from reference import RefSim  # noqa: E402
import _checks  # noqa: E402
from simulator import UnsupportedOperationError  # noqa: E402

TOL = 1e-9
GATES_1Q = ["H", "X", "Y", "Z", "S", "T"]


def both(n: int):
    sim = StatevectorSimulator()
    sim.initialize(n)
    return sim, RefSim(n)


def rand_angles(rng: random.Random) -> dict:
    return {
        "theta": rng.uniform(0, 2 * math.pi),
        "phi": rng.uniform(0, 2 * math.pi),
        "lam": rng.uniform(0, 2 * math.pi),
    }


def test_ghz():
    print("Testing GHZ statevectors across n = 4, 8, 12, 16 ...")
    for n in (4, 8, 12, 16):
        sim = StatevectorSimulator()
        sim.initialize(n)
        ghz(sim, n)
        ref = ghz_statevector(n)
        sv = sim.statevector
        fid = abs(np.vdot(ref, sv)) ** 2
        assert abs(fid - 1.0) < TOL, f"GHZ failed at n={n}: fid={fid}"
    print("  PASS")


def test_qft():
    print("Testing QFT statevectors across n = 4, 8, 12 ...")
    for n in (4, 8, 12):
        sim = StatevectorSimulator()
        sim.initialize(n)
        qft(sim, n)
        ref = qft_statevector(n)
        sv = sim.statevector
        fid = abs(np.vdot(ref, sv)) ** 2
        assert abs(fid - 1.0) < TOL, f"QFT failed at n={n}: fid={fid}"
    print("  PASS")


def test_random_circuits():
    print("Testing random universal circuits against RefSim ...")
    rng = random.Random(42)
    for trial in range(15):
        n = rng.randint(2, 6)
        depth = rng.randint(5, 15)
        sim, ref = both(n)

        for _ in range(depth):
            r = rng.random()
            if r < 0.4 and n >= 2:
                c, t = rng.sample(range(n), 2)
                gate = rng.choice(["CNOT", "CZ", "SWAP", "CU"])
                if gate == "CU":
                    p = rand_angles(rng)
                    sim.apply_2q_gate("CU", c, t, **p)
                    ref.apply_2q_gate("CU", c, t, **p)
                else:
                    sim.apply_2q_gate(gate, c, t)
                    ref.apply_2q_gate(gate, c, t)
            elif r < 0.8:
                q = rng.randrange(n)
                gate = rng.choice(GATES_1Q)
                sim.apply_1q_gate(gate, q)
                ref.apply_1q_gate(gate, q)
            else:
                q = rng.randrange(n)
                p = rand_angles(rng)
                sim.apply_1q_gate("U", q, **p)
                ref.apply_1q_gate("U", q, **p)

        sv_sim = sim.statevector
        sv_ref = ref.psi.reshape(-1)
        diff = np.max(np.abs(sv_sim - sv_ref))
        assert diff < 1e-8, f"Mismatch on trial {trial}: max diff = {diff}"
    print("  PASS")


def test_expectation():
    print("Testing Pauli expectation values ...")
    rng = random.Random(123)
    n = 4
    sim, ref = both(n)
    for q in range(n):
        sim.apply_1q_gate("H", q)
        ref.apply_1q_gate("H", q)

    paulis = ["IIII", "ZZZZ", "XXXX", "YYYY", "ZIXY", "XIZI"]
    for p in paulis:
        exp_sim = sim.expectation(p)
        exp_ref = ref.expectation(p)
        assert abs(exp_sim - exp_ref) < 1e-8, f"Expectation mismatch for {p}: {exp_sim} vs {exp_ref}"
    print("  PASS")


def test_measurement_and_sample():
    print("Testing measurement and sampling ...")
    sim = StatevectorSimulator()
    sim.initialize(2)
    # Bell state (|00> + |11>) / sqrt(2)
    sim.apply_1q_gate("H", 0)
    sim.apply_2q_gate("CNOT", 0, 1)

    # Sample test
    counts = sim.sample(1000)
    assert set(counts.keys()).issubset({"00", "11"}), f"Invalid counts: {counts}"
    assert 400 < counts.get("00", 0) < 600

    # Measure test
    b0 = sim.measure(0)
    b1 = sim.measure(1)
    assert b0 == b1, f"Collapsed state violated Bell correlation: {b0} vs {b1}"
    print("  PASS")


def test_error_handling():
    print("Testing error handling (ValueError per the interface) ...")
    _checks.check_errors(_make)
    print("  PASS")


def _make(n: int) -> StatevectorSimulator:
    sim = StatevectorSimulator()
    sim.initialize(n)
    return sim


def test_reference_random_circuits():
    print("Testing random all-to-all circuits amplitude by amplitude ...")
    _checks.check_random_circuits(_make, trials=80)
    print("  PASS")


def test_bit_order():
    print("Testing qubit/bit ordering (statevector and sample) ...")
    _checks.check_bit_order(_make)
    print("  PASS")


def test_measure_collapse():
    print("Testing measure() collapse against the reference ...")
    _checks.check_measure_collapse(_make)
    _checks.check_measure_statistics(_make)
    print("  PASS")


def _random_universal(sim, n):
    if sim is not None:
        from circuits import random_universal
        random_universal(sim, n, np.random.default_rng(1000 + n), depth_factor=1)
    return n


def test_spec_coverage_up_to_20():
    print("Testing GHZ, QFT and random universal circuits up to n = 20 vs exact references ...")
    _checks.check_ghz_qft_up_to_20(_make)
    _checks.check_assigned_up_to_20(_make, _random_universal)
    print("  PASS")


def test_sampling_distribution():
    print("Testing sample() distribution against exact probabilities ...")
    _checks.check_bell_counts(_make)
    _checks.check_sampling_distribution(_make)
    print("  PASS")


if __name__ == "__main__":
    t0 = time.time()
    test_ghz()
    test_qft()
    test_random_circuits()
    test_expectation()
    test_measurement_and_sample()
    test_error_handling()
    test_reference_random_circuits()
    test_bit_order()
    test_measure_collapse()
    test_sampling_distribution()
    test_spec_coverage_up_to_20()
    print(f"\nAll Statevector tests passed in {time.time() - t0:.2f}s.")
