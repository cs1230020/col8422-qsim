"""Unit tests for the Matrix Product State (MPS) backend (Member C).

Run from the submission root:   python tests/test_mps.py
(also works with pytest:        python -m pytest tests/test_mps.py)

Tests MPS representations against exact NumPy reference (tests/reference.py),
covering GHZ, QFT, 1D QAOA, Pauli expectation values, and sampling.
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

from backends.mps import MPSSimulator  # noqa: E402
from circuits import (bv_circuit, bv_expected_outcome, ghz, ghz_statevector,  # noqa: E402
                      qaoa_1d, qft, qft_statevector)
from reference import RefSim  # noqa: E402
from simulator import UnsupportedOperationError  # noqa: E402

TOL = 1e-7
GATES_1Q = ["H", "X", "Y", "Z", "S", "T"]


def both(n: int, chi_max: int = 64):
    sim = MPSSimulator(chi_max=chi_max)
    sim.initialize(n)
    return sim, RefSim(n)


def test_ghz():
    print("Testing MPS on GHZ circuits across n = 4, 8, 12, 16 ...")
    for n in (4, 8, 12, 16):
        sim = MPSSimulator()
        sim.initialize(n)
        ghz(sim, n)
        ref = ghz_statevector(n)
        sv = sim.statevector
        fid = abs(np.vdot(ref, sv)) ** 2
        assert abs(fid - 1.0) < TOL, f"GHZ failed at n={n}: fid={fid}"
    print("  PASS")


def test_qft():
    print("Testing MPS on QFT circuits across n = 4, 8, 12 ...")
    for n in (4, 8, 12):
        sim = MPSSimulator()
        sim.initialize(n)
        qft(sim, n)
        ref = qft_statevector(n)
        sv = sim.statevector
        fid = abs(np.vdot(ref, sv)) ** 2
        assert abs(fid - 1.0) < TOL, f"QFT failed at n={n}: fid={fid}"
    print("  PASS")


def test_qaoa_1d():
    print("Testing MPS on 1D QAOA circuits against RefSim ...")
    rng = np.random.default_rng(42)
    for p in (1, 2):
        for n in (4, 6, 8):
            gammas = list(rng.uniform(0, math.pi, p))
            betas = list(rng.uniform(0, math.pi / 2, p))

            sim, ref = both(n, chi_max=64)
            qaoa_1d(sim, n, p, gammas, betas)

            # Replay QAOA on RefSim
            for i in range(n):
                ref.apply_1q_gate("H", i)
            for layer in range(p):
                gamma = gammas[layer]
                beta = betas[layer]
                for i in range(n - 1):
                    ref.apply_2q_gate("CNOT", i, i + 1)
                    ref.apply_1q_gate("U", i + 1, theta=2 * gamma, phi=0.0, lam=0.0)
                    ref.apply_2q_gate("CNOT", i, i + 1)
                for i in range(n):
                    ref.apply_1q_gate("U", i, theta=2 * beta, phi=-math.pi / 2, lam=math.pi / 2)

            sv_sim = sim.statevector
            sv_ref = ref.psi.reshape(-1)
            fid = abs(np.vdot(sv_ref, sv_sim)) ** 2
            assert abs(fid - 1.0) < 1e-4, f"QAOA mismatch n={n}, p={p}: fid={fid}"
    print("  PASS")


def test_expectation():
    print("Testing MPS Pauli expectation values ...")
    n = 4
    sim, ref = both(n)
    for q in range(n):
        sim.apply_1q_gate("H", q)
        ref.apply_1q_gate("H", q)

    paulis = ["IIII", "ZZZZ", "XXXX", "YYYY", "ZIXY", "XIZI"]
    for p in paulis:
        exp_sim = sim.expectation(p)
        exp_ref = ref.expectation(p)
        assert abs(exp_sim - exp_ref) < 1e-6, f"Expectation mismatch for {p}: {exp_sim} vs {exp_ref}"
    print("  PASS")


def test_measurement_and_sample():
    print("Testing MPS measurement and sampling ...")
    sim = MPSSimulator()
    sim.initialize(2)
    sim.apply_1q_gate("H", 0)
    sim.apply_2q_gate("CNOT", 0, 1)

    counts = sim.sample(100)
    assert set(counts.keys()).issubset({"00", "11"}), f"Invalid counts: {counts}"

    b0 = sim.measure(0)
    b1 = sim.measure(1)
    assert b0 == b1, f"Collapsed state violated correlation: {b0} vs {b1}"
    print("  PASS")


if __name__ == "__main__":
    t0 = time.time()
    test_ghz()
    test_qft()
    test_qaoa_1d()
    test_expectation()
    test_measurement_and_sample()
    print(f"\nAll MPS tests passed in {time.time() - t0:.2f}s.")
