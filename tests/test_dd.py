"""Unit tests for the decision-diagram backend.

Run from the submission root:   python tests/test_dd.py
(also works with pytest:        python -m pytest tests/test_dd.py)

Randomized circuits are replayed on the exact NumPy reference
(tests/reference.py). Because the DD tracks the global phase exactly, full
statevectors are compared amplitude by amplitude, not just by fidelity.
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

from backends.dd import DDSimulator  # noqa: E402
from circuits import (bv_circuit, bv_expected_outcome, ghz, qaoa_1d, qft,  # noqa: E402
                      random_universal)
from reference import RefSim  # noqa: E402
import _checks  # noqa: E402

TOL = 1e-9
GATES_1Q = ["H", "X", "Y", "Z", "S", "T"]


def both(n: int, gc: int | None = None):
    sim = DDSimulator()
    sim.initialize(n)
    if gc is not None:
        sim.set_gc_threshold(gc)
    return sim, RefSim(n)


def rand_angles(rng: random.Random) -> dict:
    return {"theta": rng.uniform(0, 2 * math.pi), "phi": rng.uniform(0, 2 * math.pi),
            "lam": rng.uniform(0, 2 * math.pi)}


def random_circuit(sims, n: int, depth: int, rng: random.Random) -> None:
    for _ in range(depth):
        r = rng.random()
        if n >= 2 and r < 0.4:
            a, b = rng.sample(range(n), 2)
            g = rng.choice(["CNOT", "CZ", "SWAP", "CU"])
            p = rand_angles(rng) if g == "CU" else {}
            for s in sims:
                s.apply_2q_gate(g, a, b, **p)
        elif r < 0.6:
            q, p = rng.randrange(n), rand_angles(rng)
            for s in sims:
                s.apply_1q_gate("U", q, **p)
        else:
            q, g = rng.randrange(n), rng.choice(GATES_1Q)
            for s in sims:
                s.apply_1q_gate(g, q)


def assert_same_state(sim, ref, label: str) -> None:
    a, b = sim.statevector, ref.psi.reshape(-1)
    err = float(np.max(np.abs(a - b)))
    assert err < 1e-9, f"{label}: max amplitude error {err:.2e}"


# ---------------------------------------------------------------------------

def test_basis_states_and_bit_order():
    """X on qubit q must set bit (n-1-q) of the index: qubit 0 is the MSB."""
    for n in (1, 3, 5):
        for q in range(n):
            sim, ref = both(n)
            sim.apply_1q_gate("X", q)
            ref.apply_1q_gate("X", q)
            assert_same_state(sim, ref, f"X on q{q}")
            assert sim.sample(5) == {"".join("1" if i == q else "0" for i in range(n)): 5}


def test_random_circuits_full_statevector():
    rng = random.Random(1)
    for trial in range(120):
        n = rng.randint(1, 8)
        sim, ref = both(n)
        random_circuit((sim, ref), n, 60, rng)
        assert_same_state(sim, ref, f"trial {trial} (n={n})")


def test_garbage_collection_under_pressure():
    """GC after almost every gate must not change the state."""
    rng = random.Random(2)
    for trial in range(30):
        n = rng.randint(3, 8)
        sim, ref = both(n, gc=8)
        random_circuit((sim, ref), n, 80, rng)
        assert_same_state(sim, ref, f"gc trial {trial}")
        q = rng.randrange(n)
        assert abs(sim.expectation("Z" * n) - ref.expectation("Z" * n)) < TOL


def test_qft_on_random_basis_inputs():
    """QFT|j> with j != 0 is not symmetric, so it checks ordering and phases."""
    rng = random.Random(3)
    for n in range(1, 11):
        j = rng.randrange(2 ** n)
        sim, ref = both(n)
        for q in range(n):
            if (j >> (n - 1 - q)) & 1:
                sim.apply_1q_gate("X", q)
                ref.apply_1q_gate("X", q)
        qft(sim, n)
        qft(ref, n)
        assert_same_state(sim, ref, f"QFT n={n} j={j}")


def test_expectations():
    rng = random.Random(4)
    for trial in range(60):
        n = rng.randint(1, 7)
        sim, ref = both(n)
        random_circuit((sim, ref), n, 40, rng)
        for _ in range(30):
            p = "".join(rng.choice("IXYZ") for _ in range(n))
            a, b = sim.expectation(p), ref.expectation(p)
            assert abs(a - b) < TOL, f"trial {trial}: <{p}> dd={a} ref={b}"


def test_measurement_matches_reference():
    rng = random.Random(5)
    for trial in range(80):
        n = rng.randint(1, 7)
        sim, ref = both(n)
        random_circuit((sim, ref), n, 40, rng)
        for _ in range(rng.randint(1, n)):
            q = rng.randrange(n)
            p0 = ref.probs().reshape((2,) * n).take(0, axis=q).sum()
            b = rng.choice([0, 1]) if 1e-9 < p0 < 1 - 1e-9 else (0 if p0 > 0.5 else 1)
            pr, ps = ref.project(q, b), sim.project(q, b)
            assert abs(pr - ps) < 1e-9, f"trial {trial}: P(q{q}={b}) dd={ps} ref={pr}"
            assert_same_state(sim, ref, f"post-measure trial {trial}")
            random_circuit((sim, ref), n, 10, rng)
        assert_same_state(sim, ref, f"end trial {trial}")


def test_measure_statistics():
    sim = DDSimulator()
    ones = 0
    for _ in range(3000):
        sim.initialize(2)
        sim.apply_1q_gate("U", 1, theta=2 * math.pi / 3, phi=0.3, lam=1.1)  # P(1) = 3/4
        ones += sim.measure(1)
    assert abs(ones / 3000 - 0.75) < 0.03


def test_sampling_distribution():
    rng = random.Random(6)
    shots = 20000
    for trial in range(30):
        n = rng.randint(1, 6)
        sim, ref = both(n)
        sim.seed(trial)
        random_circuit((sim, ref), n, 40, rng)
        counts = sim.sample(shots)
        assert sum(counts.values()) == shots and all(len(b) == n for b in counts)
        emp = np.zeros(2 ** n)
        for bits, c in counts.items():
            emp[int(bits, 2)] += c / shots
        tvd = 0.5 * float(np.abs(emp - ref.probs()).sum())
        assert tvd < 0.05, f"trial {trial}: TVD {tvd:.3f}"
        assert_same_state(sim, ref, f"sample must not collapse, trial {trial}")


def test_benchmark_circuits_vs_reference():
    for n in (4, 7, 10):
        rng_seed = 10 + n
        sim, ref = both(n)
        random_universal(sim, n, np.random.default_rng(rng_seed), depth_factor=2)
        random_universal(ref, n, np.random.default_rng(rng_seed), depth_factor=2)
        assert_same_state(sim, ref, f"random_universal n={n}")
        sim, ref = both(n)
        qaoa_1d(sim, n, 3, [0.3, 1.1, 2.0], [0.7, 0.2, 1.3])
        qaoa_1d(ref, n, 3, [0.3, 1.1, 2.0], [0.7, 0.2, 1.3])
        assert_same_state(sim, ref, f"qaoa n={n}")


def test_bv_stays_linear_and_correct():
    """BV keeps a product state: exactly one node per level, n + 1 levels."""
    rng = random.Random(7)
    sim = DDSimulator()
    for n in (8, 40, 200):
        s = rng.getrandbits(n) | 1
        sim.initialize(n + 1)
        bv_circuit(sim, n, s)
        assert sim.num_nodes == n + 1, (n, sim.num_nodes)
        counts = sim.sample(100)
        assert all(b[:n] == bv_expected_outcome(n, s) for b in counts)
        assert abs(sim.expectation("I" * n + "X") + 1) < TOL  # ancilla is |->


def test_ghz_large():
    sim = DDSimulator()
    for n in (30, 100):
        sim.initialize(n)
        ghz(sim, n)
        assert sim.num_nodes == 2 * n - 1
        counts = sim.sample(1000)
        assert set(counts) == {"0" * n, "1" * n}
        assert abs(sim.expectation("X" * n) - 1) < TOL
        first = sim.measure(n // 2)
        assert all(sim.measure(q) == first for q in range(n))


def test_canonical_sharing():
    """Equal sub-states must be one node: after measuring every qubit of
    |+>^n the state is a basis state, which needs exactly n nodes."""
    rng = random.Random(8)
    sim = DDSimulator()
    for n in (3, 10, 50):
        sim.initialize(n)
        for q in range(n):
            sim.apply_1q_gate("H", q)
        assert sim.num_nodes == n
        for q in rng.sample(range(n), n):
            sim.measure(q)
        assert sim.num_nodes == n, (n, sim.num_nodes)
        for q in range(n):  # X on every qubit: still one node per level
            sim.apply_1q_gate("X", q)
        assert sim.num_nodes == n


def _make(n):
    sim = DDSimulator()
    sim.initialize(n)
    return sim


def _bv(sim, n):
    if sim is not None:
        secret = int(np.random.default_rng(900 + n).integers(1, 2 ** n))
        bv_circuit(sim, n, secret)
    return n + 1


def test_spec_coverage_up_to_20():
    """GHZ, QFT and Bernstein-Vazirani (assigned class) up to n = 20 vs exact references."""
    _checks.check_ghz_qft_up_to_20(_make)
    _checks.check_assigned_up_to_20(_make, _bv)


def test_errors():
    sim = DDSimulator()
    sim.initialize(3)
    for bad in (lambda: sim.apply_1q_gate("FOO", 0), lambda: sim.apply_2q_gate("CNOT", 1, 1),
                lambda: sim.apply_1q_gate("H", 3), lambda: sim.expectation("ZZ"),
                lambda: sim.apply_1q_gate("U", 0, theta=1.0)):
        try:
            bad()
        except ValueError:
            pass
        else:
            raise AssertionError("expected ValueError")
    sim.initialize(12)
    sim.set_max_nodes(200)
    try:
        random_universal(sim, 12, np.random.default_rng(0), depth_factor=1)
    except MemoryError:
        pass
    else:
        raise AssertionError("node limit should raise MemoryError")


def test_speed_smoke():
    t0 = time.perf_counter()
    sim = DDSimulator()
    sim.initialize(41)
    bv_circuit(sim, 40, (1 << 40) - 1)
    sim.initialize(20)
    qft(sim, 20)
    assert time.perf_counter() - t0 < 10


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
