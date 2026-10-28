"""Unit tests for the stabilizer backend.

Run from the submission root:   python tests/test_stabilizer.py
(also works with pytest:        python -m pytest tests/test_stabilizer.py)

Every randomized test replays the same circuit on the exact NumPy reference
(tests/reference.py) and compares expectation values, measurement
probabilities, post-measurement states and sampling statistics.
"""

from __future__ import annotations

import itertools
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))

from backends.stabilizer import StabilizerSimulator  # noqa: E402
from circuits import bv_circuit, bv_expected_outcome, ghz, near_clifford  # noqa: E402
from reference import RefSim  # noqa: E402
from simulator import UnsupportedOperationError  # noqa: E402

TOL = 1e-9
CLIFFORD_1Q = ["H", "X", "Y", "Z", "S"]


def both(n: int):
    sim = StabilizerSimulator()
    sim.initialize(n)
    return sim, RefSim(n)


def random_circuit(sim, ref, n: int, depth: int, rng: random.Random, t_count: int = 0,
                   with_u: bool = False) -> None:
    """Random Clifford circuit with t_count T gates at random positions."""
    slots = rng.sample(range(depth), min(t_count, depth))
    for step in range(depth):
        if step in slots:
            q = rng.randrange(n)
            for s in (sim, ref):
                s.apply_1q_gate("T", q)
            continue
        kind = rng.random()
        if n >= 2 and kind < 0.35:
            a, b = rng.sample(range(n), 2)
            g = rng.choice(["CNOT", "CZ", "SWAP"])
            for s in (sim, ref):
                s.apply_2q_gate(g, a, b)
        elif with_u and kind < 0.5:
            q = rng.randrange(n)
            p = {k: rng.randrange(8) * math.pi / 4 for k in ("phi", "lam")}
            p["theta"] = rng.randrange(8) * math.pi / 4
            for s in (sim, ref):
                s.apply_1q_gate("U", q, **p)
        else:
            q = rng.randrange(n)
            g = rng.choice(CLIFFORD_1Q)
            for s in (sim, ref):
                s.apply_1q_gate(g, q)


def all_paulis(n: int):
    return ("".join(p) for p in itertools.product("IXYZ", repeat=n))


def random_paulis(n: int, k: int, rng: random.Random):
    return ["".join(rng.choice("IXYZ") for _ in range(n)) for _ in range(k)]


def check_expectations(sim, ref, n: int, rng: random.Random, label: str) -> None:
    paulis = all_paulis(n) if n <= 4 else random_paulis(n, 200, rng)
    for p in paulis:
        a, b = sim.expectation(p), ref.expectation(p)
        assert abs(a - b) < TOL, f"{label}: <{p}> stabilizer={a:.12f} reference={b:.12f}"


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

def test_single_gates_all_paulis():
    """Each gate on |0>, |+>, |+i>-type inputs, checked on every Pauli."""
    for prep in ([], ["H"], ["H", "S"], ["X"]):
        for g in ["H", "X", "Y", "Z", "S", "T"]:
            sim, ref = both(1)
            for p in prep + [g]:
                sim.apply_1q_gate(p, 0)
                ref.apply_1q_gate(p, 0)
            check_expectations(sim, ref, 1, random.Random(0), f"{prep}+{g}")
    for g in ["CNOT", "CZ", "SWAP"]:
        for prep in (["H", "S"], ["H"], ["X", "H"]):
            sim, ref = both(2)
            for q, p in enumerate(prep):
                sim.apply_1q_gate(p, q % 2)
                ref.apply_1q_gate(p, q % 2)
            sim.apply_2q_gate(g, 0, 1)
            ref.apply_2q_gate(g, 0, 1)
            check_expectations(sim, ref, 2, random.Random(0), f"{prep}+{g}")


def test_random_clifford_expectations():
    rng = random.Random(1)
    for trial in range(60):
        n = rng.randint(1, 7)
        sim, ref = both(n)
        random_circuit(sim, ref, n, 40, rng)
        assert sim.num_terms == 1
        check_expectations(sim, ref, n, rng, f"clifford trial {trial}")


def test_random_clifford_plus_t_expectations():
    rng = random.Random(2)
    for trial in range(60):
        n = rng.randint(1, 6)
        k = rng.randint(1, 8)
        sim, ref = both(n)
        random_circuit(sim, ref, n, 50, rng, t_count=k)
        assert sim.num_terms <= 2 ** k
        check_expectations(sim, ref, n, rng, f"clifford+{k}T trial {trial}")


def test_u_gates_reducing_to_clifford_t():
    rng = random.Random(3)
    for trial in range(40):
        n = rng.randint(1, 5)
        sim, ref = both(n)
        random_circuit(sim, ref, n, 30, rng, with_u=True)
        check_expectations(sim, ref, n, rng, f"U trial {trial}")


def test_cu_gates():
    rng = random.Random(4)
    tested = 0
    while tested < 60:
        # angles chosen so the CU decomposition stays in Clifford + T
        theta = rng.randrange(-4, 5) * math.pi / 2
        phi = rng.randrange(-4, 5) * math.pi / 4
        lam = phi + rng.randrange(-4, 5) * math.pi / 2
        n = rng.randint(2, 4)
        sim, ref = both(n)
        random_circuit(sim, ref, n, 15, rng, t_count=1)
        c, t = rng.sample(range(n), 2)
        sim.apply_2q_gate("CU", c, t, theta=theta, phi=phi, lam=lam)
        ref.apply_2q_gate("CU", c, t, theta=theta, phi=phi, lam=lam)
        check_expectations(sim, ref, n, rng, f"CU({theta},{phi},{lam})")
        tested += 1
    # named special cases
    for (th, ph, la) in [(math.pi, 0, math.pi), (0, 0, math.pi), (math.pi, math.pi / 2, math.pi / 2)]:
        sim, ref = both(2)
        for s in (sim, ref):
            s.apply_1q_gate("H", 0)
            s.apply_1q_gate("H", 1)
            s.apply_1q_gate("S", 1)
            s.apply_2q_gate("CU", 0, 1, theta=th, phi=ph, lam=la)
        check_expectations(sim, ref, 2, rng, f"CU named {(th, ph, la)}")


def test_unsupported_gates_raise():
    sim = StabilizerSimulator()
    sim.initialize(2)
    for kwargs in ({"theta": 0.3, "phi": 0.0, "lam": 0.0},
                   {"theta": 0.0, "phi": 0.0, "lam": math.pi / 8}):
        try:
            sim.apply_1q_gate("U", 0, **kwargs)
        except UnsupportedOperationError:
            pass
        else:
            raise AssertionError(f"U{kwargs} should raise UnsupportedOperationError")
    try:  # controlled-T needs pi/8 phases -> not Clifford + T
        sim.apply_2q_gate("CU", 0, 1, theta=0.0, phi=0.0, lam=math.pi / 4)
    except UnsupportedOperationError:
        pass
    else:
        raise AssertionError("CU(0,0,pi/4) should raise")
    # the state must be untouched after a rejected gate
    assert abs(sim.expectation("ZI") - 1) < TOL and abs(sim.expectation("IZ") - 1) < TOL
    for bad in (lambda: sim.apply_1q_gate("FOO", 0), lambda: sim.apply_2q_gate("CNOT", 0, 0),
                lambda: sim.apply_1q_gate("H", 5), lambda: sim.expectation("ZZZ")):
        try:
            bad()
        except ValueError:
            pass
        else:
            raise AssertionError("expected ValueError")


def test_measurement_matches_reference():
    """Force each outcome; compare its probability and the collapsed state."""
    rng = random.Random(5)
    for trial in range(80):
        n = rng.randint(1, 6)
        k = rng.choice([0, 0, 1, 2, 3, 5])
        sim, ref = both(n)
        random_circuit(sim, ref, n, 40, rng, t_count=k)
        for _ in range(rng.randint(1, n)):
            q = rng.randrange(n)
            p0 = ref.probs().reshape((2,) * n).take(0, axis=q).sum()
            b = 0 if p0 > 0.5 else 1
            if 1e-9 < p0 < 1 - 1e-9:
                b = rng.choice([0, 1])
            pb_ref = ref.project(q, b)
            pb_sim = sim.project(q, b)
            assert abs(pb_ref - pb_sim) < 1e-9, f"trial {trial}: P(q{q}={b}) {pb_sim} vs {pb_ref}"
            # keep evolving after the measurement, with more T gates
            random_circuit(sim, ref, n, 10, rng, t_count=rng.randint(0, 2))
        check_expectations(sim, ref, n, rng, f"post-measurement trial {trial}")


def _tvd(counts: dict, probs: np.ndarray, n: int, shots: int) -> float:
    emp = np.zeros(2 ** n)
    for bits, c in counts.items():
        emp[int(bits, 2)] += c / shots
    return 0.5 * float(np.abs(emp - probs).sum())


def test_sampling_distribution():
    """Sample frequencies vs exact probabilities (total variation distance)."""
    rng = random.Random(6)
    shots = 20000
    for trial in range(30):
        n = rng.randint(1, 6)
        k = 0 if trial < 15 else rng.randint(1, 5)  # affine path, then branching path
        sim, ref = both(n)
        sim.seed(trial)
        random_circuit(sim, ref, n, 40, rng, t_count=k)
        counts = sim.sample(shots)
        assert sum(counts.values()) == shots
        assert all(len(b) == n for b in counts)
        d = _tvd(counts, ref.probs(), n, shots)
        # TVD of an empirical distribution with <= 64 outcomes at 20k shots is ~0.03
        assert d < 0.05, f"trial {trial} (k={k}): TVD {d:.3f}"
        # sample() must not collapse the state
        check_expectations(sim, ref, n, rng, f"after sample trial {trial}")


def test_sampling_after_collapse_to_single_term():
    """T gates, then measurements until one term is left (its key can be
    nonzero), then sample: exercises the fast single-term sampler on a
    state that is not the frame state itself."""
    rng = random.Random(9)
    shots, checked = 20000, 0
    for trial in range(400):
        n = rng.randint(2, 5)
        sim, ref = both(n)
        sim.seed(trial)
        random_circuit(sim, ref, n, 30, rng, t_count=rng.randint(1, 4))
        for _ in range(3 * n):
            if sim.num_terms == 1:
                break
            q = rng.randrange(n)
            p0 = ref.probs().reshape((2,) * n).take(0, axis=q).sum()
            b = rng.choice([0, 1]) if 1e-9 < p0 < 1 - 1e-9 else (0 if p0 > 0.5 else 1)
            ref.project(q, b)
            sim.project(q, b)
            random_circuit(sim, ref, n, 8, rng)  # Cliffords only: stays one term
        if sim.num_terms != 1:
            continue
        d = _tvd(sim.sample(shots), ref.probs(), n, shots)
        assert d < 0.05, f"trial {trial}: TVD {d:.3f}"
        checked += 1
    assert checked >= 50, checked


def test_measure_statistics():
    sim = StabilizerSimulator()
    ones = 0
    for i in range(2000):
        sim.initialize(1)
        sim.apply_1q_gate("H", 0)
        sim.apply_1q_gate("T", 0)
        sim.apply_1q_gate("H", 0)  # P(1) = sin^2(pi/8) = 0.1464
        ones += sim.measure(0)
    assert abs(ones / 2000 - math.sin(math.pi / 8) ** 2) < 0.03


def test_ghz_and_bv_large():
    sim = StabilizerSimulator()
    for n in (20, 100, 500):
        sim.initialize(n)
        ghz(sim, n)
        counts = sim.sample(1000)
        assert set(counts) <= {"0" * n, "1" * n} and len(counts) == 2, n
        assert abs(sim.expectation("Z" * n) - (1 if n % 2 == 0 else 0)) < TOL
        first = sim.measure(0)
        assert all(sim.measure(q) == first for q in range(n))
    rng = random.Random(7)
    for n in (8, 40, 300):
        s = rng.getrandbits(n) | 1
        sim.initialize(n + 1)
        bv_circuit(sim, n, s)
        counts = sim.sample(50)
        assert len(counts) == 2  # ancilla is |->, data register is exactly s
        assert all(b[:n] == bv_expected_outcome(n, s) for b in counts)


def test_near_clifford_benchmark_circuit():
    """benchmark.py's near_clifford circuit vs the reference for small n."""
    for n in (4, 6, 8):
        for k in (0, 2, 5):
            sim, ref = both(n)
            near_clifford(sim, n, np.random.default_rng(100 + n + k), k)
            near_clifford(ref, n, np.random.default_rng(100 + n + k), k)
            check_expectations(sim, ref, n, random.Random(n), f"near_clifford n={n} k={k}")


def test_spec_coverage_up_to_20():
    """GHZ, QFT and near-Clifford (assigned class) for n = 4..20. The stabilizer
    has no amplitudes, so GHZ and near-Clifford are checked by exact outcome
    probabilities (forced measurement) and Pauli expectations against the
    exact reference; QFT must raise UnsupportedOperationError."""
    from circuits import qft
    for n in (4, 8, 12, 16, 20):
        sim, ref = both(n)
        ghz(sim, n)
        ghz(ref, n)
        counts = sim.sample(2000)
        assert set(counts) == {"0" * n, "1" * n}, n
        for p in ("Z" * n, "X" * n, "ZZ" + "I" * (n - 2)):
            assert abs(sim.expectation(p) - ref.expectation(p)) < TOL, (n, p)
        sim = StabilizerSimulator()
        sim.initialize(n)
        try:
            qft(sim, n)
        except UnsupportedOperationError:
            pass
        else:
            raise AssertionError(f"QFT n={n} should raise UnsupportedOperationError")
        k = max(1, n // 4)
        sim, ref = both(n)
        near_clifford(sim, n, np.random.default_rng(300 + n), k)
        near_clifford(ref, n, np.random.default_rng(300 + n), k)
        probs = ref.probs()
        for bits in list(sim.sample(200))[:8]:
            s2 = StabilizerSimulator()
            s2.initialize(n)
            near_clifford(s2, n, np.random.default_rng(300 + n), k)
            p = 1.0
            for q, ch in enumerate(bits):
                p *= s2.project(q, int(ch))
            assert abs(p - probs[int(bits, 2)]) < 1e-9, (n, bits, p, probs[int(bits, 2)])
        check_expectations(sim, ref, n, random.Random(n), f"near_clifford n={n}")


def test_scaling_smoke():
    """Large Clifford circuit and k = 12 T gates run quickly."""
    sim = StabilizerSimulator()
    t0 = time.perf_counter()
    sim.initialize(1000)
    rng = random.Random(8)
    for _ in range(20000):
        if rng.random() < 0.3:
            a, b = rng.sample(range(1000), 2)
            sim.apply_2q_gate("CNOT", a, b)
        else:
            sim.apply_1q_gate(rng.choice(CLIFFORD_1Q), rng.randrange(1000))
    sim.measure(0)
    sim.sample(10)
    t_cliff = time.perf_counter() - t0
    sim.initialize(40)
    near_clifford(sim, 40, np.random.default_rng(1), 12)
    assert 1 <= sim.num_terms <= 2 ** 12
    sim.sample(100)
    assert t_cliff < 30, t_cliff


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
