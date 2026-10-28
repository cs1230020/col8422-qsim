"""Reference-based checks shared by the statevector and MPS unit tests.

Each check takes `make(n)`, which returns an initialised simulator, replays
random circuits on the exact NumPy reference (tests/reference.py) and
compares amplitude by amplitude, plus sampling and measurement statistics.
"""

from __future__ import annotations

import math
import random

import numpy as np

from reference import RefSim

GATES_1Q = ["H", "X", "Y", "Z", "S", "T"]


def rand_angles(rng: random.Random) -> dict:
    return {"theta": rng.uniform(0, 2 * math.pi), "phi": rng.uniform(0, 2 * math.pi),
            "lam": rng.uniform(0, 2 * math.pi)}


def random_circuit(sims, n: int, depth: int, rng: random.Random, nearest: bool = False) -> None:
    """Random circuit over the full gate set; 2q gates on arbitrary pairs
    (exercises the MPS SWAP routing) or nearest neighbours only."""
    for _ in range(depth):
        r = rng.random()
        if n >= 2 and r < 0.4:
            if nearest:
                a = rng.randrange(n - 1)
                a, b = (a, a + 1) if rng.random() < 0.5 else (a + 1, a)
            else:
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


def max_err(sim, ref) -> float:
    return float(np.max(np.abs(np.asarray(sim.statevector) - ref.psi.reshape(-1))))


def check_random_circuits(make, trials: int = 80, nearest: bool = False, tol: float = 1e-8) -> None:
    rng = random.Random(101 if nearest else 100)
    for trial in range(trials):
        n = rng.randint(2, 8)
        sim, ref = make(n), RefSim(n)
        random_circuit((sim, ref), n, 60, rng, nearest=nearest)
        e = max_err(sim, ref)
        assert e < tol, f"trial {trial} (n={n}): max amplitude error {e:.2e}"


def check_bit_order(make) -> None:
    for n in (1, 3, 5):
        for q in range(n):
            sim, ref = make(n), RefSim(n)
            sim.apply_1q_gate("X", q)
            ref.apply_1q_gate("X", q)
            assert max_err(sim, ref) < 1e-12, f"X on qubit {q} of {n}"
            want = "".join("1" if i == q else "0" for i in range(n))
            assert sim.sample(5) == {want: 5}, f"sample after X on qubit {q}"


def check_measure_collapse(make, trials: int = 50) -> None:
    """After measure(q) -> b the state must equal the reference projected on b."""
    rng = random.Random(102)
    for trial in range(trials):
        n = rng.randint(1, 7)
        sim, ref = make(n), RefSim(n)
        random_circuit((sim, ref), n, 40, rng)
        for _ in range(rng.randint(1, n)):
            q = rng.randrange(n)
            b = sim.measure(q)
            p0 = ref.probs().reshape((2,) * n).take(0, axis=q).sum()
            pb = p0 if b == 0 else 1 - p0
            assert pb > 1e-9, f"trial {trial}: outcome {b} has probability {pb:.1e}"
            ref.project(q, b)
            assert max_err(sim, ref) < 1e-8, f"trial {trial}: post-measurement state differs"
            random_circuit((sim, ref), n, 10, rng)


def check_sampling_distribution(make, trials: int = 20, shots: int = 20000) -> None:
    """Empirical frequencies vs exact probabilities (total variation distance),
    and sample() must not change the state."""
    rng = random.Random(103)
    for trial in range(trials):
        n = rng.randint(1, 6)
        sim, ref = make(n), RefSim(n)
        random_circuit((sim, ref), n, 40, rng)
        counts = sim.sample(shots)
        assert sum(counts.values()) == shots
        emp = np.zeros(2 ** n)
        for bits, c in counts.items():
            emp[int(bits, 2)] += c / shots
        tvd = 0.5 * float(np.abs(emp - ref.probs()).sum())
        assert tvd < 0.05, (f"trial {trial} (n={n}): TVD {tvd:.3f} with {len(counts)} distinct "
                            f"outcomes in {shots} shots")
        assert max_err(sim, ref) < 1e-8, f"trial {trial}: sample() changed the state"


def check_bell_counts(make) -> None:
    sim = make(2)
    sim.apply_1q_gate("H", 0)
    sim.apply_2q_gate("CNOT", 0, 1)
    c = sim.sample(2000)
    assert set(c) <= {"00", "11"}, c
    assert 800 < c.get("00", 0) < 1200 and 800 < c.get("11", 0) < 1200, f"Bell counts {c}"


def check_measure_statistics(make, N: int = 3000) -> None:
    ones = 0
    for _ in range(N):
        sim = make(2)
        sim.apply_1q_gate("U", 1, theta=2 * math.pi / 3, phi=0.3, lam=1.1)  # P(1) = 3/4
        ones += sim.measure(1)
    assert abs(ones / N - 0.75) < 0.03, f"P(1) = {ones / N:.3f}, expected 0.75"


def check_errors(make) -> None:
    sim = make(3)
    cases = {
        "unknown gate": lambda: sim.apply_1q_gate("FOO", 0),
        "unknown 2q gate": lambda: sim.apply_2q_gate("FOO", 0, 1),
        "ctrl == tgt": lambda: sim.apply_2q_gate("CNOT", 1, 1),
        "qubit out of range": lambda: sim.apply_1q_gate("H", 3),
        "bad Pauli length": lambda: sim.expectation("ZZ"),
        "missing U params": lambda: sim.apply_1q_gate("U", 0, theta=1.0),
    }
    for name, fn in cases.items():
        try:
            fn()
        except ValueError:
            continue
        raise AssertionError(f"{name}: expected ValueError (interface contract)")


# ---------------------------------------------------------------------------
# Spec coverage (spec §8.1): GHZ, QFT and the assigned circuit class up to
# n = 20, each checked against an exact reference.
# ---------------------------------------------------------------------------

SPEC_SIZES = (4, 8, 12, 16, 20)


def fidelity(a, b) -> float:
    a, b = np.asarray(a).reshape(-1), np.asarray(b).reshape(-1)
    return float(abs(np.vdot(a, b)) ** 2 / (np.vdot(a, a).real * np.vdot(b, b).real))


def check_ghz_qft_up_to_20(make, tol: float = 1e-9) -> None:
    """Fidelity with the analytic GHZ and QFT|0> states from circuits.py."""
    from circuits import ghz, ghz_statevector, qft, qft_statevector
    for n in SPEC_SIZES:
        sim = make(n)
        ghz(sim, n)
        f = fidelity(sim.statevector, ghz_statevector(n))
        assert f > 1 - tol, f"GHZ n={n}: fidelity {f}"
        sim = make(n)
        qft(sim, n)
        f = fidelity(sim.statevector, qft_statevector(n, 0))
        assert f > 1 - tol, f"QFT n={n}: fidelity {f}"


def check_assigned_up_to_20(make, build, tol: float = 1e-9) -> None:
    """build(sim, n) applies the assigned benchmark circuit; compare with the
    exact reference at every spec size. build returns the qubit count."""
    for n in SPEC_SIZES:
        ref = RefSim(build(None, n))
        build(ref, n)
        sim = make(ref.n)
        build(sim, n)
        f = fidelity(sim.statevector, ref.psi)
        assert f > 1 - tol, f"assigned circuit n={n}: fidelity {f}"
