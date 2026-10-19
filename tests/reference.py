"""Exact NumPy statevector reference used by our unit tests (small n only).

Same gate conventions as simulator.py. Qubit q is tensor axis q, so with
C-order flattening qubit 0 is the most significant bit — matching the
interface's bit-string convention (qubit 0 = leftmost character).
"""

from __future__ import annotations

import numpy as np

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
S = np.diag([1, 1j]).astype(complex)
T = np.diag([1, np.exp(1j * np.pi / 4)]).astype(complex)
PAULI = {"I": I2, "X": X, "Y": Y, "Z": Z}
GATE1 = {"H": H, "X": X, "Y": Y, "Z": Z, "S": S, "T": T}


def u3(theta: float, phi: float, lam: float) -> np.ndarray:
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    return np.array([[c, -np.exp(1j * lam) * s],
                     [np.exp(1j * phi) * s, np.exp(1j * (phi + lam)) * c]], dtype=complex)


class RefSim:
    def __init__(self, n: int) -> None:
        self.n = n
        self.psi = np.zeros((2,) * n, dtype=complex)
        self.psi[(0,) * n] = 1.0

    def _apply1(self, U: np.ndarray, q: int) -> None:
        self.psi = np.moveaxis(np.tensordot(U, self.psi, axes=([1], [q])), 0, q)

    def apply_1q_gate(self, gate: str, q: int, **p) -> None:
        U = u3(p["theta"], p["phi"], p["lam"]) if gate == "U" else GATE1[gate]
        self._apply1(U, q)

    def apply_2q_gate(self, gate: str, c: int, t: int, **p) -> None:
        if gate == "SWAP":
            self.psi = np.swapaxes(self.psi, c, t).copy()
            return
        U = {"CNOT": X, "CZ": Z}.get(gate)
        if gate == "CU":
            U = u3(p["theta"], p["phi"], p["lam"])
        idx = [slice(None)] * self.n
        idx[c] = 1
        sub = self.psi[tuple(idx)]
        t_ax = t if t < c else t - 1
        sub = np.moveaxis(np.tensordot(U, sub, axes=([1], [t_ax])), 0, t_ax)
        self.psi[tuple(idx)] = sub

    def expectation(self, pstr: str) -> float:
        phi = self.psi
        for q, ch in enumerate(pstr):
            if ch != "I":
                phi = np.moveaxis(np.tensordot(PAULI[ch], phi, axes=([1], [q])), 0, q)
        return float(np.vdot(self.psi, phi).real)

    def probs(self) -> np.ndarray:
        return np.abs(self.psi.reshape(-1)) ** 2

    def project(self, q: int, b: int) -> float:
        idx = [slice(None)] * self.n
        idx[q] = 1 - b
        self.psi[tuple(idx)] = 0
        p = float(np.sum(np.abs(self.psi) ** 2))
        self.psi /= np.sqrt(p)
        return p

    def fidelity(self, other: np.ndarray) -> float:
        a, b = self.psi.reshape(-1), other.reshape(-1)
        return float(abs(np.vdot(a, b)) ** 2)
