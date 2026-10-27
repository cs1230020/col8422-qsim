import numpy as np
from simulator import QuantumSimulator, UnsupportedOperationError

try:
    from . import mps_core
except ImportError:
    import mps_core

class MPSSimulator(QuantumSimulator):
    """Member C: Matrix Product State (MPS) Simulator backend."""

    def __init__(self):
        super().__init__()
        self.engine = mps_core.MPSEngine()
        self.n_qubits = 0

    def initialize(self, n: int):
        self.n_qubits = n
        self.engine.initialize(n, chi_limit=64, tol=1e-12)

    def apply_1q_gate(self, gate: str, qubit: int, **kwargs):
        if qubit < 0 or qubit >= self.n_qubits:
            raise IndexError(f"Qubit index {qubit} out of range for n={self.n_qubits}")

        if gate == 'H':
            u = (1.0 / np.sqrt(2.0)) * np.array([[1, 1], [1, -1]], dtype=np.complex128)
        elif gate == 'X':
            u = np.array([[0, 1], [1, 0]], dtype=np.complex128)
        elif gate == 'Y':
            u = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
        elif gate == 'Z':
            u = np.array([[1, 0], [0, -1]], dtype=np.complex128)
        elif gate == 'S':
            u = np.array([[1, 0], [0, 1j]], dtype=np.complex128)
        elif gate == 'T':
            u = np.array([[1, 0], [0, np.exp(1j * np.pi / 4.0)]], dtype=np.complex128)
        elif gate == 'U':
            theta = kwargs.get('theta', 0.0)
            phi = kwargs.get('phi', 0.0)
            lam = kwargs.get('lam', 0.0)
            u00 = np.cos(theta / 2.0)
            u01 = -np.exp(1j * lam) * np.sin(theta / 2.0)
            u10 = np.exp(1j * phi) * np.sin(theta / 2.0)
            u11 = np.exp(1j * (phi + lam)) * np.cos(theta / 2.0)
            self.engine.apply_1q(u00, u01, u10, u11, qubit)
            return
        else:
            raise UnsupportedOperationError(f"Unsupported 1Q gate: {gate}")

        self.engine.apply_1q(u[0, 0], u[0, 1], u[1, 0], u[1, 1], qubit)

    def _get_swap_matrix(self):
        return [
            1, 0, 0, 0,
            0, 0, 1, 0,
            0, 1, 0, 0,
            0, 0, 0, 1
        ]

    def _get_cnot_matrix(self, ctrl_first=True):
        if ctrl_first:
            return [
                1, 0, 0, 0,
                0, 1, 0, 0,
                0, 0, 0, 1,
                0, 0, 1, 0
            ]
        else:
            # Control is on right qubit, target on left
            return [
                1, 0, 0, 0,
                0, 0, 0, 1,
                0, 0, 1, 0,
                0, 1, 0, 0
            ]

    def _get_cz_matrix(self):
        return [
            1, 0, 0, 0,
            0, 1, 0, 0,
            0, 0, 1, 0,
            0, 0, 0, -1
        ]

    def apply_2q_gate(self, gate: str, ctrl: int, tgt: int, **kwargs):
        if ctrl == tgt or ctrl >= self.n_qubits or tgt >= self.n_qubits:
            raise IndexError(f"Invalid qubit indices: ctrl={ctrl}, tgt={tgt}")

        if gate not in ['CNOT', 'CZ', 'SWAP']:
            raise UnsupportedOperationError(f"Unsupported 2Q gate: {gate}")

        # Nearest neighbor
        if abs(ctrl - tgt) == 1:
            q_left = min(ctrl, tgt)
            if gate == 'CNOT':
                mat = self._get_cnot_matrix(ctrl_first=(ctrl < tgt))
            elif gate == 'CZ':
                mat = self._get_cz_matrix()
            elif gate == 'SWAP':
                mat = self._get_swap_matrix()
            self.engine.apply_2q_adjacent(mat, q_left)
        else:
            # Long-range interaction decomposed via SWAP network
            step = 1 if tgt > ctrl else -1
            # Bring control adjacent to target
            for q in range(ctrl, tgt - step, step):
                q_adj = min(q, q + step)
                self.engine.apply_2q_adjacent(self._get_swap_matrix(), q_adj)

            # Apply gate to adjacent pair
            q_adj = min(tgt - step, tgt)
            if gate == 'CNOT':
                mat = self._get_cnot_matrix(ctrl_first=(step > 0))
            elif gate == 'CZ':
                mat = self._get_cz_matrix()
            elif gate == 'SWAP':
                mat = self._get_swap_matrix()
            self.engine.apply_2q_adjacent(mat, q_adj)

            # Route back
            for q in range(tgt - 2 * step, ctrl - step, -step):
                q_adj = min(q, q + step)
                self.engine.apply_2q_adjacent(self._get_swap_matrix(), q_adj)

    def measure(self, qubit: int) -> int:
        return self.engine.measure(qubit)

    def sample(self, shots: int) -> dict:
        samples = self.engine.sample(shots)
        counts = {}
        for bitstr in samples:
            counts[bitstr] = counts.get(bitstr, 0) + 1
        return counts

    def expectation(self, pauli_string: str) -> float:
        if len(pauli_string) != self.n_qubits:
            raise ValueError(f"Pauli string length {len(pauli_string)} must match n={self.n_qubits}")
        return self.engine.expectation(pauli_string)