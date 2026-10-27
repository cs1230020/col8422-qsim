import numpy as np
from simulator import QuantumSimulator, UnsupportedOperationError  # Base interface from harness

try:
    from . import statevector_core
except ImportError:
    import statevector_core

class StatevectorSimulator(QuantumSimulator):
    """Member A: Full Statevector Simulator backend."""
    
    def __init__(self):
        super().__init__()
        self.engine = statevector_core.StatevectorEngine()
        self.n_qubits = 0

    def initialize(self, n: int):
        self.n_qubits = n
        self.engine.initialize(n)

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

    def apply_2q_gate(self, gate: str, ctrl: int, tgt: int, **kwargs):
        if ctrl == tgt or ctrl >= self.n_qubits or tgt >= self.n_qubits:
            raise IndexError(f"Invalid qubit indices: ctrl={ctrl}, tgt={tgt}")

        if gate == 'CNOT':
            self.engine.apply_cnot(ctrl, tgt)
        elif gate == 'CZ':
            self.engine.apply_cz(ctrl, tgt)
        elif gate == 'SWAP':
            self.engine.apply_swap(ctrl, tgt)
        elif gate == 'CU':
            raise UnsupportedOperationError("General CU gate not natively supported in statevector kernel")
        else:
            raise UnsupportedOperationError(f"Unsupported 2Q gate: {gate}")

    def measure(self, qubit: int) -> int:
        return self.engine.measure(qubit)

    def sample(self, shots: int) -> dict:
        sample_list = self.engine.sample(shots)
        counts = {}
        for bitstr in sample_list:
            counts[bitstr] = counts.get(bitstr, 0) + 1
        return counts

    def expectation(self, pauli_string: str) -> float:
        if len(pauli_string) != self.n_qubits:
            raise ValueError(f"Pauli string length {len(pauli_string)} must match n={self.n_qubits}")
        return self.engine.expectation(pauli_string)