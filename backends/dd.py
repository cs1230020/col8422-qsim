# COL8422 — Decision Diagram backend
# Member D: DDSimulator.
#
# The C++ kernel (src/dd/dd.cpp, built by `make` into src/dd/libdd.so) stores
# the state as a QMDD-style vector decision diagram: hash-consed nodes with
# L2-normalised complex edge weights and tolerance-based weight
# canonicalisation. This file is a thin ctypes wrapper: argument checking and
# turning gate names into 2x2 matrices. Every gate in the interface is
# supported (the DD representation is exact for any unitary), so this backend
# never raises UnsupportedOperationError for a valid gate.
#
# Backend-specific extra: a `.statevector` property (dense amplitudes, n <= 26),
# which the harness uses for the GHZ/QFT fidelity checks at n = 16 and 20.
# Do NOT rename the class — the harness looks for 'DDSimulator' exactly.

from __future__ import annotations

import ctypes
import math
import random
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / 'src' / 'dd'))

from simulator import QuantumSimulator, UnsupportedOperationError  # noqa: E402,F401

import os
_DIR = Path(__file__).resolve().parent.parent / "src" / "dd"
if sys.platform == "win32":
    # Windows development only: the MinGW runtime directory can be given via
    # QSIM_DLL_DIR (no hardcoded local paths). Ignored on Linux/macOS.
    if hasattr(os, "add_dll_directory"):
        for p in (_DIR, os.environ.get("QSIM_DLL_DIR")):
            if p and Path(p).exists():
                try:
                    os.add_dll_directory(str(p))
                except Exception:
                    pass
    _LIB_PATH = _DIR / "libdd.dll" if (_DIR / "libdd.dll").exists() else _DIR / "libdd.so"
else:
    _LIB_PATH = _DIR / "libdd.so"
_MAX_DENSE_QUBITS = 26


def _load_lib() -> ctypes.CDLL:
    if not _LIB_PATH.exists():
        raise ImportError(
            f"DD kernel not built: {_LIB_PATH} is missing. Run `make` in the submission root first."
        )
    lib = ctypes.CDLL(str(_LIB_PATH))
    vp, ci, cll = ctypes.c_void_p, ctypes.c_int, ctypes.c_longlong
    dp = ctypes.POINTER(ctypes.c_double)
    lib.dd_create.argtypes = [ci, ctypes.c_ulonglong]
    lib.dd_create.restype = vp
    lib.dd_destroy.argtypes = [vp]
    lib.dd_seed.argtypes = [vp, ctypes.c_ulonglong]
    lib.dd_set_max_nodes.argtypes = [vp, cll]
    lib.dd_set_gc_min.argtypes = [vp, cll]
    lib.dd_last_error.argtypes = [vp]
    lib.dd_last_error.restype = ctypes.c_char_p
    lib.dd_live_nodes.argtypes = [vp]
    lib.dd_live_nodes.restype = cll
    lib.dd_table_nodes.argtypes = [vp]
    lib.dd_table_nodes.restype = cll
    lib.dd_apply1.argtypes = [vp, ci, dp]
    lib.dd_apply1.restype = ci
    lib.dd_apply_ctrl.argtypes = [vp, ci, ci, dp]
    lib.dd_apply_ctrl.restype = ci
    lib.dd_swap.argtypes = [vp, ci, ci]
    lib.dd_swap.restype = ci
    lib.dd_measure.argtypes = [vp, ci, ctypes.POINTER(ci)]
    lib.dd_measure.restype = ci
    lib.dd_project.argtypes = [vp, ci, ci, dp]
    lib.dd_project.restype = ci
    lib.dd_sample.argtypes = [vp, cll, ctypes.c_char_p]
    lib.dd_sample.restype = ci
    lib.dd_expectation.argtypes = [vp, ctypes.c_char_p, dp, dp]
    lib.dd_expectation.restype = ci
    lib.dd_statevector.argtypes = [vp, dp]
    lib.dd_statevector.restype = ci
    return lib


_lib = _load_lib()
_ERR_NODE_LIMIT = -1


def _mat(m00: complex, m01: complex, m10: complex, m11: complex):
    """2x2 matrix as a C array [re00, im00, re01, im01, re10, im10, re11, im11]."""
    vals = []
    for z in (m00, m01, m10, m11):
        z = complex(z)
        vals += [z.real, z.imag]
    return (ctypes.c_double * 8)(*vals)


_R2 = 1 / math.sqrt(2)
_GATES = {
    "H": _mat(_R2, _R2, _R2, -_R2),
    "X": _mat(0, 1, 1, 0),
    "Y": _mat(0, -1j, 1j, 0),
    "Z": _mat(1, 0, 0, -1),
    "S": _mat(1, 0, 0, 1j),
    "T": _mat(1, 0, 0, complex(math.cos(math.pi / 4), math.sin(math.pi / 4))),
}
_X = _GATES["X"]
_Z = _GATES["Z"]


def _u3(params: dict):
    try:
        th, ph, la = float(params["theta"]), float(params["phi"]), float(params["lam"])
    except KeyError as exc:
        raise ValueError(f"U/CU gate requires theta, phi, lam keyword arguments (missing {exc}).") from None
    c, s = math.cos(th / 2), math.sin(th / 2)
    eph, ela = complex(math.cos(ph), math.sin(ph)), complex(math.cos(la), math.sin(la))
    return _mat(c, -ela * s, eph * s, eph * ela * c)


class DDSimulator(QuantumSimulator):
    """Vector decision-diagram simulator (QMDD-style)."""

    def __init__(self) -> None:
        self._h = None
        self._n = 0

    def __del__(self) -> None:
        if getattr(self, "_h", None):
            _lib.dd_destroy(self._h)
            self._h = None

    # ------------------------------------------------------------------
    # Common interface
    # ------------------------------------------------------------------

    def initialize(self, n: int) -> None:
        if not isinstance(n, int) or n <= 0:
            raise ValueError(f"n must be a positive integer, got {n!r}")
        if self._h:
            _lib.dd_destroy(self._h)
        self._h = _lib.dd_create(n, random.getrandbits(64))
        self._n = n

    def apply_1q_gate(self, gate: str, qubit: int, **params) -> None:
        self._check_qubit(qubit)
        m = _GATES.get(gate)
        if m is None:
            if gate != "U":
                raise ValueError(f"Unknown single-qubit gate {gate!r}")
            m = _u3(params)
        self._check(_lib.dd_apply1(self._h, qubit, m))

    def apply_2q_gate(self, gate: str, ctrl: int, tgt: int, **params) -> None:
        self._check_qubit(ctrl)
        self._check_qubit(tgt)
        if ctrl == tgt:
            raise ValueError("ctrl and tgt must be different qubits")
        if gate == "CNOT":
            rc = _lib.dd_apply_ctrl(self._h, ctrl, tgt, _X)
        elif gate == "CZ":
            rc = _lib.dd_apply_ctrl(self._h, ctrl, tgt, _Z)
        elif gate == "SWAP":
            rc = _lib.dd_swap(self._h, ctrl, tgt)
        elif gate == "CU":
            rc = _lib.dd_apply_ctrl(self._h, ctrl, tgt, _u3(params))
        else:
            raise ValueError(f"Unknown two-qubit gate {gate!r}")
        self._check(rc)

    def measure(self, qubit: int) -> int:
        self._check_qubit(qubit)
        out = ctypes.c_int()
        self._check(_lib.dd_measure(self._h, qubit, ctypes.byref(out)))
        return out.value

    def sample(self, shots: int) -> dict[str, int]:
        self._require_init()
        if shots <= 0:
            return {}
        n = self._n
        buf = ctypes.create_string_buffer(shots * n)
        self._check(_lib.dd_sample(self._h, shots, buf))
        raw = buf.raw
        return dict(Counter(raw[i:i + n].decode("ascii") for i in range(0, shots * n, n)))

    def expectation(self, pauli_string: str) -> float:
        self._require_init()
        if len(pauli_string) != self._n or any(c not in "IXYZ" for c in pauli_string):
            raise ValueError(
                f"pauli_string must have length {self._n} over 'IXYZ', got {pauli_string!r}"
            )
        re, im = ctypes.c_double(), ctypes.c_double()
        self._check(_lib.dd_expectation(self._h, pauli_string.encode("ascii"),
                                        ctypes.byref(re), ctypes.byref(im)))
        return re.value

    @property
    def n_qubits(self) -> int:
        return self._n

    # ------------------------------------------------------------------
    # Backend-specific extras (not part of the common interface)
    # ------------------------------------------------------------------

    @property
    def statevector(self) -> np.ndarray:
        """Dense amplitudes (index bit n-1-q = qubit q, i.e. qubit 0 is the MSB)."""
        self._require_init()
        if self._n > _MAX_DENSE_QUBITS:
            raise ValueError(f"dense statevector only available for n <= {_MAX_DENSE_QUBITS}")
        out = np.empty(2 * (1 << self._n), dtype=np.float64)
        self._check(_lib.dd_statevector(self._h, out.ctypes.data_as(ctypes.POINTER(ctypes.c_double))))
        return out.view(np.complex128)

    @property
    def num_nodes(self) -> int:
        """Nodes reachable from the root (DD size)."""
        self._require_init()
        return _lib.dd_live_nodes(self._h)

    def seed(self, seed: int) -> None:
        self._require_init()
        _lib.dd_seed(self._h, seed)

    def set_max_nodes(self, m: int) -> None:
        self._require_init()
        _lib.dd_set_max_nodes(self._h, m)

    def set_gc_threshold(self, m: int) -> None:
        """Garbage-collect when the node table exceeds m (testing; default 2^18)."""
        self._require_init()
        _lib.dd_set_gc_min(self._h, m)

    def project(self, qubit: int, outcome: int) -> float:
        """Force a measurement outcome; returns its probability (before collapse)."""
        self._check_qubit(qubit)
        prob = ctypes.c_double()
        self._check(_lib.dd_project(self._h, qubit, outcome, ctypes.byref(prob)))
        return prob.value

    # ------------------------------------------------------------------
    # Internals
    # ------------------------------------------------------------------

    def _require_init(self) -> None:
        if not self._h:
            raise RuntimeError("Call initialize(n) first.")

    def _check_qubit(self, q: int) -> None:
        self._require_init()
        if not isinstance(q, int) or not 0 <= q < self._n:
            raise ValueError(f"qubit index {q!r} out of range for {self._n} qubits")

    def _check(self, rc: int) -> None:
        if rc == 0:
            return
        msg = _lib.dd_last_error(self._h).decode()
        if rc == _ERR_NODE_LIMIT:
            raise MemoryError(f"DD backend: {msg}")
        raise RuntimeError(f"DD kernel error {rc}: {msg}")
