# COL8422 — Matrix Product State (MPS) backend
# Member C: MPSSimulator.
#
# The C++ kernel (src/mps/mps.cpp, built by `make` into src/mps/libmps.so)
# stores the state in Matrix Product State (MPS) form, kept in mixed-canonical
# form, with SVD truncation at bond dimension chi_max (default 64). Truncation
# is the only approximation: the discarded weight is tracked and exposed as
# `discarded_weight` and `fidelity_estimate` (product of kept weights; 1.0 means
# the simulation is exact).
# This file is a ctypes wrapper: argument checking, matrix conversion, and
# gate dispatch.

from __future__ import annotations

import ctypes
import math
import random
import sys
import warnings
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / 'src' / 'mps'))

from simulator import QuantumSimulator, UnsupportedOperationError  # noqa: E402,F401

import os
_DIR = Path(__file__).resolve().parent.parent / "src" / "mps"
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
    _LIB_PATH = _DIR / "libmps.dll" if (_DIR / "libmps.dll").exists() else _DIR / "libmps.so"
else:
    _LIB_PATH = _DIR / "libmps.so"


def _load_lib() -> ctypes.CDLL:
    if not _LIB_PATH.exists():
        raise ImportError(
            f"MPS kernel not built: {_LIB_PATH} is missing. "
            "Run `make` in the submission root first."
        )
    lib = ctypes.CDLL(str(_LIB_PATH))
    vp, ci, cll = ctypes.c_void_p, ctypes.c_int, ctypes.c_longlong
    dp = ctypes.POINTER(ctypes.c_double)

    lib.mps_create.argtypes = [ci, ctypes.c_ulonglong, ci]
    lib.mps_create.restype = vp
    lib.mps_destroy.argtypes = [vp]
    lib.mps_seed.argtypes = [vp, ctypes.c_ulonglong]
    lib.mps_last_error.argtypes = [vp]
    lib.mps_last_error.restype = ctypes.c_char_p

    lib.mps_apply1.argtypes = [vp, ci, dp]
    lib.mps_apply1.restype = ci
    lib.mps_apply_ctrl.argtypes = [vp, ci, ci, dp]
    lib.mps_apply_ctrl.restype = ci
    lib.mps_swap.argtypes = [vp, ci, ci]
    lib.mps_swap.restype = ci
    lib.mps_measure.argtypes = [vp, ci, ctypes.POINTER(ci)]
    lib.mps_measure.restype = ci
    lib.mps_sample.argtypes = [vp, cll, ctypes.c_char_p]
    lib.mps_sample.restype = ci
    lib.mps_expectation.argtypes = [vp, ctypes.c_char_p, dp, dp]
    lib.mps_expectation.restype = ci
    lib.mps_statevector.argtypes = [vp, dp]
    lib.mps_statevector.restype = ci
    lib.mps_project.argtypes = [vp, ci, ci, dp]
    lib.mps_project.restype = ci
    lib.mps_discarded_weight.argtypes = [vp]
    lib.mps_discarded_weight.restype = ctypes.c_double
    lib.mps_fidelity_estimate.argtypes = [vp]
    lib.mps_fidelity_estimate.restype = ctypes.c_double
    lib.mps_max_bond.argtypes = [vp]
    lib.mps_max_bond.restype = ci
    return lib


_lib = None


def _get_lib() -> ctypes.CDLL:
    global _lib
    if _lib is None:
        _lib = _load_lib()
    return _lib


def lib_discarded(h) -> float:
    return _get_lib().mps_discarded_weight(h)


def _mat(m00: complex, m01: complex, m10: complex, m11: complex):
    """2x2 matrix as a C array [re00, im00, re01, im01, re10, im10, re11, im11]."""
    vals = []
    for z in (m00, m01, m10, m11):
        z = complex(z)
        vals += [z.real, z.imag]
    return (ctypes.c_double * 8)(*vals)


_R2 = 1.0 / math.sqrt(2.0)
_GATES = {
    "H": _mat(_R2, _R2, _R2, -_R2),
    "X": _mat(0, 1, 1, 0),
    "Y": _mat(0, -1j, 1j, 0),
    "Z": _mat(1, 0, 0, -1),
    "S": _mat(1, 0, 0, 1j),
    "T": _mat(1, 0, 0, complex(math.cos(math.pi / 4), math.sin(math.pi / 4))),
}


def _u3(params: dict):
    try:
        theta = float(params["theta"])
        phi = float(params["phi"])
        lam = float(params["lam"])
    except KeyError as exc:
        raise ValueError(f"U/CU gate requires theta, phi, lam keyword arguments (missing {exc}).") from None

    c = math.cos(theta / 2.0)
    s = math.sin(theta / 2.0)
    return _mat(
        c,
        -complex(math.cos(lam), math.sin(lam)) * s,
        complex(math.cos(phi), math.sin(phi)) * s,
        complex(math.cos(phi + lam), math.sin(phi + lam)) * c,
    )


class MPSSimulator(QuantumSimulator):
    """Member C: Matrix Product State (MPS) Simulator backend."""

    def __init__(self, chi_max: int = 64) -> None:
        self._h = None
        self._n = 0
        self._chi_max = chi_max

    def __del__(self) -> None:
        if getattr(self, "_h", None):
            try:
                _get_lib().mps_destroy(self._h)
            except Exception:
                pass
            self._h = None

    def _require_init(self) -> None:
        if self._h is None:
            raise RuntimeError("Simulator not initialised — call initialize(n) first.")

    def _check(self, code: int) -> None:
        if code != 0:
            err = _get_lib().mps_last_error(self._h).decode("utf-8", "replace")
            raise RuntimeError(f"MPS kernel error: {err}")

    def _check_qubit(self, q: int) -> None:
        self._require_init()
        if not isinstance(q, int) or q < 0 or q >= self._n:
            raise ValueError(f"Qubit index {q!r} out of range for n={self._n}")

    # ------------------------------------------------------------------
    # Common interface
    # ------------------------------------------------------------------

    def initialize(self, n: int) -> None:
        if not isinstance(n, int) or n <= 0:
            raise ValueError(f"n must be a positive integer, got {n!r}")
        lib = _get_lib()
        if self._h:
            lib.mps_destroy(self._h)
        self._h = lib.mps_create(n, random.getrandbits(64), self._chi_max)
        self._n = n
        self._warned = False

    def apply_1q_gate(self, gate: str, qubit: int, **params) -> None:
        self._check_qubit(qubit)
        if gate in _GATES:
            m = _GATES[gate]
        elif gate == "U":
            m = _u3(params)
        else:
            raise ValueError(f"Unknown single-qubit gate {gate!r}")
        self._check(_get_lib().mps_apply1(self._h, qubit, m))

    def apply_2q_gate(self, gate: str, ctrl: int, tgt: int, **params) -> None:
        self._check_qubit(ctrl)
        self._check_qubit(tgt)
        if ctrl == tgt:
            raise ValueError("ctrl and tgt must be different qubits")

        lib = _get_lib()
        if gate == "CNOT":
            self._check(lib.mps_apply_ctrl(self._h, ctrl, tgt, _GATES["X"]))
        elif gate == "CZ":
            self._check(lib.mps_apply_ctrl(self._h, ctrl, tgt, _GATES["Z"]))
        elif gate == "SWAP":
            self._check(lib.mps_swap(self._h, ctrl, tgt))
        elif gate == "CU":
            m = _u3(params)
            self._check(lib.mps_apply_ctrl(self._h, ctrl, tgt, m))
        else:
            raise ValueError(f"Unknown two-qubit gate {gate!r}")
        self._warn_if_truncated()

    def _warn_if_truncated(self) -> None:
        # Truncation is this backend's one approximation: make it visible.
        if not self._warned and lib_discarded(self._h) > 1e-10:
            self._warned = True
            warnings.warn(
                f"MPS bond dimension reached chi_max={self._chi_max}; the state is now "
                f"approximate (discarded weight {lib_discarded(self._h):.2e}; see fidelity_estimate). "
                "Use MPSSimulator(chi_max=...) for more accuracy.",
                RuntimeWarning, stacklevel=3)

    def measure(self, qubit: int) -> int:
        self._check_qubit(qubit)
        out = ctypes.c_int()
        self._check(_get_lib().mps_measure(self._h, qubit, ctypes.byref(out)))
        return out.value

    def sample(self, shots: int) -> dict[str, int]:
        self._require_init()
        if shots <= 0:
            return {}
        n = self._n
        buf = ctypes.create_string_buffer(shots * n)
        self._check(_get_lib().mps_sample(self._h, shots, buf))
        raw = buf.raw
        return dict(Counter(raw[i:i + n].decode("ascii") for i in range(0, shots * n, n)))

    def expectation(self, pauli_string: str) -> float:
        self._require_init()
        if len(pauli_string) != self._n or any(c not in "IXYZ" for c in pauli_string):
            raise ValueError(
                f"pauli_string must have length {self._n} over 'IXYZ', got {pauli_string!r}"
            )
        re, im = ctypes.c_double(), ctypes.c_double()
        self._check(_get_lib().mps_expectation(self._h, pauli_string.encode("ascii"),
                                              ctypes.byref(re), ctypes.byref(im)))
        return re.value

    @property
    def n_qubits(self) -> int:
        return self._n

    # ------------------------------------------------------------------
    # Backend-specific extra (for direct fidelity checks in harness)
    # ------------------------------------------------------------------

    @property
    def statevector(self) -> np.ndarray:
        self._require_init()
        dim = 1 << self._n
        buf = (ctypes.c_double * (2 * dim))()
        self._check(_get_lib().mps_statevector(self._h, buf))
        arr = np.ctypeslib.as_array(buf).reshape((dim, 2))
        return arr[:, 0] + 1j * arr[:, 1]

    @property
    def discarded_weight(self) -> float:
        """Sum over all truncations of the discarded weight fraction (0 = exact)."""
        self._require_init()
        return _get_lib().mps_discarded_weight(self._h)

    @property
    def fidelity_estimate(self) -> float:
        """Product of the kept weight fractions: estimate of |<exact|mps>|^2
        (1.0 when no truncation has happened)."""
        self._require_init()
        return _get_lib().mps_fidelity_estimate(self._h)

    @property
    def max_bond_dim(self) -> int:
        """Largest bond dimension reached so far (truncation starts at chi_max)."""
        self._require_init()
        return _get_lib().mps_max_bond(self._h)

    def seed(self, seed: int) -> None:
        self._require_init()
        _get_lib().mps_seed(self._h, seed)

    def project(self, qubit: int, outcome: int) -> float:
        """Force a measurement outcome; returns its probability (before collapse)."""
        self._check_qubit(qubit)
        prob = ctypes.c_double()
        self._check(_get_lib().mps_project(self._h, qubit, outcome, ctypes.byref(prob)))
        return prob.value
