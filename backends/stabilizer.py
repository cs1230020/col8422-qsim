# COL8422 — Stabilizer backend
# Member B: StabilizerSimulator.
#
# The C++ kernel (src/stabilizer/stabilizer.cpp, built by `make` into
# src/stabilizer/libstabilizer.so) holds an Aaronson–Gottesman tableau plus a
# sparse superposition over the tableau's destabilizer basis, which lets it
# run Clifford circuits with a few T gates (near-Clifford). This file is a
# thin ctypes wrapper: argument checking, gate dispatch, and rewriting U / CU
# gates into Clifford + T when their angles allow it.
#
# Supported: H X Y Z S T, CNOT CZ SWAP, and U / CU whose angles reduce to
# Clifford + T (multiples of pi/4, see _pi4). Anything else raises
# UnsupportedOperationError — there is no silent fallback.
# Do NOT rename the class — the harness looks for 'StabilizerSimulator' exactly.

from __future__ import annotations

import ctypes
import math
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / 'src' / 'stabilizer'))

from simulator import QuantumSimulator, UnsupportedOperationError  # noqa: E402

import os
_DIR = Path(__file__).resolve().parent.parent / "src" / "stabilizer"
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
    _LIB_PATH = _DIR / "libstabilizer.dll" if (_DIR / "libstabilizer.dll").exists() else _DIR / "libstabilizer.so"
else:
    _LIB_PATH = _DIR / "libstabilizer.so"


def _load_lib() -> ctypes.CDLL:
    if not _LIB_PATH.exists():
        raise ImportError(
            f"Stabilizer kernel not built: {_LIB_PATH} is missing. "
            "Run `make` in the submission root first."
        )
    lib = ctypes.CDLL(str(_LIB_PATH))
    vp, ci, cd, cll = ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_longlong
    lib.stab_create.argtypes = [ci, ctypes.c_ulonglong]
    lib.stab_create.restype = vp
    lib.stab_destroy.argtypes = [vp]
    lib.stab_seed.argtypes = [vp, ctypes.c_ulonglong]
    lib.stab_set_max_terms.argtypes = [vp, cll]
    lib.stab_num_terms.argtypes = [vp]
    lib.stab_num_terms.restype = cll
    lib.stab_last_error.argtypes = [vp]
    lib.stab_last_error.restype = ctypes.c_char_p
    lib.stab_gate1.argtypes = [vp, ci, ci]
    lib.stab_gate1.restype = ci
    lib.stab_gate2.argtypes = [vp, ci, ci, ci]
    lib.stab_gate2.restype = ci
    lib.stab_measure.argtypes = [vp, ci, ctypes.POINTER(ci)]
    lib.stab_measure.restype = ci
    lib.stab_project.argtypes = [vp, ci, ci, ctypes.POINTER(cd)]
    lib.stab_project.restype = ci
    lib.stab_expectation.argtypes = [vp, ctypes.c_char_p, ctypes.POINTER(cd), ctypes.POINTER(cd)]
    lib.stab_expectation.restype = ci
    lib.stab_sample.argtypes = [vp, cll, ctypes.c_char_p]
    lib.stab_sample.restype = ci
    return lib


_lib = _load_lib()

# Gate codes shared with the C++ side.
_H, _X, _Y, _Z, _S, _SDG, _T, _TDG = range(8)
_CNOT, _CZ, _SWAP = range(3)
_GATE1 = {"H": _H, "X": _X, "Y": _Y, "Z": _Z, "S": _S, "T": _T}
_GATE2 = {"CNOT": _CNOT, "CZ": _CZ, "SWAP": _SWAP}

_ERR_TERM_LIMIT = -1
_PI4 = math.pi / 4
_ANGLE_TOL = 1e-9


def _pi4(angle: float, what: str) -> int:
    """Return k (mod 8) with angle = k*pi/4, or raise UnsupportedOperationError."""
    k = angle / _PI4
    kr = round(k)
    if abs(k - kr) > _ANGLE_TOL:
        raise UnsupportedOperationError(
            f"Stabilizer backend supports only Clifford + T: {what} = {angle!r} "
            "is not a multiple of pi/4."
        )
    return int(kr) % 8


def _angles(params: dict) -> tuple[float, float, float]:
    try:
        return float(params["theta"]), float(params["phi"]), float(params["lam"])
    except KeyError as exc:
        raise ValueError(f"U/CU gate requires theta, phi, lam keyword arguments (missing {exc}).") from None


class StabilizerSimulator(QuantumSimulator):
    """Aaronson–Gottesman tableau with a near-Clifford (Clifford + T) extension."""

    def __init__(self) -> None:
        self._h = None
        self._n = 0

    def __del__(self) -> None:
        if getattr(self, "_h", None):
            _lib.stab_destroy(self._h)
            self._h = None

    # ------------------------------------------------------------------
    # Common interface
    # ------------------------------------------------------------------

    def initialize(self, n: int) -> None:
        if not isinstance(n, int) or n <= 0:
            raise ValueError(f"n must be a positive integer, got {n!r}")
        if self._h:
            _lib.stab_destroy(self._h)
        self._h = _lib.stab_create(n, random.getrandbits(64))
        self._n = n

    def apply_1q_gate(self, gate: str, qubit: int, **params) -> None:
        self._check_qubit(qubit)
        code = _GATE1.get(gate)
        if code is not None:
            self._g1(code, qubit)
        elif gate == "U":
            self._u3(*_angles(params), qubit)
        else:
            raise ValueError(f"Unknown single-qubit gate {gate!r}")

    def apply_2q_gate(self, gate: str, ctrl: int, tgt: int, **params) -> None:
        self._check_qubit(ctrl)
        self._check_qubit(tgt)
        if ctrl == tgt:
            raise ValueError("ctrl and tgt must be different qubits")
        code = _GATE2.get(gate)
        if code is not None:
            self._check(_lib.stab_gate2(self._h, code, ctrl, tgt))
        elif gate == "CU":
            self._cu3(*_angles(params), ctrl, tgt)
        else:
            raise ValueError(f"Unknown two-qubit gate {gate!r}")

    def measure(self, qubit: int) -> int:
        self._check_qubit(qubit)
        out = ctypes.c_int()
        self._check(_lib.stab_measure(self._h, qubit, ctypes.byref(out)))
        return out.value

    def sample(self, shots: int) -> dict[str, int]:
        self._require_init()
        if shots <= 0:
            return {}
        n = self._n
        buf = ctypes.create_string_buffer(shots * n)
        self._check(_lib.stab_sample(self._h, shots, buf))
        raw = buf.raw
        return dict(Counter(raw[i:i + n].decode("ascii") for i in range(0, shots * n, n)))

    def expectation(self, pauli_string: str) -> float:
        self._require_init()
        if len(pauli_string) != self._n or any(c not in "IXYZ" for c in pauli_string):
            raise ValueError(
                f"pauli_string must have length {self._n} over 'IXYZ', got {pauli_string!r}"
            )
        re, im = ctypes.c_double(), ctypes.c_double()
        self._check(_lib.stab_expectation(self._h, pauli_string.encode("ascii"),
                                          ctypes.byref(re), ctypes.byref(im)))
        return re.value

    @property
    def n_qubits(self) -> int:
        return self._n

    # ------------------------------------------------------------------
    # Backend-specific extras (development and testing, not the common interface)
    # ------------------------------------------------------------------

    def seed(self, seed: int) -> None:
        """Make measure()/sample() reproducible."""
        self._require_init()
        _lib.stab_seed(self._h, seed)

    @property
    def num_terms(self) -> int:
        """Number of stabilizer-basis terms (1 for a pure stabilizer state, <= 2^#T)."""
        self._require_init()
        return _lib.stab_num_terms(self._h)

    def set_max_terms(self, m: int) -> None:
        self._require_init()
        _lib.stab_set_max_terms(self._h, m)

    def project(self, qubit: int, outcome: int) -> float:
        """Force measurement outcome; returns its probability (before collapse)."""
        self._check_qubit(qubit)
        prob = ctypes.c_double()
        self._check(_lib.stab_project(self._h, qubit, outcome, ctypes.byref(prob)))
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
        msg = _lib.stab_last_error(self._h).decode()
        if rc == _ERR_TERM_LIMIT:
            raise UnsupportedOperationError(msg)
        raise RuntimeError(f"stabilizer kernel error {rc}: {msg}")

    def _g1(self, code: int, q: int) -> None:
        self._check(_lib.stab_gate1(self._h, code, q))

    def _phase(self, k: int, q: int) -> None:
        """P(k*pi/4) = diag(1, e^{i k pi/4}) = Z^(k>>2) S^((k>>1)&1) T^(k&1)."""
        if k & 4:
            self._g1(_Z, q)
        if k & 2:
            self._g1(_S, q)
        if k & 1:
            self._g1(_T, q)

    def _ry(self, k: int, q: int) -> None:
        """Ry(k*pi/4) = S . H . P(k*pi/4) . H . S^dagger  (up to global phase)."""
        if k == 0:
            return
        if k == 4:  # Ry(pi) = X.Z exactly: apply Z, then X
            self._g1(_Z, q)
            self._g1(_X, q)
            return
        self._g1(_SDG, q)
        self._g1(_H, q)
        self._phase(k, q)
        self._g1(_H, q)
        self._g1(_S, q)

    def _u3(self, theta: float, phi: float, lam: float, q: int) -> None:
        # U(theta, phi, lam) = P(phi) . Ry(theta) . P(lam). Check all angles
        # before touching the state so an unsupported gate leaves it unchanged.
        kl, kt, kp = _pi4(lam, "lam"), _pi4(theta, "theta"), _pi4(phi, "phi")
        self._phase(kl, q)
        self._ry(kt, q)
        self._phase(kp, q)

    def _cu3(self, theta: float, phi: float, lam: float, c: int, t: int) -> None:
        # Standard controlled-U3 decomposition (exact, including U's phase):
        #   P((lam+phi)/2) on c;  P((lam-phi)/2) on t;  CNOT;
        #   U(-theta/2, 0, -(phi+lam)/2) on t;  CNOT;  U(theta/2, phi, 0) on t
        k_c = _pi4((lam + phi) / 2, "(lam+phi)/2")
        k_t = _pi4((lam - phi) / 2, "(lam-phi)/2")
        u1 = (-theta / 2, 0.0, -(phi + lam) / 2)
        u2 = (theta / 2, phi, 0.0)
        for (a, b, l_) in (u1, u2):
            _pi4(a, "theta/2"), _pi4(b, "phi"), _pi4(l_, "(phi+lam)/2")
        self._phase(k_c, c)
        self._phase(k_t, t)
        self._check(_lib.stab_gate2(self._h, _CNOT, c, t))
        self._u3(*u1, t)
        self._check(_lib.stab_gate2(self._h, _CNOT, c, t))
        self._u3(*u2, t)
