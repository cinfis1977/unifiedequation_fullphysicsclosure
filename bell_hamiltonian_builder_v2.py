from __future__ import annotations

"""
bell_hamiltonian_builder_v2.py
==============================

Coherent Bell Hamiltonian builder for the entanglement v2 stack.

This module intentionally stops at the coherent propagation layer. It contains:
- path-scalar extraction for Hamiltonian use
- propagation Hamiltonian H_prop
- lock Hamiltonian H_lock
- shear Hamiltonian H_shear
- total coherent Hamiltonian assembly

It must not contain:
- dissipator channels
- analyzer / detector settings
- measurement probabilities
- observed Bell counts
"""

from dataclasses import dataclass, field
from typing import Any, Mapping

import numpy as np
from numpy.typing import NDArray

from substrate_observables_v2 import BellInstanceObservables
from bell_source_builder_v2 import (
    BASIS_9,
    BASIS_INDEX,
    BellBridgeParams,
    SourceBuildResult,
    build_source_objects,
)

Array = NDArray[np.float64]
ComplexArray = NDArray[np.complex128]


def _local_op(kind: str) -> ComplexArray:
    """Local 3x3 operator on span{|0>, |+>, |->}."""
    op = np.zeros((3, 3), dtype=np.complex128)

    if kind == "I":
        np.fill_diagonal(op, 1.0)
    elif kind == "N":
        op[1, 1] = 1.0
        op[2, 2] = 1.0
    elif kind == "Sz":
        op[1, 1] = 1.0
        op[2, 2] = -1.0
    elif kind == "Sx":
        op[1, 2] = 1.0
        op[2, 1] = 1.0
    elif kind == "Sy":
        op[1, 2] = -1j
        op[2, 1] = 1j
    elif kind == "P0":
        op[0, 0] = 1.0
    elif kind == "Ppair":
        op[1, 1] = 1.0
        op[2, 2] = 1.0
    else:
        raise KeyError(f"Unknown local operator kind {kind!r}.")

    return op


def _two_body(left: str, right: str) -> ComplexArray:
    """Kronecker product of two local 3x3 operators."""
    return np.kron(_local_op(left), _local_op(right))


@dataclass(frozen=True)
class BellHamiltonianParams:
    """Locked coherent-Hamiltonian parameter family.

    Notes
    -----
    These are implementation-level bridge scales for the coherent Bell layer.
    They are not claimed to be final first-principles values.

    Parameters
    ----------
    g_lock:
        Overall amplitude of lock-mediated coherent coupling.
    g_shear:
        Overall amplitude of shear/mismatch coherent distortion.
    g_omega_bias:
        Scale applied to path-averaged omega carrier terms in H_prop.
    g_branch_bias:
        Scale applied to branch-splitting / branch-bias terms in H_prop.
    g_pair_phase:
        Scale applied to time-of-flight asymmetry bias.
    g_pair_exchange:
        Scale applied to opposite-sign pair exchange in H_lock.
    g_same_exchange:
        Scale applied to same-sign pair exchange in H_lock.
    g_cross_kappa:
        Scale applied to kappa-assisted pair exchange in H_lock.
    eps:
        Positive numerical regularizer.
    """

    g_lock: float
    g_shear: float
    g_omega_bias: float = 1.0
    g_branch_bias: float = 1.0
    g_pair_phase: float = 1.0
    g_pair_exchange: float = 1.0
    g_same_exchange: float = 1.0
    g_cross_kappa: float = 1.0
    eps: float = 1.0e-12

    def __post_init__(self) -> None:
        for name in (
            "g_lock",
            "g_shear",
            "g_omega_bias",
            "g_branch_bias",
            "g_pair_phase",
            "g_pair_exchange",
            "g_same_exchange",
            "g_cross_kappa",
        ):
            value = getattr(self, name)
            if not np.isfinite(value):
                raise ValueError(f"{name} must be finite, got {value!r}.")
            if value < 0.0:
                raise ValueError(f"{name} must be >= 0, got {value!r}.")

        if not np.isfinite(self.eps) or self.eps <= 0.0:
            raise ValueError(f"eps must be positive and finite, got {self.eps!r}.")

    def to_dict(self) -> dict[str, float]:
        return {
            "g_lock": float(self.g_lock),
            "g_shear": float(self.g_shear),
            "g_omega_bias": float(self.g_omega_bias),
            "g_branch_bias": float(self.g_branch_bias),
            "g_pair_phase": float(self.g_pair_phase),
            "g_pair_exchange": float(self.g_pair_exchange),
            "g_same_exchange": float(self.g_same_exchange),
            "g_cross_kappa": float(self.g_cross_kappa),
            "eps": float(self.eps),
        }


@dataclass(frozen=True)
class PathHamiltonianScalars:
    """Path observables repackaged for coherent Hamiltonian construction."""

    omega_A: float
    omega_B: float
    b_A: float
    b_B: float

    tau_A: float
    tau_B: float
    sigma_A: float
    sigma_B: float

    a_A: float
    a_B: float
    c_A: float
    c_B: float
    ell_A: float
    ell_B: float
    kappa_A: float
    kappa_B: float

    tau_mean: float
    tau_diff: float
    sigma_mean: float
    sigma_diff: float
    lock_mean: float
    lock_diff: float
    cross_kappa: float

    def to_dict(self) -> dict[str, float]:
        return {
            "omega_A": float(self.omega_A),
            "omega_B": float(self.omega_B),
            "b_A": float(self.b_A),
            "b_B": float(self.b_B),
            "tau_A": float(self.tau_A),
            "tau_B": float(self.tau_B),
            "sigma_A": float(self.sigma_A),
            "sigma_B": float(self.sigma_B),
            "a_A": float(self.a_A),
            "a_B": float(self.a_B),
            "c_A": float(self.c_A),
            "c_B": float(self.c_B),
            "ell_A": float(self.ell_A),
            "ell_B": float(self.ell_B),
            "kappa_A": float(self.kappa_A),
            "kappa_B": float(self.kappa_B),
            "tau_mean": float(self.tau_mean),
            "tau_diff": float(self.tau_diff),
            "sigma_mean": float(self.sigma_mean),
            "sigma_diff": float(self.sigma_diff),
            "lock_mean": float(self.lock_mean),
            "lock_diff": float(self.lock_diff),
            "cross_kappa": float(self.cross_kappa),
        }


@dataclass(slots=True)
class HamiltonianDiagnostics:
    """Audit-friendly diagnostics for coherent Hamiltonian assembly."""

    fro_H_src: float
    fro_H_prop: float
    fro_H_lock: float
    fro_H_shear: float
    fro_H_total: float
    hermiticity_error: float
    spectral_radius: float
    source_pair_weight: float
    metadata: Mapping[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "fro_H_src": float(self.fro_H_src),
            "fro_H_prop": float(self.fro_H_prop),
            "fro_H_lock": float(self.fro_H_lock),
            "fro_H_shear": float(self.fro_H_shear),
            "fro_H_total": float(self.fro_H_total),
            "hermiticity_error": float(self.hermititicity_error) if hasattr(self, "hermititicity_error") else float(self.hermiticity_error),
            "spectral_radius": float(self.spectral_radius),
            "source_pair_weight": float(self.source_pair_weight),
            "metadata": dict(self.metadata),
        }


@dataclass(slots=True)
class HamiltonianBuildResult:
    """Convenience bundle for coherent Bell Hamiltonian outputs."""

    H_src: ComplexArray
    H_prop: ComplexArray
    H_lock: ComplexArray
    H_shear: ComplexArray
    H_total: ComplexArray
    path_scalars: PathHamiltonianScalars
    diagnostics: HamiltonianDiagnostics
    source_build: SourceBuildResult

    def to_dict(self) -> dict[str, Any]:
        return {
            "basis": list(BASIS_9),
            "path_scalars": self.path_scalars.to_dict(),
            "diagnostics": self.diagnostics.to_dict(),
            "source": self.source_build.to_dict(),
        }


def build_path_scalars(obs: BellInstanceObservables) -> PathHamiltonianScalars:
    """Convert extracted path observables into Hamiltonian-ready scalars.

    Implementation note
    -------------------
    This follows the proposal that path observables should already live in
    effective Bell units, so no extra propagation bridge family is introduced
    here beyond the coherent Hamiltonian scales.
    """
    A = obs.path_A
    B = obs.path_B

    lock_A = A.c * np.exp(-A.ell)
    lock_B = B.c * np.exp(-B.ell)

    return PathHamiltonianScalars(
        omega_A=float(A.omega),
        omega_B=float(B.omega),
        b_A=float(A.b),
        b_B=float(B.b),
        tau_A=float(A.tau),
        tau_B=float(B.tau),
        sigma_A=float(A.sigma),
        sigma_B=float(B.sigma),
        a_A=float(A.a),
        a_B=float(B.a),
        c_A=float(A.c),
        c_B=float(B.c),
        ell_A=float(A.ell),
        ell_B=float(B.ell),
        kappa_A=float(A.kappa),
        kappa_B=float(B.kappa),
        tau_mean=float(0.5 * (A.tau + B.tau)),
        tau_diff=float(0.5 * (A.tau - B.tau)),
        sigma_mean=float(0.5 * (A.sigma + B.sigma)),
        sigma_diff=float(0.5 * (A.sigma - B.sigma)),
        lock_mean=float(0.5 * (lock_A + lock_B)),
        lock_diff=float(0.5 * (lock_A - lock_B)),
        cross_kappa=float(np.sqrt(max(A.kappa, 0.0) * max(B.kappa, 0.0))),
    )


def build_H_prop(
    obs: BellInstanceObservables,
    params: BellHamiltonianParams,
) -> tuple[ComplexArray, PathHamiltonianScalars]:
    """Build the propagation Hamiltonian.

    Reduced proposal:
        H_prop =
            [omega_A N_A + b_A Sz_A] ⊗ I_B
          + I_A ⊗ [omega_B N_B + b_B Sz_B]
          + tau_diff * (N_A ⊗ I_B - I_A ⊗ N_B)

    No analyzer settings enter here.
    """
    scalars = build_path_scalars(obs)
    H = np.zeros((9, 9), dtype=np.complex128)

    H += params.g_omega_bias * (
        scalars.omega_A * _two_body("N", "I")
        + scalars.omega_B * _two_body("I", "N")
    )

    H += params.g_branch_bias * (
        scalars.b_A * _two_body("Sz", "I")
        + scalars.b_B * _two_body("I", "Sz")
    )

    H += params.g_pair_phase * scalars.tau_diff * (
        _two_body("N", "I") - _two_body("I", "N")
    )

    H = 0.5 * (H + H.conj().T)
    return H, scalars


def build_H_lock(
    obs: BellInstanceObservables,
    params: BellHamiltonianParams,
    path_scalars: PathHamiltonianScalars | None = None,
) -> ComplexArray:
    """Build the lock-mediated coherent coupling Hamiltonian.

    Implementation choice:
    - opposite-sign pair exchange is driven by lock_mean
    - same-sign exchange is weaker and reduced by sigma_mean
    - kappa can assist opposite-sign coherent pair exchange
    - lock asymmetry enters as a signed local bias
    """
    scalars = path_scalars if path_scalars is not None else build_path_scalars(obs)
    H = np.zeros((9, 9), dtype=np.complex128)

    i_pm = BASIS_INDEX["+-"]
    i_mp = BASIS_INDEX["-+"]
    i_pp = BASIS_INDEX["++"]
    i_mm = BASIS_INDEX["--"]

    pair_exchange_amp = params.g_lock * params.g_pair_exchange * scalars.lock_mean
    same_exchange_amp = params.g_lock * params.g_same_exchange * max(
        0.0, scalars.lock_mean - scalars.sigma_mean
    )
    cross_kappa_amp = params.g_lock * params.g_cross_kappa * scalars.cross_kappa

    H[i_pm, i_mp] += pair_exchange_amp + cross_kappa_amp
    H[i_mp, i_pm] += pair_exchange_amp + cross_kappa_amp

    H[i_pp, i_mm] += same_exchange_amp
    H[i_mm, i_pp] += same_exchange_amp

    H += params.g_lock * scalars.lock_diff * (
        _two_body("Sz", "N") - _two_body("N", "Sz")
    )

    H = 0.5 * (H + H.conj().T)
    return H


def build_H_shear(
    obs: BellInstanceObservables,
    params: BellHamiltonianParams,
    path_scalars: PathHamiltonianScalars | None = None,
) -> ComplexArray:
    """Build the coherent shear/mismatch Hamiltonian distortion.

    Implementation choice:
    - sigma_mean drives a joint branch-distortion term
    - sigma_diff drives antisymmetric branch bias
    - attenuation contributes an excited-sector energy penalty
    - kappa contributes transverse coherent mixing inside the ± subspace
    """
    scalars = path_scalars if path_scalars is not None else build_path_scalars(obs)
    H = np.zeros((9, 9), dtype=np.complex128)

    H += params.g_shear * scalars.sigma_mean * _two_body("Sz", "Sz")

    H += params.g_shear * scalars.sigma_diff * (
        _two_body("Sz", "I") - _two_body("I", "Sz")
    )

    H += params.g_shear * 0.5 * (scalars.a_A + scalars.a_B) * _two_body("N", "N")

    H += params.g_shear * 0.5 * (scalars.kappa_A + scalars.kappa_B) * (
        _two_body("Sx", "Sx") + _two_body("Sy", "Sy")
    )

    H = 0.5 * (H + H.conj().T)
    return H


def build_total_hamiltonian(
    obs: BellInstanceObservables,
    bridge: BellBridgeParams,
    ham_params: BellHamiltonianParams,
    validate: bool = True,
) -> HamiltonianBuildResult:
    """Build all coherent Bell Hamiltonian pieces and their sum."""
    source_build = build_source_objects(obs, bridge, validate=validate)

    H_prop, scalars = build_H_prop(obs, ham_params)
    H_lock = build_H_lock(obs, ham_params, path_scalars=scalars)
    H_shear = build_H_shear(obs, ham_params, path_scalars=scalars)

    H_total = source_build.H_src + H_prop + H_lock + H_shear
    H_total = 0.5 * (H_total + H_total.conj().T)

    if validate:
        _validate_hamiltonian(H_total, eps=max(1.0e-10, 100.0 * ham_params.eps))

    diagnostics = HamiltonianDiagnostics(
        fro_H_src=float(np.linalg.norm(source_build.H_src)),
        fro_H_prop=float(np.linalg.norm(H_prop)),
        fro_H_lock=float(np.linalg.norm(H_lock)),
        fro_H_shear=float(np.linalg.norm(H_shear)),
        fro_H_total=float(np.linalg.norm(H_total)),
        hermiticity_error=float(np.max(np.abs(H_total - H_total.conj().T))),
        spectral_radius=float(np.max(np.abs(np.linalg.eigvalsh(H_total)))),
        source_pair_weight=float(source_build.diagnostics.pair_budget),
        metadata={
            "basis": list(BASIS_9),
            "note": "No analyzer settings or detector inefficiency included here.",
        },
    )

    return HamiltonianBuildResult(
        H_src=source_build.H_src,
        H_prop=H_prop,
        H_lock=H_lock,
        H_shear=H_shear,
        H_total=H_total,
        path_scalars=scalars,
        diagnostics=diagnostics,
        source_build=source_build,
    )


def _validate_hamiltonian(H: ComplexArray, eps: float = 1.0e-10) -> None:
    if H.shape != (9, 9):
        raise ValueError(f"H must have shape (9, 9), got {H.shape}.")
    if not np.all(np.isfinite(H.real)) or not np.all(np.isfinite(H.imag)):
        raise ValueError("H contains non-finite entries.")
    if np.max(np.abs(H - H.conj().T)) > eps:
        raise ValueError("H is not Hermitian within tolerance.")


__all__ = [
    "BellHamiltonianParams",
    "PathHamiltonianScalars",
    "HamiltonianDiagnostics",
    "HamiltonianBuildResult",
    "build_path_scalars",
    "build_H_prop",
    "build_H_lock",
    "build_H_shear",
    "build_total_hamiltonian",
]