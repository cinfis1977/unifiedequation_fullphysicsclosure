from __future__ import annotations

"""
bell_source_builder_v2.py
=========================

Source-side Bell object builder for the entanglement v2 stack.

This module intentionally stops at the source layer. It contains:
- locked Bell bridge constants
- source coefficient maps
- source Hamiltonian builder
- initial density-matrix builder
- source diagnostics

It must not contain:
- path propagation Hamiltonians
- dissipator channels
- analyzer / detector settings
- measurement probabilities
- observed Bell counts
"""

from dataclasses import dataclass, field
from typing import Any, Mapping

import numpy as np
from numpy.typing import NDArray

from substrate_observables_v2 import BellInstanceObservables, SourceObservables

Array = NDArray[np.float64]
ComplexArray = NDArray[np.complex128]

# Locked 9D local basis:
# H_loc = span{|0>, |+>, |->},  H = H_A \otimes H_B
BASIS_9 = ("00", "0+", "0-", "+0", "++", "+-", "-0", "-+", "--")
BASIS_INDEX = {label: idx for idx, label in enumerate(BASIS_9)}


@dataclass(frozen=True)
class BellBridgeParams:
    """Locked Bell bridge constant family.

    Parameters
    ----------
    beta_C:
        Overall source-pair generation scale.
    r_M:
        Mismatch-to-source suppression scale.
    r_kappa:
        Source coherence-retention scaling.
    r_LSigma:
        Same-sign contamination scaling from source mismatch.
    r_pb:
        Pair-break scale reserved for the dissipator layer. It is stored here
        because it belongs to the locked Bell bridge family, but it is
        intentionally not applied in this source-only module.
    """

    beta_C: float
    r_M: float
    r_kappa: float
    r_LSigma: float
    r_pb: float
    eps: float = 1.0e-12

    def __post_init__(self) -> None:
        for name in ("beta_C", "r_M", "r_kappa", "r_LSigma", "r_pb"):
            value = getattr(self, name)
            if not np.isfinite(value):
                raise ValueError(f"{name} must be finite, got {value!r}.")
            if value < 0.0:
                raise ValueError(f"{name} must be >= 0, got {value!r}.")
        if not np.isfinite(self.eps) or self.eps <= 0.0:
            raise ValueError(f"eps must be positive and finite, got {self.eps!r}.")

    def to_dict(self) -> dict[str, float]:
        return {
            "beta_C": float(self.beta_C),
            "r_M": float(self.r_M),
            "r_kappa": float(self.r_kappa),
            "r_LSigma": float(self.r_LSigma),
            "r_pb": float(self.r_pb),
            "eps": float(self.eps),
        }


@dataclass(frozen=True)
class SourceCoefficients:
    """Source-side Bell coefficients required by the v2 architecture."""

    A_s: float
    chi_s: float
    epsilon_s: float
    kappa_src: float
    Delta_same: float

    def __post_init__(self) -> None:
        for name in ("A_s", "kappa_src", "Delta_same"):
            value = getattr(self, name)
            if not np.isfinite(value):
                raise ValueError(f"{name} must be finite, got {value!r}.")
            if not (0.0 <= value <= 1.0):
                raise ValueError(f"{name} must lie in [0, 1], got {value!r}.")
        if not np.isfinite(self.chi_s):
            raise ValueError(f"chi_s must be finite, got {self.chi_s!r}.")
        if not np.isfinite(self.epsilon_s):
            raise ValueError(f"epsilon_s must be finite, got {self.epsilon_s!r}.")
        if not (0.0 <= self.epsilon_s <= 1.0):
            raise ValueError(f"epsilon_s must lie in [0, 1], got {self.epsilon_s!r}.")

    def to_dict(self) -> dict[str, float]:
        return {
            "A_s": float(self.A_s),
            "chi_s": float(self.chi_s),
            "epsilon_s": float(self.epsilon_s),
            "kappa_src": float(self.kappa_src),
            "Delta_same": float(self.Delta_same),
        }


@dataclass(slots=True)
class SourceDiagnostics:
    """Audit-friendly diagnostics for the source builder."""

    pair_budget: float
    vacuum_budget: float
    odd_budget: float
    same_budget: float
    coherence_fraction: float
    trace: float
    min_eigenvalue: float
    hermiticity_error: float
    opposite_sector_weight: float
    same_sector_weight: float
    vacuum_weight: float
    reserved_pair_break_scale: float
    metadata: Mapping[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "pair_budget": float(self.pair_budget),
            "vacuum_budget": float(self.vacuum_budget),
            "odd_budget": float(self.odd_budget),
            "same_budget": float(self.same_budget),
            "coherence_fraction": float(self.coherence_fraction),
            "trace": float(self.trace),
            "min_eigenvalue": float(self.min_eigenvalue),
            "hermiticity_error": float(self.hermiticity_error),
            "opposite_sector_weight": float(self.opposite_sector_weight),
            "same_sector_weight": float(self.same_sector_weight),
            "vacuum_weight": float(self.vacuum_weight),
            "reserved_pair_break_scale": float(self.reserved_pair_break_scale),
            "metadata": dict(self.metadata),
        }


@dataclass(slots=True)
class SourceBuildResult:
    """Convenience bundle for source-layer outputs."""

    rho0: ComplexArray
    H_src: ComplexArray
    coeffs: SourceCoefficients
    diagnostics: SourceDiagnostics

    def to_dict(self) -> dict[str, Any]:
        return {
            "basis": list(BASIS_9),
            "coeffs": self.coeffs.to_dict(),
            "diagnostics": self.diagnostics.to_dict(),
        }


def build_source_coefficients(
    source_or_instance: SourceObservables | BellInstanceObservables,
    bridge: BellBridgeParams,
) -> SourceCoefficients:
    """Map extracted source observables to locked source coefficients.

    Notes
    -----
    This map is an explicit implementation choice, not a claimed final
    first-principles derivation.

    Intended meanings:
    - A_s: total source pair budget
    - chi_s: source relative phase
    - epsilon_s: odd-sector asymmetry between |+-> and |-+>
    - kappa_src: coherent fraction retained in the odd sector
    - Delta_same: same-sign contamination fraction of the source pair budget
    """
    source = _coerce_source(source_or_instance)

    A_s = _clip01(bridge.beta_C * source.O_s * source.C_s * np.exp(-bridge.r_M * source.M_s))
    chi_s = _wrap_to_pi(source.phi_s)

    # More mismatch -> more asymmetry in the odd block.
    epsilon_s = _clip01(source.M_s)

    # More local coherence support -> more coherent source retention.
    kappa_src = _clip01(source.C_s / (1.0 + bridge.r_kappa * source.M_s))

    # Same-sign contamination is explicit and tied to mismatch.
    Delta_same = _clip01(bridge.r_LSigma * source.M_s)

    return SourceCoefficients(
        A_s=float(A_s),
        chi_s=float(chi_s),
        epsilon_s=float(epsilon_s),
        kappa_src=float(kappa_src),
        Delta_same=float(Delta_same),
    )


def build_H_src(
    source_or_instance: SourceObservables | BellInstanceObservables,
    bridge: BellBridgeParams,
    coeffs: SourceCoefficients | None = None,
) -> ComplexArray:
    """Build the source-side Hamiltonian in the locked 9D basis.

    Basis ordering:
    00, 0+, 0-, +0, ++, +-, -0, -+, --

    The source Hamiltonian acts only inside the two-arm excitation sector.
    Vacuum/single-arm states are left untouched in this source-only layer.
    """
    source = _coerce_source(source_or_instance)
    coeffs = coeffs if coeffs is not None else build_source_coefficients(source, bridge)

    H = np.zeros((9, 9), dtype=np.complex128)

    i_pp = BASIS_INDEX["++"]
    i_pm = BASIS_INDEX["+-"]
    i_mp = BASIS_INDEX["-+"]
    i_mm = BASIS_INDEX["--"]

    phase = np.exp(1j * coeffs.chi_s)

    # Odd/opposite-sign coherent coupling
    J_odd = coeffs.A_s * (1.0 - coeffs.Delta_same) * coeffs.kappa_src
    H[i_pm, i_mp] += J_odd * np.conjugate(phase)
    H[i_mp, i_pm] += J_odd * phase

    # Same-sign coherent coupling
    J_same = coeffs.A_s * coeffs.Delta_same
    H[i_pp, i_mm] += J_same * np.conjugate(phase)
    H[i_mm, i_pp] += J_same * phase

    # Signed diagonal bias between the two odd states and the two same-sign states
    d_odd = coeffs.A_s * coeffs.epsilon_s
    d_same = coeffs.A_s * coeffs.Delta_same * coeffs.epsilon_s

    H[i_pm, i_pm] += +d_odd
    H[i_mp, i_mp] += -d_odd
    H[i_pp, i_pp] += +d_same
    H[i_mm, i_mm] += -d_same

    # Hermitian cleanup for numerical safety
    H = 0.5 * (H + H.conj().T)

    # Source-only module: no analyzer settings and no pair-break here
    _ = source  # keeps signature symmetric and explicit
    return H


def build_rho0(
    source_or_instance: SourceObservables | BellInstanceObservables,
    bridge: BellBridgeParams,
    coeffs: SourceCoefficients | None = None,
    validate: bool = True,
) -> tuple[ComplexArray, SourceDiagnostics]:
    """Build the source initial density matrix rho0 in the locked 9D basis.

    Construction:
    - total pair budget = A_s
    - same-sign contamination = A_s * Delta_same
    - odd/opposite-sign budget = A_s * (1 - Delta_same)
    - remaining weight goes to |00><00|
    - odd sector is a coherent/incoherent mixture controlled by kappa_src
    - odd-sector asymmetry is controlled by epsilon_s

    Returns
    -------
    (rho0, diagnostics)
    """
    source = _coerce_source(source_or_instance)
    coeffs = coeffs if coeffs is not None else build_source_coefficients(source, bridge)

    rho0 = np.zeros((9, 9), dtype=np.complex128)

    p_pair = _clip01(coeffs.A_s)
    p_vac = _clip01(1.0 - p_pair)
    p_same = p_pair * _clip01(coeffs.Delta_same)
    p_odd = max(0.0, p_pair - p_same)
    coh = _clip01(coeffs.kappa_src)

    i_00 = BASIS_INDEX["00"]
    i_pp = BASIS_INDEX["++"]
    i_pm = BASIS_INDEX["+-"]
    i_mp = BASIS_INDEX["-+"]
    i_mm = BASIS_INDEX["--"]

    # Vacuum part
    rho_vac = np.zeros((9, 9), dtype=np.complex128)
    rho_vac[i_00, i_00] = 1.0

    # Odd-sector coherent seed
    a = np.sqrt(0.5 * (1.0 + coeffs.epsilon_s))
    b = np.sqrt(0.5 * (1.0 - coeffs.epsilon_s)) * np.exp(1j * coeffs.chi_s)

    psi_odd = np.zeros(9, dtype=np.complex128)
    psi_odd[i_pm] = a
    psi_odd[i_mp] = -b
    rho_odd_coh = np.outer(psi_odd, psi_odd.conj())

    rho_odd_mix = np.zeros((9, 9), dtype=np.complex128)
    rho_odd_mix[i_pm, i_pm] = float(abs(a) ** 2)
    rho_odd_mix[i_mp, i_mp] = float(abs(b) ** 2)

    # Same-sign contamination block
    psi_same = np.zeros(9, dtype=np.complex128)
    psi_same[i_pp] = 1.0 / np.sqrt(2.0)
    psi_same[i_mm] = np.exp(1j * coeffs.chi_s) / np.sqrt(2.0)
    rho_same = np.outer(psi_same, psi_same.conj())

    rho0 += p_vac * rho_vac
    rho0 += p_odd * (coh * rho_odd_coh + (1.0 - coh) * rho_odd_mix)
    rho0 += p_same * rho_same

    rho0 = 0.5 * (rho0 + rho0.conj().T)
    trace_val = np.trace(rho0).real
    if trace_val <= bridge.eps:
        raise RuntimeError("rho0 has nonpositive trace; source construction failed.")
    rho0 = rho0 / trace_val

    diagnostics = _make_source_diagnostics(
        rho0=rho0,
        coeffs=coeffs,
        bridge=bridge,
        pair_budget=p_pair,
        vacuum_budget=p_vac,
        odd_budget=p_odd,
        same_budget=p_same,
        coherence_fraction=coh,
    )

    if validate:
        _validate_density_matrix(rho0, eps=max(1.0e-10, 100.0 * bridge.eps))

    _ = source  # explicit, to keep source presence visible at the construction site
    return rho0, diagnostics


def build_source_objects(
    source_or_instance: SourceObservables | BellInstanceObservables,
    bridge: BellBridgeParams,
    validate: bool = True,
) -> SourceBuildResult:
    """Convenience wrapper returning all source-layer objects."""
    coeffs = build_source_coefficients(source_or_instance, bridge)
    H_src = build_H_src(source_or_instance, bridge, coeffs=coeffs)
    rho0, diagnostics = build_rho0(
        source_or_instance,
        bridge,
        coeffs=coeffs,
        validate=validate,
    )
    return SourceBuildResult(
        rho0=rho0,
        H_src=H_src,
        coeffs=coeffs,
        diagnostics=diagnostics,
    )


def basis_projector(label: str) -> ComplexArray:
    """Return |label><label| in the locked 9D basis."""
    if label not in BASIS_INDEX:
        raise KeyError(f"Unknown basis label {label!r}. Valid labels: {BASIS_9!r}")
    idx = BASIS_INDEX[label]
    out = np.zeros((9, 9), dtype=np.complex128)
    out[idx, idx] = 1.0
    return out


def _coerce_source(source_or_instance: SourceObservables | BellInstanceObservables) -> SourceObservables:
    if isinstance(source_or_instance, SourceObservables):
        return source_or_instance
    if isinstance(source_or_instance, BellInstanceObservables):
        return source_or_instance.source
    raise TypeError(
        "Expected SourceObservables or BellInstanceObservables, "
        f"got {type(source_or_instance).__name__}."
    )


def _make_source_diagnostics(
    rho0: ComplexArray,
    coeffs: SourceCoefficients,
    bridge: BellBridgeParams,
    pair_budget: float,
    vacuum_budget: float,
    odd_budget: float,
    same_budget: float,
    coherence_fraction: float,
) -> SourceDiagnostics:
    eigvals = np.linalg.eigvalsh(rho0)
    herm_err = float(np.max(np.abs(rho0 - rho0.conj().T)))
    trace_val = float(np.trace(rho0).real)

    opp_weight = float(np.real(rho0[BASIS_INDEX["+-"], BASIS_INDEX["+-"]] + rho0[BASIS_INDEX["-+"], BASIS_INDEX["-+"]]))
    same_weight = float(np.real(rho0[BASIS_INDEX["++"], BASIS_INDEX["++"]] + rho0[BASIS_INDEX["--"], BASIS_INDEX["--"]]))
    vac_weight = float(np.real(rho0[BASIS_INDEX["00"], BASIS_INDEX["00"]]))

    return SourceDiagnostics(
        pair_budget=float(pair_budget),
        vacuum_budget=float(vacuum_budget),
        odd_budget=float(odd_budget),
        same_budget=float(same_budget),
        coherence_fraction=float(coherence_fraction),
        trace=trace_val,
        min_eigenvalue=float(np.min(eigvals).real),
        hermiticity_error=herm_err,
        opposite_sector_weight=opp_weight,
        same_sector_weight=same_weight,
        vacuum_weight=vac_weight,
        reserved_pair_break_scale=float(bridge.r_pb),
        metadata={
            "basis": list(BASIS_9),
            "coeffs": coeffs.to_dict(),
            "pair_break_note": "r_pb is intentionally reserved for bell_dissipator_builder_v2.py",
        },
    )


def _validate_density_matrix(rho: ComplexArray, eps: float) -> None:
    if rho.shape != (9, 9):
        raise ValueError(f"rho must have shape (9, 9), got {rho.shape}.")
    if not np.all(np.isfinite(rho.real)) or not np.all(np.isfinite(rho.imag)):
        raise ValueError("rho contains non-finite entries.")
    if np.max(np.abs(rho - rho.conj().T)) > eps:
        raise ValueError("rho is not Hermitian within tolerance.")
    trace_val = float(np.trace(rho).real)
    if abs(trace_val - 1.0) > eps:
        raise ValueError(f"rho trace must be 1 within tolerance, got {trace_val!r}.")
    eigvals = np.linalg.eigvalsh(rho)
    if float(np.min(eigvals).real) < -eps:
        raise ValueError(f"rho is not positive semidefinite within tolerance; min eig={np.min(eigvals)!r}.")


def _clip01(x: float) -> float:
    value = float(x)
    if not np.isfinite(value):
        raise ValueError(f"Non-finite value encountered: {x!r}")
    return float(np.clip(value, 0.0, 1.0))


def _wrap_to_pi(phi: float) -> float:
    value = float(phi)
    if not np.isfinite(value):
        raise ValueError(f"phi must be finite, got {phi!r}.")
    return float((value + np.pi) % (2.0 * np.pi) - np.pi)


__all__ = [
    "BASIS_9",
    "BASIS_INDEX",
    "BellBridgeParams",
    "SourceCoefficients",
    "SourceDiagnostics",
    "SourceBuildResult",
    "build_source_coefficients",
    "build_H_src",
    "build_rho0",
    "build_source_objects",
    "basis_projector",
]