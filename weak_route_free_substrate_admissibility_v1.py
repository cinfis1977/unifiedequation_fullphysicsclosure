from __future__ import annotations

from dataclasses import dataclass

import numpy as np

Array = np.ndarray


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


@dataclass(frozen=True)
class WeakLegacyLockCoefficients:
    omega_lock: float = 0.02
    delta_k_eb: float = 0.01
    c_q: float = 0.2
    c_p: float = 0.05
    c_phi: float = 0.2
    c_chi: float = 0.1


@dataclass(frozen=True)
class WeakSubstrateAdmissibilityPoint:
    q: float
    p: float
    phi_lock: float
    chi_eb: float
    dphi_dL: float
    dchi_dL: float
    phi_marker: float
    chi_marker: float
    admissible: bool


def legacy_lock_velocities(x: Array, coeffs: WeakLegacyLockCoefficients) -> tuple[float, float]:
    q, p, phi_lock, _chi_eb, _xi_ord = map(float, _f64(x).reshape(-1)[:5])
    dphi = float(coeffs.omega_lock + coeffs.c_q * q + coeffs.c_p * p)
    dchi = float(coeffs.delta_k_eb + coeffs.c_phi * np.sin(phi_lock) + coeffs.c_chi * q)
    return dphi, dchi


def monotone_contraction_markers(x: Array, dphi_dL: float, dchi_dL: float) -> tuple[float, float]:
    _q, _p, phi_lock, chi_eb, _xi_ord = map(float, _f64(x).reshape(-1)[:5])
    return (
        float(np.sin(2.0 * phi_lock) * float(dphi_dL)),
        float(np.sin(2.0 * chi_eb) * float(dchi_dL)),
    )


def legacy_admissibility_point(
    x: Array,
    coeffs: WeakLegacyLockCoefficients = WeakLegacyLockCoefficients(),
    *,
    tol: float = 1.0e-12,
) -> WeakSubstrateAdmissibilityPoint:
    q, p, phi_lock, chi_eb, _xi_ord = map(float, _f64(x).reshape(-1)[:5])
    dphi, dchi = legacy_lock_velocities(x, coeffs)
    phi_marker, chi_marker = monotone_contraction_markers(x, dphi, dchi)
    return WeakSubstrateAdmissibilityPoint(
        q=q,
        p=p,
        phi_lock=phi_lock,
        chi_eb=chi_eb,
        dphi_dL=dphi,
        dchi_dL=dchi,
        phi_marker=phi_marker,
        chi_marker=chi_marker,
        admissible=bool(phi_marker >= -tol and chi_marker >= -tol),
    )


def legacy_admissibility_grid(
    *,
    q_values: Array,
    p_values: Array,
    phi_values: Array,
    chi_values: Array,
    coeffs: WeakLegacyLockCoefficients = WeakLegacyLockCoefficients(),
    xi_ord: float = 1.0,
    tol: float = 1.0e-12,
) -> tuple[WeakSubstrateAdmissibilityPoint, ...]:
    out: list[WeakSubstrateAdmissibilityPoint] = []
    for q in _f64(q_values).reshape(-1):
        for p in _f64(p_values).reshape(-1):
            for phi in _f64(phi_values).reshape(-1):
                for chi in _f64(chi_values).reshape(-1):
                    x = np.asarray([q, p, phi, chi, float(xi_ord)], dtype=float)
                    out.append(legacy_admissibility_point(x, coeffs, tol=tol))
    return tuple(out)


def legacy_admissibility_summary(points: tuple[WeakSubstrateAdmissibilityPoint, ...]) -> dict[str, object]:
    if not points:
        raise ValueError("points must not be empty")
    phi_markers = np.asarray([point.phi_marker for point in points], dtype=float)
    chi_markers = np.asarray([point.chi_marker for point in points], dtype=float)
    admissible = np.asarray([point.admissible for point in points], dtype=bool)
    first_bad = next((point for point in points if not point.admissible), None)
    return {
        "point_count": len(points),
        "all_points_admissible": bool(np.all(admissible)),
        "admissible_fraction": float(np.mean(admissible)),
        "phi_marker_min": float(np.min(phi_markers)),
        "phi_marker_max": float(np.max(phi_markers)),
        "chi_marker_min": float(np.min(chi_markers)),
        "chi_marker_max": float(np.max(chi_markers)),
        "first_counterexample": None
        if first_bad is None
        else {
            "q": first_bad.q,
            "p": first_bad.p,
            "phi_lock": first_bad.phi_lock,
            "chi_eb": first_bad.chi_eb,
            "dphi_dL": first_bad.dphi_dL,
            "dchi_dL": first_bad.dchi_dL,
            "phi_marker": first_bad.phi_marker,
            "chi_marker": first_bad.chi_marker,
        },
        "condition": (
            "sin(2*phi_lock)*(omega_lock + c_q*q + c_p*p) >= 0 and "
            "sin(2*chi_eb)*(delta_k_eb + c_phi*sin(phi_lock) + c_chi*q) >= 0"
        ),
    }


__all__ = [
    "WeakLegacyLockCoefficients",
    "WeakSubstrateAdmissibilityPoint",
    "legacy_admissibility_grid",
    "legacy_admissibility_point",
    "legacy_admissibility_summary",
    "legacy_lock_velocities",
    "monotone_contraction_markers",
]
