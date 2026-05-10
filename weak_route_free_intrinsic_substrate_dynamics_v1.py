from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np

Array = np.ndarray
ScalarFn = Callable[[float], float]


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


@dataclass(frozen=True)
class RouteFreeIntrinsicSubstrateParams:
    mu_w: float = 2.5e-3
    zeta: float = 0.05
    omega0: float = 0.05
    drive_amplitude: float = 0.002
    ell_ord: float = 50.0
    c_xi: float = 0.05

    def __post_init__(self) -> None:
        if self.mu_w <= 0.0:
            raise ValueError("mu_w must be positive")
        if self.zeta < 0.0 or self.omega0 < 0.0:
            raise ValueError("zeta and omega0 must be nonnegative")
        if self.ell_ord <= 0.0:
            raise ValueError("ell_ord must be positive")


def intrinsic_lock_mobility(x: Array, params: RouteFreeIntrinsicSubstrateParams) -> float:
    q, p, _phi_lock, _chi_eb, xi_ord = map(float, _f64(x).reshape(-1)[:5])
    return float(params.mu_w * (1.0 + q * q + p * p + (xi_ord - 1.0) * (xi_ord - 1.0)))


def intrinsic_lock_rhs(x: Array, params: RouteFreeIntrinsicSubstrateParams) -> tuple[float, float]:
    _q, _p, phi_lock, chi_eb, _xi_ord = map(float, _f64(x).reshape(-1)[:5])
    mobility = intrinsic_lock_mobility(x, params)
    return (
        float(mobility * np.sin(2.0 * phi_lock)),
        float(mobility * np.sin(2.0 * chi_eb)),
    )


def intrinsic_substrate_rhs(
    L: float,
    x: Array,
    params: RouteFreeIntrinsicSubstrateParams = RouteFreeIntrinsicSubstrateParams(),
    *,
    drive_profile: ScalarFn | None = None,
    xi_target_profile: ScalarFn | None = None,
) -> Array:
    q, p, _phi_lock, _chi_eb, xi_ord = map(float, _f64(x).reshape(-1)[:5])
    drive = float(np.sin(0.01 * float(L)) if drive_profile is None else drive_profile(float(L)))
    xi_target = float(1.0 if xi_target_profile is None else xi_target_profile(float(L)))

    dq = p
    dp = -2.0 * params.zeta * params.omega0 * p - (params.omega0 * params.omega0) * q
    dp += params.drive_amplitude * drive
    dphi, dchi = intrinsic_lock_rhs(x, params)
    dxi = (xi_target - xi_ord) / params.ell_ord + params.c_xi * np.tanh(q)
    return _f64([dq, dp, dphi, dchi, dxi])


def monotone_contraction_markers(
    x: Array,
    params: RouteFreeIntrinsicSubstrateParams = RouteFreeIntrinsicSubstrateParams(),
) -> tuple[float, float]:
    _q, _p, phi_lock, chi_eb, _xi_ord = map(float, _f64(x).reshape(-1)[:5])
    dphi, dchi = intrinsic_lock_rhs(x, params)
    return (
        float(np.sin(2.0 * phi_lock) * dphi),
        float(np.sin(2.0 * chi_eb) * dchi),
    )


def intrinsic_lock_energy_derivatives(
    x: Array,
    params: RouteFreeIntrinsicSubstrateParams = RouteFreeIntrinsicSubstrateParams(),
) -> tuple[float, float]:
    phi_marker, chi_marker = monotone_contraction_markers(x, params)
    return -phi_marker, -chi_marker


def intrinsic_admissibility_grid(
    *,
    q_values: Array,
    p_values: Array,
    phi_values: Array,
    chi_values: Array,
    xi_values: Array,
    params: RouteFreeIntrinsicSubstrateParams = RouteFreeIntrinsicSubstrateParams(),
    tol: float = 1.0e-12,
) -> dict[str, object]:
    phi_markers: list[float] = []
    chi_markers: list[float] = []
    phi_energy_derivs: list[float] = []
    chi_energy_derivs: list[float] = []
    for q in _f64(q_values).reshape(-1):
        for p in _f64(p_values).reshape(-1):
            for phi in _f64(phi_values).reshape(-1):
                for chi in _f64(chi_values).reshape(-1):
                    for xi in _f64(xi_values).reshape(-1):
                        x = _f64([q, p, phi, chi, xi])
                        phi_marker, chi_marker = monotone_contraction_markers(x, params)
                        phi_dot_energy, chi_dot_energy = intrinsic_lock_energy_derivatives(x, params)
                        phi_markers.append(phi_marker)
                        chi_markers.append(chi_marker)
                        phi_energy_derivs.append(phi_dot_energy)
                        chi_energy_derivs.append(chi_dot_energy)
    phi_arr = np.asarray(phi_markers, dtype=float)
    chi_arr = np.asarray(chi_markers, dtype=float)
    phi_e = np.asarray(phi_energy_derivs, dtype=float)
    chi_e = np.asarray(chi_energy_derivs, dtype=float)
    admissible = np.logical_and(phi_arr >= -float(tol), chi_arr >= -float(tol))
    energy_contracting = np.logical_and(phi_e <= float(tol), chi_e <= float(tol))
    return {
        "point_count": int(phi_arr.size),
        "all_points_admissible": bool(np.all(admissible)),
        "all_points_energy_contracting": bool(np.all(energy_contracting)),
        "phi_marker_min": float(np.min(phi_arr)),
        "phi_marker_max": float(np.max(phi_arr)),
        "chi_marker_min": float(np.min(chi_arr)),
        "chi_marker_max": float(np.max(chi_arr)),
        "phi_energy_derivative_max": float(np.max(phi_e)),
        "chi_energy_derivative_max": float(np.max(chi_e)),
        "lock_mobility_rule": "mu_w * (1 + q^2 + p^2 + (xi_ord - 1)^2)",
        "lock_rhs_rule": "theta_prime = mobility * sin(2*theta)",
    }


__all__ = [
    "RouteFreeIntrinsicSubstrateParams",
    "intrinsic_admissibility_grid",
    "intrinsic_lock_energy_derivatives",
    "intrinsic_lock_mobility",
    "intrinsic_lock_rhs",
    "intrinsic_substrate_rhs",
    "monotone_contraction_markers",
]
