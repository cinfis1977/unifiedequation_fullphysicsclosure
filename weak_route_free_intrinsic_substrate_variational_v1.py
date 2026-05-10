from __future__ import annotations

import numpy as np

from weak_route_free_intrinsic_substrate_dynamics_v1 import (
    RouteFreeIntrinsicSubstrateParams,
    intrinsic_lock_mobility,
    intrinsic_lock_rhs,
)

Array = np.ndarray


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


def lock_feature_potential(theta: float) -> float:
    return float(np.cos(float(theta)) ** 2)


def lock_feature_gradient(theta: float) -> float:
    return float(-np.sin(2.0 * float(theta)))


def variational_lock_rhs(theta: float, mobility: float) -> float:
    return float(-float(mobility) * lock_feature_gradient(float(theta)))


def lock_potential_derivative(theta: float, theta_prime: float) -> float:
    return float(lock_feature_gradient(float(theta)) * float(theta_prime))


def variational_identity_at_state(
    x: Array,
    params: RouteFreeIntrinsicSubstrateParams = RouteFreeIntrinsicSubstrateParams(),
) -> dict[str, float | bool]:
    values = _f64(x).reshape(-1)[:5]
    phi = float(values[2])
    chi = float(values[3])
    mobility = intrinsic_lock_mobility(values, params)
    dphi, dchi = intrinsic_lock_rhs(values, params)
    dphi_var = variational_lock_rhs(phi, mobility)
    dchi_var = variational_lock_rhs(chi, mobility)
    phi_vdot = lock_potential_derivative(phi, dphi)
    chi_vdot = lock_potential_derivative(chi, dchi)
    phi_expected = -mobility * (np.sin(2.0 * phi) ** 2)
    chi_expected = -mobility * (np.sin(2.0 * chi) ** 2)
    return {
        "mobility": mobility,
        "dphi_rhs": dphi,
        "dchi_rhs": dchi,
        "dphi_variational_rhs": dphi_var,
        "dchi_variational_rhs": dchi_var,
        "phi_rhs_residual": float(abs(dphi - dphi_var)),
        "chi_rhs_residual": float(abs(dchi - dchi_var)),
        "phi_potential_derivative": phi_vdot,
        "chi_potential_derivative": chi_vdot,
        "phi_potential_derivative_expected": float(phi_expected),
        "chi_potential_derivative_expected": float(chi_expected),
        "phi_potential_residual": float(abs(phi_vdot - phi_expected)),
        "chi_potential_residual": float(abs(chi_vdot - chi_expected)),
        "energy_contracting": bool(phi_vdot <= 1.0e-12 and chi_vdot <= 1.0e-12),
    }


def variational_identity_grid(
    *,
    q_values: Array,
    p_values: Array,
    phi_values: Array,
    chi_values: Array,
    xi_values: Array,
    params: RouteFreeIntrinsicSubstrateParams = RouteFreeIntrinsicSubstrateParams(),
) -> dict[str, object]:
    rhs_residuals: list[float] = []
    potential_residuals: list[float] = []
    potential_derivs: list[float] = []
    mobilities: list[float] = []
    for q in _f64(q_values).reshape(-1):
        for p in _f64(p_values).reshape(-1):
            for phi in _f64(phi_values).reshape(-1):
                for chi in _f64(chi_values).reshape(-1):
                    for xi in _f64(xi_values).reshape(-1):
                        row = variational_identity_at_state(_f64([q, p, phi, chi, xi]), params)
                        rhs_residuals.extend([float(row["phi_rhs_residual"]), float(row["chi_rhs_residual"])])
                        potential_residuals.extend(
                            [float(row["phi_potential_residual"]), float(row["chi_potential_residual"])]
                        )
                        potential_derivs.extend(
                            [float(row["phi_potential_derivative"]), float(row["chi_potential_derivative"])]
                        )
                        mobilities.append(float(row["mobility"]))
    rhs_res = np.asarray(rhs_residuals, dtype=float)
    pot_res = np.asarray(potential_residuals, dtype=float)
    pot_deriv = np.asarray(potential_derivs, dtype=float)
    mobility_arr = np.asarray(mobilities, dtype=float)
    return {
        "state_count": int(mobility_arr.size),
        "identity_count": int(rhs_res.size),
        "mobility_min": float(np.min(mobility_arr)),
        "mobility_max": float(np.max(mobility_arr)),
        "max_rhs_residual": float(np.max(rhs_res)),
        "max_potential_identity_residual": float(np.max(pot_res)),
        "potential_derivative_max": float(np.max(pot_deriv)),
        "potential_derivative_min": float(np.min(pot_deriv)),
        "all_potential_derivatives_nonpositive": bool(np.max(pot_deriv) <= 1.0e-12),
        "potential": "V_lock(theta) = cos(theta)^2",
        "flow": "theta_prime = -m(x) grad V_lock(theta) = m(x) sin(2 theta)",
    }


__all__ = [
    "lock_feature_gradient",
    "lock_feature_potential",
    "lock_potential_derivative",
    "variational_identity_at_state",
    "variational_identity_grid",
    "variational_lock_rhs",
]
