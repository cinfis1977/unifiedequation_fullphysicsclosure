from __future__ import annotations

from dataclasses import dataclass

import numpy as np

import weak_route_free_kernel_core_v1 as rf
from weak_route_free_exact_history_kernel_v1 import q_sector_history_system
from weak_route_free_physical_q_covariance_v1 import q_energy_matrix

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def q_stiffness_derivative(x: Array, dx_dL: Array, mu_w: float) -> Array:
    values = _f64(x).reshape(-1)[: rf.SUBSTRATE_DIM]
    velocity = _f64(dx_dL).reshape(-1)[: rf.SUBSTRATE_DIM]
    phi = float(values[2])
    chi = float(values[3])
    dphi = float(velocity[2])
    dchi = float(velocity[3])
    diag = np.zeros(rf.SUBSTRATE_DIM, dtype=np.float64)
    diag[2] = -float(mu_w) * np.sin(2.0 * phi) * dphi
    diag[3] = -float(mu_w) * np.sin(2.0 * chi) * dchi
    return np.diag(diag).astype(np.complex128)


def metric_differential_damping(kernel: rf.RouteFreeWeakKernel, k_dot: Array) -> Array:
    zero = np.zeros_like(kernel.K_QQ, dtype=np.complex128)
    return _hermitize(np.block([[-_c128(k_dot), zero], [zero, 2.0 * _hermitize(kernel.Gamma_Q)]]))


def metric_balance_from_kernel(kernel: rf.RouteFreeWeakKernel, k_dot: Array) -> Array:
    system = q_sector_history_system(kernel)
    class Carrier:
        def __init__(self, kernel_obj: rf.RouteFreeWeakKernel) -> None:
            self.kernel = kernel_obj

    energy = q_energy_matrix(Carrier(kernel))
    e_dot = _c128(np.block([[_c128(k_dot), np.zeros_like(kernel.K_QQ)], [np.zeros_like(kernel.K_QQ), np.zeros_like(kernel.M_Q)]]))
    return _hermitize(system.generator.conj().T @ energy + energy @ system.generator + e_dot)


@dataclass(frozen=True)
class RouteFreeEnergyPassivityPoint:
    L: float
    phi_lock: float
    chi_eb: float
    dphi_dL: float
    dchi_dL: float
    phi_contraction_marker: float
    chi_contraction_marker: float
    k_dot_max_eig: float
    gamma_min_eig: float
    metric_damping_min_eig: float
    metric_damping_max_eig: float
    analytic_balance_residual: float
    passive: bool


@dataclass(frozen=True)
class RouteFreeEnergyPassivityPath:
    points: tuple[RouteFreeEnergyPassivityPoint, ...]


def energy_passivity_point(
    *,
    L: float,
    kernel: rf.RouteFreeWeakKernel,
    x: Array,
    dx_dL: Array,
    mu_w: float,
    tol: float = 1.0e-12,
) -> RouteFreeEnergyPassivityPoint:
    values = _f64(x).reshape(-1)[: rf.SUBSTRATE_DIM]
    velocity = _f64(dx_dL).reshape(-1)[: rf.SUBSTRATE_DIM]
    phi = float(values[2])
    chi = float(values[3])
    dphi = float(velocity[2])
    dchi = float(velocity[3])
    k_dot = q_stiffness_derivative(values, velocity, float(mu_w))
    damping = metric_differential_damping(kernel, k_dot)
    damping_eigs = np.linalg.eigvalsh(damping).real
    k_dot_eigs = np.linalg.eigvalsh(_hermitize(k_dot)).real
    gamma_eigs = np.linalg.eigvalsh(_hermitize(kernel.Gamma_Q)).real
    balance = metric_balance_from_kernel(kernel, k_dot)
    residual = float(np.linalg.norm(_hermitize(balance + damping)))
    phi_marker = float(np.sin(2.0 * phi) * dphi)
    chi_marker = float(np.sin(2.0 * chi) * dchi)
    return RouteFreeEnergyPassivityPoint(
        L=float(L),
        phi_lock=phi,
        chi_eb=chi,
        dphi_dL=dphi,
        dchi_dL=dchi,
        phi_contraction_marker=phi_marker,
        chi_contraction_marker=chi_marker,
        k_dot_max_eig=float(np.max(k_dot_eigs)),
        gamma_min_eig=float(np.min(gamma_eigs)),
        metric_damping_min_eig=float(np.min(damping_eigs)),
        metric_damping_max_eig=float(np.max(damping_eigs)),
        analytic_balance_residual=residual,
        passive=bool(np.max(k_dot_eigs) <= tol and np.min(gamma_eigs) >= -tol and np.min(damping_eigs) >= -tol),
    )


def energy_passivity_path(
    *,
    kernels: tuple[rf.RouteFreeWeakKernel, ...],
    x_history: Array,
    dx_history: Array,
    L_grid: Array,
    mu_w: float,
    tol: float = 1.0e-12,
) -> RouteFreeEnergyPassivityPath:
    grid = _f64(L_grid).reshape(-1)
    x_arr = _f64(x_history)
    dx_arr = _f64(dx_history)
    if len(kernels) != grid.size or x_arr.shape[0] != grid.size or dx_arr.shape[0] != grid.size:
        raise ValueError("kernels, x_history, dx_history, and L_grid length mismatch")
    return RouteFreeEnergyPassivityPath(
        points=tuple(
            energy_passivity_point(
                L=float(L),
                kernel=kernel,
                x=x,
                dx_dL=dx,
                mu_w=float(mu_w),
                tol=tol,
            )
            for L, kernel, x, dx in zip(grid, kernels, x_arr, dx_arr)
        )
    )


def energy_passivity_summary(path: RouteFreeEnergyPassivityPath) -> dict[str, object]:
    if not path.points:
        raise ValueError("path must not be empty")
    kmax = np.asarray([point.k_dot_max_eig for point in path.points], dtype=float)
    gmin = np.asarray([point.gamma_min_eig for point in path.points], dtype=float)
    dmin = np.asarray([point.metric_damping_min_eig for point in path.points], dtype=float)
    dmax = np.asarray([point.metric_damping_max_eig for point in path.points], dtype=float)
    residual = np.asarray([point.analytic_balance_residual for point in path.points], dtype=float)
    phi_markers = np.asarray([point.phi_contraction_marker for point in path.points], dtype=float)
    chi_markers = np.asarray([point.chi_contraction_marker for point in path.points], dtype=float)
    return {
        "point_count": len(path.points),
        "all_points_passive": bool(all(point.passive for point in path.points)),
        "k_dot_max_eig_max": float(np.max(kmax)),
        "gamma_min_eig_min": float(np.min(gmin)),
        "metric_damping_min_eig_min": float(np.min(dmin)),
        "metric_damping_max_eig_max": float(np.max(dmax)),
        "analytic_balance_residual_max": float(np.max(residual)),
        "phi_contraction_marker_min": float(np.min(phi_markers)),
        "phi_contraction_marker_max": float(np.max(phi_markers)),
        "chi_contraction_marker_min": float(np.min(chi_markers)),
        "chi_contraction_marker_max": float(np.max(chi_markers)),
        "condition": "K_QQ_dot <= 0 and Gamma_Q >= 0, equivalently sin(2*phi_lock)*dphi/dL >= 0 and sin(2*chi_eb)*dchi/dL >= 0 for the active diagonal feature metric.",
    }


__all__ = [
    "RouteFreeEnergyPassivityPath",
    "RouteFreeEnergyPassivityPoint",
    "energy_passivity_path",
    "energy_passivity_point",
    "energy_passivity_summary",
    "metric_balance_from_kernel",
    "metric_differential_damping",
    "q_stiffness_derivative",
]
