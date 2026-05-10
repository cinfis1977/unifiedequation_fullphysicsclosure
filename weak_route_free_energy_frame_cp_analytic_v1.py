from __future__ import annotations

from typing import Protocol

import numpy as np

from weak_route_free_cp_dilation_v1 import collapse_operators_from_damping
from weak_route_free_energy_frame_cp_v1 import RouteFreeEnergyFramePoint
from weak_route_free_exact_history_kernel_v1 import edge_mode_matrix, q_sector_history_system
from weak_route_free_kernel_core_v1 import RouteFreeWeakKernel
from weak_route_free_physical_q_covariance_v1 import q_energy_covariance, q_energy_matrix

Array = np.ndarray


class RouteFreeKernelCarrier(Protocol):
    kernel: RouteFreeWeakKernel


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def analytic_energy_sqrt_inverse_derivative(
    x: Array,
    dx_dL: Array,
    *,
    mu_w: float,
) -> tuple[Array, Array, Array]:
    x_arr = _f64(x).reshape(-1)
    dx = _f64(dx_dL).reshape(-1)
    if x_arr.size < 5 or dx.size < 5:
        raise ValueError("x and dx_dL must have at least five substrate coordinates")
    phi = float(x_arr[2])
    chi = float(x_arr[3])
    dphi = float(dx[2])
    dchi = float(dx[3])
    mu = float(mu_w)
    if mu <= 0.0:
        raise ValueError("mu_w must be positive")
    e_diag = np.asarray(
        [
            2.0 * mu,
            2.0 * mu,
            mu * (1.0 + np.cos(phi) ** 2),
            mu * (1.0 + np.cos(chi) ** 2),
            2.0 * mu,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
        ],
        dtype=np.float64,
    )
    de_diag = np.zeros_like(e_diag)
    de_diag[2] = -mu * np.sin(2.0 * phi) * dphi
    de_diag[3] = -mu * np.sin(2.0 * chi) * dchi
    sqrt_diag = np.sqrt(e_diag)
    inv_sqrt_diag = 1.0 / sqrt_diag
    deriv_diag = 0.5 * de_diag / sqrt_diag
    return (
        np.diag(sqrt_diag).astype(np.complex128),
        np.diag(inv_sqrt_diag).astype(np.complex128),
        np.diag(deriv_diag).astype(np.complex128),
    )


def analytic_energy_frame_points(
    states: tuple[RouteFreeKernelCarrier, ...],
    ops: tuple[Array, ...],
    *,
    L_grid: Array,
    x_history: Array,
    dx_history: Array,
    mu_w: float,
    tol: float = 1.0e-12,
) -> tuple[RouteFreeEnergyFramePoint, ...]:
    grid = _f64(L_grid).reshape(-1)
    x_hist = _f64(x_history)
    dx_hist = _f64(dx_history)
    if len(states) != grid.size:
        raise ValueError("states and L_grid length mismatch")
    if x_hist.shape[0] != grid.size or dx_hist.shape[0] != grid.size:
        raise ValueError("x_history, dx_history, and L_grid length mismatch")
    v = edge_mode_matrix(tuple(_c128(op) for op in ops))
    points: list[RouteFreeEnergyFramePoint] = []
    for idx, (state, L) in enumerate(zip(states, grid)):
        original = q_sector_history_system(state.kernel)
        energy = q_energy_matrix(state)
        sqrt_e, inv_sqrt_e, sqrt_deriv = analytic_energy_sqrt_inverse_derivative(
            x_hist[idx],
            dx_hist[idx],
            mu_w=float(mu_w),
        )
        sqrt_residual = float(np.linalg.norm(sqrt_e @ sqrt_e - energy))
        if sqrt_residual > max(float(tol) * 100.0, 1.0e-10):
            raise RuntimeError(f"analytic energy sqrt mismatch at index {idx}: {sqrt_residual}")
        original_output = _c128(v.conj().T @ original.output_map)
        original_covariance = _c128(q_energy_covariance(state))
        bare = _c128(sqrt_e @ original.generator @ inv_sqrt_e)
        energy_output = _c128(v.conj().T @ original.output_map @ inv_sqrt_e)
        gauge = _c128(sqrt_deriv @ inv_sqrt_e)
        full = _c128(bare + gauge)
        h_aux = _hermitize(0.5j * (full - full.conj().T))
        damping = _hermitize(-(full + full.conj().T))
        damping_eigs = np.linalg.eigvalsh(damping).real
        spectral = np.linalg.eigvals(full)
        collapses = collapse_operators_from_damping(damping, tol=tol) if float(np.min(damping_eigs)) >= -tol else ()
        recon = np.zeros_like(damping, dtype=np.complex128)
        for collapse in collapses:
            row = _c128(collapse)[0, 1:]
            recon = recon + np.outer(row.conj(), row)
        recon_error = float(np.linalg.norm(recon - damping)) if collapses else float("nan")
        points.append(
            RouteFreeEnergyFramePoint(
                L=float(L),
                original_generator=_c128(original.generator),
                original_output_modes=original_output,
                original_covariance=original_covariance,
                energy_metric=_c128(energy),
                sqrt_energy=_c128(sqrt_e),
                inv_sqrt_energy=_c128(inv_sqrt_e),
                bare_energy_generator=bare,
                energy_gauge=gauge,
                full_energy_generator=full,
                energy_output_modes=energy_output,
                h_aux=_c128(h_aux),
                damping_matrix=_c128(damping),
                damping_min_eig=float(np.min(damping_eigs)),
                damping_max_eig=float(np.max(damping_eigs)),
                spectral_abscissa=float(np.max(spectral.real)),
                collapse_count=len(collapses),
                collapse_reconstruction_error=recon_error,
            )
        )
    return tuple(points)


__all__ = [
    "analytic_energy_frame_points",
    "analytic_energy_sqrt_inverse_derivative",
]
