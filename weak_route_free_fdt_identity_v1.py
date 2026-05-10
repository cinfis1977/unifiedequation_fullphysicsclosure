from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeBridgeState
from weak_route_free_exact_history_kernel_v1 import edge_mode_matrix, q_sector_history_system
from weak_route_free_physical_q_covariance_v1 import q_energy_covariance

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def _matrix_exp_eig(a: Array, t: float) -> Array:
    vals, vecs = np.linalg.eig(_c128(a))
    inv_vecs = np.linalg.inv(vecs)
    return _c128(vecs @ np.diag(np.exp(vals * float(t))) @ inv_vecs)


def _matrix_exp_bin_integral(a: Array, lo: float, hi: float) -> Array:
    a_arr = _c128(a)
    delta = _matrix_exp_eig(a_arr, float(hi)) - _matrix_exp_eig(a_arr, float(lo))
    return _c128(np.linalg.solve(a_arr, delta))


def q_poisson_matrix(state: RouteFreeBridgeState) -> Array:
    kernel = state.kernel
    m_inv = np.linalg.inv(_c128(kernel.M_Q))
    n_q = kernel.M_Q.shape[0]
    zero = np.zeros((n_q, n_q), dtype=np.complex128)
    return _c128(np.block([[zero, m_inv], [-m_inv, zero]]))


@dataclass(frozen=True)
class RouteFreeFDTIdentity:
    ops: tuple[Array, ...]
    input_modes: Array
    output_modes: Array
    poisson_matrix: Array
    physical_covariance: Array
    port_adjoint_residual: Array
    covariance_generator_residual: Array
    response_bins: tuple[Array, ...]
    correlation_points: tuple[Array, ...]
    bin_identity_residuals: tuple[Array, ...]


def fdt_correlation_point(
    state: RouteFreeBridgeState,
    ops: tuple[Array, ...],
    *,
    t: float,
) -> Array:
    system = q_sector_history_system(state.kernel)
    v = edge_mode_matrix(tuple(_c128(op) for op in ops))
    output_modes = _c128(v.conj().T @ system.output_map)
    covariance = q_energy_covariance(state)
    return _c128(output_modes @ _matrix_exp_eig(system.generator, float(t)) @ covariance @ output_modes.conj().T)


def fdt_response_bin(
    state: RouteFreeBridgeState,
    ops: tuple[Array, ...],
    *,
    lo: float,
    hi: float,
) -> Array:
    system = q_sector_history_system(state.kernel)
    v = edge_mode_matrix(tuple(_c128(op) for op in ops))
    input_modes = _c128(system.input_map @ v)
    output_modes = _c128(v.conj().T @ system.output_map)
    integral = _matrix_exp_bin_integral(system.generator, float(lo), float(hi))
    return _c128(output_modes @ integral @ input_modes)


def fdt_identity_history(
    state: RouteFreeBridgeState,
    ops: tuple[Array, ...],
    *,
    dL: float,
    max_lags: int,
) -> RouteFreeFDTIdentity:
    system = q_sector_history_system(state.kernel)
    ops_tuple = tuple(_c128(op) for op in ops)
    v = edge_mode_matrix(ops_tuple)
    input_modes = _c128(system.input_map @ v)
    output_modes = _c128(v.conj().T @ system.output_map)
    covariance = q_energy_covariance(state)
    poisson = q_poisson_matrix(state)
    output_adjoint = _c128(output_modes.conj().T)
    port_residual = _c128(input_modes + poisson @ output_adjoint)
    covariance_generator_residual = _c128(system.generator @ covariance @ output_adjoint - poisson @ output_adjoint)
    lag_count = max(int(max_lags), 0) + 1
    step = max(float(dL), 1.0e-12)
    points = tuple(fdt_correlation_point(state, ops_tuple, t=step * lag) for lag in range(lag_count + 1))
    bins = tuple(
        fdt_response_bin(state, ops_tuple, lo=step * lag, hi=step * (lag + 1)) for lag in range(lag_count)
    )
    residuals = tuple(_c128(bins[lag] - (points[lag] - points[lag + 1])) for lag in range(lag_count))
    return RouteFreeFDTIdentity(
        ops=ops_tuple,
        input_modes=input_modes,
        output_modes=output_modes,
        poisson_matrix=poisson,
        physical_covariance=_c128(covariance),
        port_adjoint_residual=port_residual,
        covariance_generator_residual=covariance_generator_residual,
        response_bins=bins,
        correlation_points=points,
        bin_identity_residuals=residuals,
    )


def fdt_identity_summary(identity: RouteFreeFDTIdentity) -> dict[str, object]:
    bin_norm = float(np.sqrt(sum(float(np.linalg.norm(bin_) ** 2) for bin_ in identity.response_bins)))
    residual_norm = float(
        np.sqrt(sum(float(np.linalg.norm(residual) ** 2) for residual in identity.bin_identity_residuals))
    )
    corr0 = _hermitize(identity.correlation_points[0])
    return {
        "port_adjoint_residual_norm": float(np.linalg.norm(identity.port_adjoint_residual)),
        "covariance_generator_residual_norm": float(np.linalg.norm(identity.covariance_generator_residual)),
        "response_history_norm": bin_norm,
        "bin_identity_residual_norm": residual_norm,
        "bin_identity_relative_residual": residual_norm / max(bin_norm, 1.0e-300),
        "correlation_lag0_min_eig": float(np.min(np.linalg.eigvalsh(corr0)).real),
        "correlation_lag0_norm": float(np.linalg.norm(identity.correlation_points[0])),
        "lag_count": len(identity.response_bins),
    }


__all__ = [
    "RouteFreeFDTIdentity",
    "fdt_correlation_point",
    "fdt_identity_history",
    "fdt_identity_summary",
    "fdt_response_bin",
    "q_poisson_matrix",
]
