from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeBridgeState
from weak_route_free_enlarged_cp_dynamics_v1 import (
    aux_lowering_from_mode,
    auxiliary_density_from_covariance,
    lindblad_liouvillian_matrix,
)
from weak_route_free_physical_q_covariance_v1 import (
    contractive_physical_covariance,
    physical_force_noise_history,
    physical_q_covariance,
)
from weak_route_free_response_noise_split_v1 import response_noise_ports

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


def _matrix_exp_bin_integral_eig(a: Array, lo: float, hi: float) -> Array:
    vals, vecs = np.linalg.eig(_c128(a))
    inv_vecs = np.linalg.inv(vecs)
    weights: list[complex] = []
    for val in vals:
        if abs(complex(val)) <= 1.0e-12:
            weights.append(complex(float(hi) - float(lo)))
        else:
            weights.append(complex((np.exp(val * float(hi)) - np.exp(val * float(lo))) / val))
    return _c128(vecs @ np.diag(weights) @ inv_vecs)


@dataclass(frozen=True)
class RouteFreeAuxiliaryCorrelationReproduction:
    target_bins: tuple[Array, ...]
    direct_unscaled_bins: tuple[Array, ...]
    direct_scaled_bins: tuple[Array, ...]
    regression_unscaled_bins: tuple[Array, ...]
    regression_scaled_bins: tuple[Array, ...]
    covariance_trace: float
    covariance_min_eig: float
    auxiliary_density: Array
    bath_ops_unscaled: tuple[Array, ...]
    bath_ops_scaled: tuple[Array, ...]


def _direct_correlation_bin(
    generator: Array,
    force_output_modes: Array,
    covariance: Array,
    *,
    dL: float,
    lag_index: int,
    scale: float,
) -> Array:
    step = max(float(dL), 1.0e-12)
    lag = max(int(lag_index), 0)
    integral = _matrix_exp_bin_integral_eig(
        generator,
        float(lag) * step,
        float(lag + 1) * step,
    )
    c = float(scale) * _c128(force_output_modes)
    return _c128(c @ integral @ _c128(covariance) @ c.conj().T)


def _auxiliary_liouvillian(system: object) -> Array:
    return lindblad_liouvillian_matrix(system.auxiliary_hamiltonian, tuple(_c128(op) for op in system.collapse_ops))


def _regression_correlation_bin(
    liouvillian: Array,
    rho_aux: Array,
    bath_ops: tuple[Array, ...],
    *,
    dL: float,
    lag_index: int,
) -> Array:
    step = max(float(dL), 1.0e-12)
    lag = max(int(lag_index), 0)
    integral = _matrix_exp_bin_integral_eig(liouvillian, float(lag) * step, float(lag + 1) * step)
    n_op = len(bath_ops)
    out = np.zeros((n_op, n_op), dtype=np.complex128)
    for i, op_i in enumerate(bath_ops):
        b_i = _c128(op_i)
        for j, op_j in enumerate(bath_ops):
            initial = _c128(rho_aux @ _c128(op_j).conj().T)
            evolved_vec = integral @ initial.reshape(-1, order="F")
            evolved = evolved_vec.reshape(initial.shape, order="F")
            out[i, j] = np.trace(b_i @ evolved)
    return _c128(out)


def auxiliary_correlation_reproduction(
    state: RouteFreeBridgeState,
    ops: tuple[Array, ...],
    *,
    dL: float,
    max_lags: int,
) -> RouteFreeAuxiliaryCorrelationReproduction:
    target_history = physical_force_noise_history(state, ops, dL=float(dL), max_lags=int(max_lags))
    ports = response_noise_ports(state, ops)
    physical = physical_q_covariance(state)
    cov_tilde = contractive_physical_covariance(ports, physical)
    cov_trace = float(np.trace(_hermitize(cov_tilde)).real)
    if cov_trace <= 0.0:
        raise ValueError("physical covariance trace must be positive")
    rho_aux = auxiliary_density_from_covariance(cov_tilde)
    scale = float(np.sqrt(cov_trace))
    bath_ops_unscaled = tuple(aux_lowering_from_mode(row) for row in ports.force_output_modes)
    bath_ops_scaled = tuple(aux_lowering_from_mode(scale * row) for row in ports.force_output_modes)
    liouv = _auxiliary_liouvillian(ports.system)
    lag_count = max(int(max_lags), 0) + 1
    direct_unscaled = tuple(
        _direct_correlation_bin(
            ports.system.generator,
            ports.force_output_modes,
            cov_tilde / cov_trace,
            dL=float(dL),
            lag_index=lag,
            scale=1.0,
        )
        for lag in range(lag_count)
    )
    direct_scaled = tuple(
        _direct_correlation_bin(
            ports.system.generator,
            ports.force_output_modes,
            cov_tilde / cov_trace,
            dL=float(dL),
            lag_index=lag,
            scale=scale,
        )
        for lag in range(lag_count)
    )
    regression_unscaled = tuple(
        _regression_correlation_bin(liouv, rho_aux, bath_ops_unscaled, dL=float(dL), lag_index=lag)
        for lag in range(lag_count)
    )
    regression_scaled = tuple(
        _regression_correlation_bin(liouv, rho_aux, bath_ops_scaled, dL=float(dL), lag_index=lag)
        for lag in range(lag_count)
    )
    return RouteFreeAuxiliaryCorrelationReproduction(
        target_bins=tuple(_c128(bin_) for bin_ in target_history.force_noise_bins),
        direct_unscaled_bins=direct_unscaled,
        direct_scaled_bins=direct_scaled,
        regression_unscaled_bins=regression_unscaled,
        regression_scaled_bins=regression_scaled,
        covariance_trace=cov_trace,
        covariance_min_eig=float(np.min(np.linalg.eigvalsh(_hermitize(cov_tilde))).real),
        auxiliary_density=_c128(rho_aux),
        bath_ops_unscaled=bath_ops_unscaled,
        bath_ops_scaled=bath_ops_scaled,
    )


def _history_norm(values: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(value) ** 2) for value in values)))


def _residual_norm(lhs: tuple[Array, ...], rhs: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(_c128(a) - _c128(b)) ** 2) for a, b in zip(lhs, rhs))))


def auxiliary_correlation_reproduction_summary(result: RouteFreeAuxiliaryCorrelationReproduction) -> dict[str, object]:
    target_norm = _history_norm(result.target_bins)
    direct_unscaled_residual = _residual_norm(result.direct_unscaled_bins, result.target_bins)
    direct_scaled_residual = _residual_norm(result.direct_scaled_bins, result.target_bins)
    regression_unscaled_residual = _residual_norm(result.regression_unscaled_bins, result.target_bins)
    regression_scaled_residual = _residual_norm(result.regression_scaled_bins, result.target_bins)
    direct_regression_scaled_residual = _residual_norm(result.direct_scaled_bins, result.regression_scaled_bins)
    return {
        "covariance_trace": float(result.covariance_trace),
        "covariance_min_eig": float(result.covariance_min_eig),
        "target_history_norm": target_norm,
        "direct_unscaled_relative_residual": direct_unscaled_residual / max(target_norm, 1.0e-300),
        "direct_scaled_relative_residual": direct_scaled_residual / max(target_norm, 1.0e-300),
        "regression_unscaled_relative_residual": regression_unscaled_residual / max(target_norm, 1.0e-300),
        "regression_scaled_relative_residual": regression_scaled_residual / max(target_norm, 1.0e-300),
        "direct_regression_scaled_relative_residual": direct_regression_scaled_residual / max(target_norm, 1.0e-300),
        "target_lag0_norm": float(np.linalg.norm(result.target_bins[0])),
        "direct_unscaled_lag0_norm": float(np.linalg.norm(result.direct_unscaled_bins[0])),
        "direct_scaled_lag0_norm": float(np.linalg.norm(result.direct_scaled_bins[0])),
        "regression_unscaled_lag0_norm": float(np.linalg.norm(result.regression_unscaled_bins[0])),
        "regression_scaled_lag0_norm": float(np.linalg.norm(result.regression_scaled_bins[0])),
    }


__all__ = [
    "RouteFreeAuxiliaryCorrelationReproduction",
    "auxiliary_correlation_reproduction",
    "auxiliary_correlation_reproduction_summary",
]
