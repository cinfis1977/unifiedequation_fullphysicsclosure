from __future__ import annotations

from dataclasses import dataclass
from typing import Protocol

import numpy as np

from weak_route_free_cp_correlation_kernel_v1 import block_toeplitz_from_lags, min_block_toeplitz_eig
from weak_route_free_exact_history_kernel_v1 import RouteFreeQSectorHistorySystem, q_sector_history_system
from weak_route_free_response_noise_split_v1 import RouteFreeResponseNoisePorts, response_noise_ports
from weak_route_free_kernel_core_v1 import RouteFreeWeakKernel

Array = np.ndarray


class RouteFreeKernelCarrier(Protocol):
    kernel: RouteFreeWeakKernel


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def _matrix_exp_eig(a: Array, t: float) -> Array:
    vals, vecs = np.linalg.eig(_c128(a))
    inv_vecs = np.linalg.inv(vecs)
    return _c128(vecs @ np.diag(np.exp(vals * float(t))) @ inv_vecs)


def _matrix_exp_bin_integral_right(a: Array, covariance: Array, lo: float, hi: float) -> Array:
    a_arr = _c128(a)
    cov = _c128(covariance)
    delta = _matrix_exp_eig(a_arr, float(hi)) - _matrix_exp_eig(a_arr, float(lo))
    return _c128(np.linalg.solve(a_arr, delta @ cov))


@dataclass(frozen=True)
class RouteFreePhysicalQCovariance:
    system: RouteFreeQSectorHistorySystem
    energy_matrix: Array
    covariance: Array
    langevin_noise: Array
    expected_langevin_noise: Array


@dataclass(frozen=True)
class RouteFreePhysicalNoiseHistory:
    ports: RouteFreeResponseNoisePorts
    physical_covariance: RouteFreePhysicalQCovariance
    contractive_covariance: Array
    force_noise_bins: tuple[Array, ...]


def q_energy_matrix(state: RouteFreeKernelCarrier) -> Array:
    kernel = state.kernel
    zero = np.zeros_like(kernel.K_QQ, dtype=np.complex128)
    return _hermitize(np.block([[kernel.K_QQ, zero], [zero, kernel.M_Q]]))


def q_energy_covariance(state: RouteFreeKernelCarrier) -> Array:
    return _hermitize(np.linalg.inv(q_energy_matrix(state)))


def q_langevin_noise_from_covariance(system: RouteFreeQSectorHistorySystem, covariance: Array) -> Array:
    a = _c128(system.generator)
    s = _hermitize(covariance)
    return _hermitize(-(a @ s + s @ a.conj().T))


def expected_q_langevin_noise(state: RouteFreeKernelCarrier) -> Array:
    kernel = state.kernel
    n_q = kernel.M_Q.shape[0]
    zero = np.zeros((n_q, n_q), dtype=np.complex128)
    m_inv = np.linalg.inv(_c128(kernel.M_Q))
    lower = _hermitize(2.0 * m_inv @ _hermitize(kernel.Gamma_Q) @ m_inv.conj().T)
    return _hermitize(np.block([[zero, zero], [zero, lower]]))


def physical_q_covariance(state: RouteFreeKernelCarrier) -> RouteFreePhysicalQCovariance:
    system = q_sector_history_system(state.kernel)
    energy = q_energy_matrix(state)
    covariance = q_energy_covariance(state)
    noise = q_langevin_noise_from_covariance(system, covariance)
    expected_noise = expected_q_langevin_noise(state)
    return RouteFreePhysicalQCovariance(
        system=system,
        energy_matrix=_c128(energy),
        covariance=_c128(covariance),
        langevin_noise=_c128(noise),
        expected_langevin_noise=_c128(expected_noise),
    )


def contractive_physical_covariance(ports: RouteFreeResponseNoisePorts, covariance: RouteFreePhysicalQCovariance) -> Array:
    return _hermitize(ports.system.sqrt_metric @ covariance.covariance @ ports.system.sqrt_metric.conj().T)


def physical_force_noise_bin(
    ports: RouteFreeResponseNoisePorts,
    contractive_covariance: Array,
    *,
    dL: float,
    lag_index: int,
) -> Array:
    step = max(float(dL), 1.0e-12)
    lag = max(int(lag_index), 0)
    integral = _matrix_exp_bin_integral_right(
        ports.system.generator,
        contractive_covariance,
        float(lag) * step,
        float(lag + 1) * step,
    )
    return _c128(ports.force_output_modes @ integral @ ports.force_output_modes.conj().T)


def physical_force_noise_history(
    state: RouteFreeKernelCarrier,
    ops: tuple[Array, ...],
    *,
    dL: float,
    max_lags: int,
) -> RouteFreePhysicalNoiseHistory:
    ports = response_noise_ports(state, ops)
    physical = physical_q_covariance(state)
    cov_tilde = contractive_physical_covariance(ports, physical)
    lag_count = max(int(max_lags), 0) + 1
    bins = tuple(
        physical_force_noise_bin(ports, cov_tilde, dL=float(dL), lag_index=lag) for lag in range(lag_count)
    )
    return RouteFreePhysicalNoiseHistory(
        ports=ports,
        physical_covariance=physical,
        contractive_covariance=_c128(cov_tilde),
        force_noise_bins=bins,
    )


def physical_noise_history_summary(history: RouteFreePhysicalNoiseHistory) -> dict[str, object]:
    bins = history.force_noise_bins
    if not bins:
        return {
            "lag0_norm": 0.0,
            "lag_last_norm": 0.0,
            "lag0_hermitian_min_eig": 0.0,
            "block_toeplitz_min_eig": 0.0,
            "block_toeplitz_shape": [0, 0],
        }
    return {
        "lag0_norm": float(np.linalg.norm(bins[0])),
        "lag_last_norm": float(np.linalg.norm(bins[-1])),
        "lag0_hermitian_min_eig": float(np.min(np.linalg.eigvalsh(_hermitize(bins[0]))).real),
        "block_toeplitz_min_eig": min_block_toeplitz_eig(list(bins)),
        "block_toeplitz_shape": list(block_toeplitz_from_lags(list(bins)).shape),
    }


__all__ = [
    "RouteFreePhysicalNoiseHistory",
    "RouteFreePhysicalQCovariance",
    "contractive_physical_covariance",
    "expected_q_langevin_noise",
    "physical_force_noise_bin",
    "physical_force_noise_history",
    "physical_noise_history_summary",
    "physical_q_covariance",
    "q_energy_covariance",
    "q_energy_matrix",
    "q_langevin_noise_from_covariance",
]
