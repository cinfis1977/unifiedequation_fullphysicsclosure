from __future__ import annotations

from dataclasses import dataclass
from typing import Protocol

import numpy as np

from weak_route_free_cp_correlation_kernel_v1 import block_toeplitz_from_lags, min_block_toeplitz_eig
from weak_route_free_cp_dilation_v1 import (
    RouteFreeContractiveHistorySystem,
    contractive_history_system_from_kernel,
)
from weak_route_free_exact_history_kernel_v1 import edge_mode_matrix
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


def _matrix_exp_bin_integral(a: Array, lo: float, hi: float) -> Array:
    a_arr = _c128(a)
    delta = _matrix_exp_eig(a_arr, float(hi)) - _matrix_exp_eig(a_arr, float(lo))
    return _c128(np.linalg.solve(a_arr, delta))


@dataclass(frozen=True)
class RouteFreeResponseNoisePorts:
    system: RouteFreeContractiveHistorySystem
    ops: tuple[Array, ...]
    input_modes: Array
    force_output_modes: Array


@dataclass(frozen=True)
class RouteFreeResponseNoiseHistory:
    ports: RouteFreeResponseNoisePorts
    response_bins: tuple[Array, ...]
    force_noise_bins: tuple[Array, ...]


def response_noise_ports(state: RouteFreeKernelCarrier, ops: tuple[Array, ...]) -> RouteFreeResponseNoisePorts:
    system = contractive_history_system_from_kernel(state.kernel)
    ops_tuple = tuple(_c128(op) for op in ops)
    v = edge_mode_matrix(ops_tuple)
    return RouteFreeResponseNoisePorts(
        system=system,
        ops=ops_tuple,
        input_modes=_c128(system.input_map @ v),
        force_output_modes=_c128(v.conj().T @ system.output_map),
    )


def response_bin(ports: RouteFreeResponseNoisePorts, *, dL: float, lag_index: int) -> Array:
    step = max(float(dL), 1.0e-12)
    lag = max(int(lag_index), 0)
    integral = _matrix_exp_bin_integral(ports.system.generator, float(lag) * step, float(lag + 1) * step)
    return _c128(ports.force_output_modes @ integral @ ports.input_modes)


def force_noise_bin(ports: RouteFreeResponseNoisePorts, *, dL: float, lag_index: int) -> Array:
    step = max(float(dL), 1.0e-12)
    lag = max(int(lag_index), 0)
    integral = _matrix_exp_bin_integral(ports.system.generator, float(lag) * step, float(lag + 1) * step)
    return _c128(ports.force_output_modes @ integral @ ports.force_output_modes.conj().T)


def response_noise_history(
    state: RouteFreeKernelCarrier,
    ops: tuple[Array, ...],
    *,
    dL: float,
    max_lags: int,
) -> RouteFreeResponseNoiseHistory:
    ports = response_noise_ports(state, ops)
    lag_count = max(int(max_lags), 0) + 1
    response = tuple(response_bin(ports, dL=float(dL), lag_index=lag) for lag in range(lag_count))
    noise = tuple(force_noise_bin(ports, dL=float(dL), lag_index=lag) for lag in range(lag_count))
    return RouteFreeResponseNoiseHistory(ports=ports, response_bins=response, force_noise_bins=noise)


def history_summary(bins: tuple[Array, ...]) -> dict[str, float]:
    if not bins:
        return {
            "lag0_norm": 0.0,
            "lag_last_norm": 0.0,
            "lag0_hermitian_min_eig": 0.0,
            "block_toeplitz_min_eig": 0.0,
        }
    return {
        "lag0_norm": float(np.linalg.norm(bins[0])),
        "lag_last_norm": float(np.linalg.norm(bins[-1])),
        "lag0_hermitian_min_eig": float(np.min(np.linalg.eigvalsh(_hermitize(bins[0]))).real),
        "block_toeplitz_min_eig": min_block_toeplitz_eig(list(bins)),
    }


def response_noise_separation_summary(history: RouteFreeResponseNoiseHistory) -> dict[str, object]:
    response_norm = float(np.sqrt(sum(float(np.linalg.norm(bin_) ** 2) for bin_ in history.response_bins)))
    noise_norm = float(np.sqrt(sum(float(np.linalg.norm(bin_) ** 2) for bin_ in history.force_noise_bins)))
    return {
        "response": history_summary(history.response_bins),
        "force_noise": history_summary(history.force_noise_bins),
        "norms": {
            "response_history_norm": response_norm,
            "force_noise_history_norm": noise_norm,
            "response_over_noise": response_norm / max(noise_norm, 1.0e-300),
        },
        "block_shapes": {
            "response_toeplitz": list(block_toeplitz_from_lags(list(history.response_bins)).shape),
            "force_noise_toeplitz": list(block_toeplitz_from_lags(list(history.force_noise_bins)).shape),
        },
    }


__all__ = [
    "RouteFreeResponseNoiseHistory",
    "RouteFreeResponseNoisePorts",
    "force_noise_bin",
    "history_summary",
    "response_bin",
    "response_noise_history",
    "response_noise_ports",
    "response_noise_separation_summary",
]
