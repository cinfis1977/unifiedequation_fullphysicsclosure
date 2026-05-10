from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np

import weak_route_free_kernel_v1 as rf
from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_lamb_shift_v1 import (
    commutator,
    dissipative_action_from_matrix,
    lamb_shift_matrix_from_coefficient,
    lamb_shift_operator_from_matrix,
)
from weak_route_free_nonautonomous_propagator_v1 import fixed_channel_edge_ops, rk4_step_vector
from weak_route_free_physical_q_covariance_v1 import (
    RouteFreePhysicalNoiseHistory,
    physical_force_noise_history,
    physical_noise_history_summary,
)
from weak_route_free_response_noise_split_v1 import (
    RouteFreeResponseNoiseHistory,
    response_noise_history,
    response_noise_separation_summary,
)
from weak_route_free_runtime_hooks_v1 import RouteFreeRuntimePoint, route_free_bridge_state

Array = np.ndarray
SubstrateRHS = Callable[[float, Array], Array]
HamiltonianFn = Callable[[float, Array, float], Array]


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def response_hamiltonian_from_coefficient(coefficient: Array, ops: tuple[Array, ...]) -> Array:
    lamb_matrix = lamb_shift_matrix_from_coefficient(coefficient)
    return _hermitize(lamb_shift_operator_from_matrix(lamb_matrix, ops))


@dataclass(frozen=True)
class RouteFreeSplitRuntimeStepObject:
    history: RouteFreeResponseNoiseHistory
    physical_noise: RouteFreePhysicalNoiseHistory
    response_coefficient: Array
    force_noise_coefficient: Array
    response_hamiltonian: Array
    response_block_min_eig: float
    force_noise_block_min_eig: float
    force_noise_lag0_min_eig: float


@dataclass(frozen=True)
class RouteFreeSplitRuntimeResult:
    L_grid: Array
    rho_history: Array
    x_history: Array
    h_geo_norms: Array
    response_hamiltonian_norms: Array
    force_noise_coeff_norms: Array
    response_block_min_eigs: Array
    force_noise_block_min_eigs: Array
    force_noise_lag0_min_eigs: Array
    trace_history: Array
    hermiticity_errors: Array
    min_density_eigs: Array


def split_runtime_step_object(
    state: object,
    ops: tuple[Array, ...],
    *,
    dL: float,
    diagnostic_lags: int,
) -> RouteFreeSplitRuntimeStepObject:
    history = response_noise_history(state, ops, dL=float(dL), max_lags=int(diagnostic_lags))
    summary = response_noise_separation_summary(history)
    physical_noise = physical_force_noise_history(state, ops, dL=float(dL), max_lags=int(diagnostic_lags))
    physical_summary = physical_noise_history_summary(physical_noise)
    response_coeff = _c128(history.response_bins[0])
    force_noise_coeff = _hermitize(physical_noise.force_noise_bins[0])
    h_response = response_hamiltonian_from_coefficient(response_coeff, tuple(_c128(op) for op in ops))
    return RouteFreeSplitRuntimeStepObject(
        history=history,
        physical_noise=physical_noise,
        response_coefficient=response_coeff,
        force_noise_coefficient=force_noise_coeff,
        response_hamiltonian=h_response,
        response_block_min_eig=float(summary["response"]["block_toeplitz_min_eig"]),
        force_noise_block_min_eig=float(physical_summary["block_toeplitz_min_eig"]),
        force_noise_lag0_min_eig=float(np.min(np.linalg.eigvalsh(force_noise_coeff)).real),
    )


def split_runtime_density_rhs(
    rho: Array,
    h_total: Array,
    step_object: RouteFreeSplitRuntimeStepObject,
) -> Array:
    return _c128(
        -1j * commutator(_hermitize(h_total + step_object.response_hamiltonian), rho)
        + dissipative_action_from_matrix(rho, step_object.force_noise_coefficient, tuple(step_object.history.ports.ops))
    )


def rk4_step_split_runtime_density(
    rho: Array,
    h_total: Array,
    step_object: RouteFreeSplitRuntimeStepObject,
    *,
    dL: float,
) -> Array:
    step = float(dL)

    def rhs(rho_arr: Array) -> Array:
        return split_runtime_density_rhs(rho_arr, h_total, step_object)

    k1 = rhs(rho)
    k2 = rhs(_c128(rho + 0.5 * step * k1))
    k3 = rhs(_c128(rho + 0.5 * step * k2))
    k4 = rhs(_c128(rho + step * k3))
    return _c128(rho + (step / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4))


def propagate_route_free_split_runtime(
    *,
    energy_gev: float,
    L_grid: Array,
    channel: RouteFreeChannel,
    mu_w: float,
    rho0: Array,
    x0: Array,
    substrate_rhs: SubstrateRHS,
    h_sm_fn: HamiltonianFn,
    diagnostic_lags: int = 8,
) -> RouteFreeSplitRuntimeResult:
    grid = _f64(L_grid).reshape(-1)
    if grid.size < 2:
        raise ValueError("L_grid must contain at least two points")
    if np.any(np.diff(grid) <= 0.0):
        raise ValueError("L_grid must be strictly increasing")

    adapter = RouteFreeWeakBridgeAdapter(channel=channel, mu_w=float(mu_w))
    edge_ops = fixed_channel_edge_ops(channel)
    rho = _c128(rho0)
    x = _f64(x0)

    rho_hist = np.zeros((grid.size, rf.FLAVOR_DIM, rf.FLAVOR_DIM), dtype=np.complex128)
    x_hist = np.zeros((grid.size, rf.SUBSTRATE_DIM), dtype=np.float64)
    h_geo_norms = np.zeros(grid.size, dtype=np.float64)
    response_hamiltonian_norms = np.zeros(grid.size, dtype=np.float64)
    force_noise_coeff_norms = np.zeros(grid.size, dtype=np.float64)
    response_block_min_eigs = np.zeros(grid.size, dtype=np.float64)
    force_noise_block_min_eigs = np.zeros(grid.size, dtype=np.float64)
    force_noise_lag0_min_eigs = np.zeros(grid.size, dtype=np.float64)
    trace_history = np.zeros(grid.size, dtype=np.complex128)
    hermiticity_errors = np.zeros(grid.size, dtype=np.float64)
    min_density_eigs = np.zeros(grid.size, dtype=np.float64)

    def record(idx: int, h_geo: Array | None, step_object: RouteFreeSplitRuntimeStepObject | None) -> None:
        rho_hist[idx] = rho
        x_hist[idx] = x
        trace_history[idx] = np.trace(rho)
        hermiticity_errors[idx] = float(np.linalg.norm(rho - rho.conj().T))
        min_density_eigs[idx] = float(np.min(np.linalg.eigvalsh(_hermitize(rho))).real)
        if h_geo is not None:
            h_geo_norms[idx] = float(np.linalg.norm(h_geo))
        if step_object is not None:
            response_hamiltonian_norms[idx] = float(np.linalg.norm(step_object.response_hamiltonian))
            force_noise_coeff_norms[idx] = float(np.linalg.norm(step_object.force_noise_coefficient))
            response_block_min_eigs[idx] = float(step_object.response_block_min_eig)
            force_noise_block_min_eigs[idx] = float(step_object.force_noise_block_min_eig)
            force_noise_lag0_min_eigs[idx] = float(step_object.force_noise_lag0_min_eig)

    record(0, None, None)
    for idx in range(grid.size - 1):
        L = float(grid[idx])
        dL = float(grid[idx + 1] - grid[idx])
        dx = _f64(substrate_rhs(L, x))
        h_sm = _c128(h_sm_fn(L, x, float(energy_gev)))
        point = RouteFreeRuntimePoint(
            energy_gev=float(energy_gev),
            L_km=L,
            x=x,
            dx_dL=dx,
            h_sm=h_sm,
        )
        state = route_free_bridge_state(adapter, point)
        step_object = split_runtime_step_object(state, edge_ops, dL=dL, diagnostic_lags=int(diagnostic_lags))
        h_total = _c128(h_sm + state.h_geo)
        rho = rk4_step_split_runtime_density(rho, h_total, step_object, dL=dL)
        x = rk4_step_vector(substrate_rhs, L, x, dL)
        record(idx + 1, state.h_geo, step_object)

    return RouteFreeSplitRuntimeResult(
        L_grid=grid,
        rho_history=_c128(rho_hist),
        x_history=_f64(x_hist),
        h_geo_norms=_f64(h_geo_norms),
        response_hamiltonian_norms=_f64(response_hamiltonian_norms),
        force_noise_coeff_norms=_f64(force_noise_coeff_norms),
        response_block_min_eigs=_f64(response_block_min_eigs),
        force_noise_block_min_eigs=_f64(force_noise_block_min_eigs),
        force_noise_lag0_min_eigs=_f64(force_noise_lag0_min_eigs),
        trace_history=_c128(trace_history),
        hermiticity_errors=_f64(hermiticity_errors),
        min_density_eigs=_f64(min_density_eigs),
    )


__all__ = [
    "RouteFreeSplitRuntimeResult",
    "RouteFreeSplitRuntimeStepObject",
    "propagate_route_free_split_runtime",
    "response_hamiltonian_from_coefficient",
    "rk4_step_split_runtime_density",
    "split_runtime_density_rhs",
    "split_runtime_step_object",
]
