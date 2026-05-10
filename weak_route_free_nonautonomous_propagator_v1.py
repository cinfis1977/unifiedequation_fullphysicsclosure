from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np

import weak_route_free_kernel_v1 as rf
from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_runtime_hooks_v1 import RouteFreeRuntimePoint, route_free_bridge_state
from weak_route_free_split_augmented_memory_v1 import (
    RouteFreeSplitAugmentedMemory,
    rk4_step_split_augmented_density_memory,
    route_free_split_augmented_memory_with_ops,
    route_free_split_augmented_tails,
)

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


def fixed_channel_edge_ops(channel: RouteFreeChannel) -> tuple[Array, ...]:
    source = int(channel.source_flavor)
    target = int(channel.target_flavor)
    if channel.channel_type == "appearance":
        edges = ((source, target), (target, source))
    else:
        edges_list: list[tuple[int, int]] = []
        for flavor in range(rf.FLAVOR_DIM):
            if flavor == source:
                continue
            edges_list.append((source, flavor))
            edges_list.append((flavor, source))
        edges = tuple(edges_list)
    return tuple(rf.edge_operator(a, b) for a, b in edges)


def pure_flavor_density(flavor_index: int) -> Array:
    rho = np.zeros((rf.FLAVOR_DIM, rf.FLAVOR_DIM), dtype=np.complex128)
    rho[int(flavor_index), int(flavor_index)] = 1.0
    return rho


def rk4_step_vector(fn: SubstrateRHS, L: float, x: Array, dL: float) -> Array:
    step = float(dL)
    x0 = _f64(x)
    k1 = _f64(fn(float(L), x0))
    k2 = _f64(fn(float(L) + 0.5 * step, x0 + 0.5 * step * k1))
    k3 = _f64(fn(float(L) + 0.5 * step, x0 + 0.5 * step * k2))
    k4 = _f64(fn(float(L) + step, x0 + step * k3))
    return _f64(x0 + (step / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4))


@dataclass(frozen=True)
class RouteFreeNonAutonomousResult:
    L_grid: Array
    rho_history: Array
    x_history: Array
    h_geo_norms: Array
    dissipative_tail_norms: Array
    lamb_tail_norms: Array
    total_tail_norms: Array
    trace_history: Array
    hermiticity_errors: Array
    min_density_eigs: Array


def propagate_route_free_nonautonomous(
    *,
    energy_gev: float,
    L_grid: Array,
    channel: RouteFreeChannel,
    mu_w: float,
    rho0: Array,
    x0: Array,
    substrate_rhs: SubstrateRHS,
    h_sm_fn: HamiltonianFn,
) -> RouteFreeNonAutonomousResult:
    grid = _f64(L_grid).reshape(-1)
    if grid.size < 2:
        raise ValueError("L_grid must contain at least two points")
    if np.any(np.diff(grid) <= 0.0):
        raise ValueError("L_grid must be strictly increasing")

    adapter = RouteFreeWeakBridgeAdapter(channel=channel, mu_w=float(mu_w))
    edge_ops = fixed_channel_edge_ops(channel)
    rho = _c128(rho0)
    x = _f64(x0)
    memory: RouteFreeSplitAugmentedMemory | None = None

    rho_hist = np.zeros((grid.size, rf.FLAVOR_DIM, rf.FLAVOR_DIM), dtype=np.complex128)
    x_hist = np.zeros((grid.size, rf.SUBSTRATE_DIM), dtype=np.float64)
    h_geo_norms = np.zeros(grid.size, dtype=np.float64)
    dissipative_tail_norms = np.zeros(grid.size, dtype=np.float64)
    lamb_tail_norms = np.zeros(grid.size, dtype=np.float64)
    total_tail_norms = np.zeros(grid.size, dtype=np.float64)
    trace_history = np.zeros(grid.size, dtype=np.complex128)
    hermiticity_errors = np.zeros(grid.size, dtype=np.float64)
    min_density_eigs = np.zeros(grid.size, dtype=np.float64)

    def record(idx: int, state_memory: RouteFreeSplitAugmentedMemory | None, h_geo: Array | None) -> None:
        rho_hist[idx] = rho
        x_hist[idx] = x
        trace_history[idx] = np.trace(rho)
        hermiticity_errors[idx] = float(np.linalg.norm(rho - rho.conj().T))
        min_density_eigs[idx] = float(np.min(np.linalg.eigvalsh(_hermitize(rho))).real)
        if h_geo is not None:
            h_geo_norms[idx] = float(np.linalg.norm(h_geo))
        if state_memory is not None:
            dissipative, lamb, total = route_free_split_augmented_tails(state_memory)
            dissipative_tail_norms[idx] = float(np.linalg.norm(dissipative))
            lamb_tail_norms[idx] = float(np.linalg.norm(lamb))
            total_tail_norms[idx] = float(np.linalg.norm(total))

    record(0, memory, None)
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
        memory = route_free_split_augmented_memory_with_ops(state, edge_ops, previous=memory)
        h_total = _c128(h_sm + state.h_geo)
        rho, memory = rk4_step_split_augmented_density_memory(rho, h_total, memory, dL=dL)
        x = rk4_step_vector(substrate_rhs, L, x, dL)
        record(idx + 1, memory, state.h_geo)

    return RouteFreeNonAutonomousResult(
        L_grid=grid,
        rho_history=_c128(rho_hist),
        x_history=_f64(x_hist),
        h_geo_norms=_f64(h_geo_norms),
        dissipative_tail_norms=_f64(dissipative_tail_norms),
        lamb_tail_norms=_f64(lamb_tail_norms),
        total_tail_norms=_f64(total_tail_norms),
        trace_history=_c128(trace_history),
        hermiticity_errors=_f64(hermiticity_errors),
        min_density_eigs=_f64(min_density_eigs),
    )


__all__ = [
    "RouteFreeNonAutonomousResult",
    "fixed_channel_edge_ops",
    "propagate_route_free_nonautonomous",
    "pure_flavor_density",
    "rk4_step_vector",
]
