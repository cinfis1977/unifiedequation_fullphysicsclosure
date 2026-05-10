from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np

import weak_route_free_kernel_core_v1 as rf
from weak_route_free_energy_frame_cp_v1 import energy_frame_points
from weak_route_free_energy_frame_enlarged_cp_dynamics_v1 import (
    RouteFreeEnergyFrameEnlargedCPPropagation,
    propagate_energy_frame_enlarged_cp,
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


@dataclass(frozen=True)
class RouteFreeEnergyFrameChannel:
    channel_type: str
    source_flavor: int
    target_flavor: int

    def __post_init__(self) -> None:
        if self.channel_type not in {"appearance", "disappearance"}:
            raise ValueError("channel_type must be 'appearance' or 'disappearance'")
        if int(self.source_flavor) not in range(rf.FLAVOR_DIM):
            raise ValueError("source_flavor must be 0, 1, or 2")
        if int(self.target_flavor) not in range(rf.FLAVOR_DIM):
            raise ValueError("target_flavor must be 0, 1, or 2")
        if self.channel_type == "appearance" and int(self.source_flavor) == int(self.target_flavor):
            raise ValueError("appearance requires source_flavor != target_flavor")
        if self.channel_type == "disappearance" and int(self.source_flavor) != int(self.target_flavor):
            raise ValueError("disappearance requires source_flavor == target_flavor")


@dataclass(frozen=True)
class RouteFreeKernelPathPoint:
    kernel: rf.RouteFreeWeakKernel


def fixed_energy_frame_edge_ops(channel: RouteFreeEnergyFrameChannel) -> tuple[Array, ...]:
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
    return tuple(rf.edge_operator(source_i, target_i) for source_i, target_i in edges)


def pure_energy_frame_flavor_density(flavor_index: int) -> Array:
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
class RouteFreeEnergyFrameRuntimeResult:
    L_grid: Array
    x_history: Array
    states: tuple[RouteFreeKernelPathPoint, ...]
    h_systems: tuple[Array, ...]
    reduced_rho_history: Array
    target_probability_history: Array
    trace_history: Array
    hermiticity_errors: Array
    min_density_eigs: Array
    joint_trace_history: Array
    joint_min_density_eigs: Array
    propagation: RouteFreeEnergyFrameEnlargedCPPropagation


def build_energy_frame_runtime_inputs(
    *,
    energy_gev: float,
    L_grid: Array,
    channel: RouteFreeEnergyFrameChannel,
    mu_w: float,
    x0: Array,
    substrate_rhs: SubstrateRHS,
    h_sm_fn: HamiltonianFn,
) -> tuple[Array, tuple[RouteFreeKernelPathPoint, ...], tuple[Array, ...]]:
    grid = _f64(L_grid).reshape(-1)
    if grid.size < 2:
        raise ValueError("L_grid must contain at least two points")
    if np.any(np.diff(grid) <= 0.0):
        raise ValueError("L_grid must be strictly increasing")

    x = _f64(x0)
    x_hist = np.zeros((grid.size, rf.SUBSTRATE_DIM), dtype=np.float64)
    states: list[RouteFreeKernelPathPoint] = []
    h_systems: list[Array] = []
    for idx, L in enumerate(grid):
        dx = _f64(substrate_rhs(float(L), x))
        h_sm = _c128(h_sm_fn(float(L), x, float(energy_gev)))
        omega = 1.267 / max(float(energy_gev), 1.0e-12)
        kernel = rf.build_route_free_kernel(
            h_sm=h_sm,
            x=x,
            dx_dL=dx,
            mu_w=float(mu_w),
            omega=omega,
        )
        x_hist[idx] = x
        states.append(RouteFreeKernelPathPoint(kernel=kernel))
        # The active theorem path must not inject the old bridge H_geo object.
        # Weak-sector corrections enter through the energy-frame auxiliary
        # interaction and the final partial trace.
        h_systems.append(_c128(h_sm))
        if idx < grid.size - 1:
            x = rk4_step_vector(substrate_rhs, float(L), x, float(grid[idx + 1] - grid[idx]))
    return _f64(x_hist), tuple(states), tuple(h_systems)


def propagate_route_free_energy_frame_runtime(
    *,
    energy_gev: float,
    L_grid: Array,
    channel: RouteFreeEnergyFrameChannel,
    mu_w: float,
    rho0: Array,
    x0: Array,
    substrate_rhs: SubstrateRHS,
    h_sm_fn: HamiltonianFn,
) -> RouteFreeEnergyFrameRuntimeResult:
    grid = _f64(L_grid).reshape(-1)
    x_hist, states, h_systems = build_energy_frame_runtime_inputs(
        energy_gev=float(energy_gev),
        L_grid=grid,
        channel=channel,
        mu_w=float(mu_w),
        x0=x0,
        substrate_rhs=substrate_rhs,
        h_sm_fn=h_sm_fn,
    )
    ops = fixed_energy_frame_edge_ops(channel)
    # Runtime propagation only needs the local energy-frame generator points.
    # Global correlation-reproduction propagators are a separate diagnostic and
    # can overflow on long physical baselines even when the local GKSL runtime
    # is well-defined.
    energy_points = energy_frame_points(states, ops, L_grid=grid)
    propagation = propagate_energy_frame_enlarged_cp(
        energy_points,
        ops,
        h_systems,
        rho_system0=_c128(rho0),
    )
    rho_hist = np.stack([_c128(rho) for rho in propagation.rho_reduced_history], axis=0)
    joint_hist = tuple(_c128(rho) for rho in propagation.rho_joint_history)
    trace_history = np.asarray([np.trace(rho) for rho in rho_hist], dtype=np.complex128)
    joint_trace_history = np.asarray([np.trace(rho) for rho in joint_hist], dtype=np.complex128)
    hermiticity_errors = np.asarray([np.linalg.norm(rho - rho.conj().T) for rho in rho_hist], dtype=np.float64)
    min_density_eigs = np.asarray(
        [np.min(np.linalg.eigvalsh(_hermitize(rho))).real for rho in rho_hist],
        dtype=np.float64,
    )
    joint_min_density_eigs = np.asarray(
        [np.min(np.linalg.eigvalsh(_hermitize(rho))).real for rho in joint_hist],
        dtype=np.float64,
    )
    target = int(channel.target_flavor)
    probs = np.asarray([rho[target, target].real for rho in rho_hist], dtype=np.float64)
    return RouteFreeEnergyFrameRuntimeResult(
        L_grid=grid,
        x_history=x_hist,
        states=states,
        h_systems=h_systems,
        reduced_rho_history=_c128(rho_hist),
        target_probability_history=probs,
        trace_history=trace_history,
        hermiticity_errors=hermiticity_errors,
        min_density_eigs=min_density_eigs,
        joint_trace_history=joint_trace_history,
        joint_min_density_eigs=joint_min_density_eigs,
        propagation=propagation,
    )


def route_free_energy_frame_runtime_summary(result: RouteFreeEnergyFrameRuntimeResult) -> dict[str, object]:
    final_rho = result.reduced_rho_history[-1]
    return {
        "point_count": int(result.L_grid.size),
        "L_start": float(result.L_grid[0]),
        "L_end": float(result.L_grid[-1]),
        "max_reduced_trace_error": float(np.max(np.abs(result.trace_history - 1.0))),
        "max_joint_trace_error": float(np.max(np.abs(result.joint_trace_history - 1.0))),
        "max_hermiticity_error": float(np.max(result.hermiticity_errors)),
        "min_reduced_density_eig": float(np.min(result.min_density_eigs)),
        "min_joint_density_eig": float(np.min(result.joint_min_density_eigs)),
        "target_probability_initial": float(result.target_probability_history[0]),
        "target_probability_final": float(result.target_probability_history[-1]),
        "target_probability_min": float(np.min(result.target_probability_history)),
        "target_probability_max": float(np.max(result.target_probability_history)),
        "final_reduced_diag": [float(v.real) for v in np.diag(final_rho)],
    }


__all__ = [
    "RouteFreeKernelPathPoint",
    "RouteFreeEnergyFrameChannel",
    "RouteFreeEnergyFrameRuntimeResult",
    "build_energy_frame_runtime_inputs",
    "fixed_energy_frame_edge_ops",
    "propagate_route_free_energy_frame_runtime",
    "pure_energy_frame_flavor_density",
    "route_free_energy_frame_runtime_summary",
]
