from __future__ import annotations

import numpy as np

from weak_route_free_energy_frame_cp_analytic_v1 import analytic_energy_frame_points
from weak_route_free_energy_frame_enlarged_cp_dynamics_v1 import propagate_energy_frame_enlarged_cp
from weak_route_free_energy_frame_runtime_v1 import (
    Array,
    HamiltonianFn,
    RouteFreeEnergyFrameChannel,
    RouteFreeEnergyFrameRuntimeResult,
    SubstrateRHS,
    _c128,
    _f64,
    _hermitize,
    build_energy_frame_runtime_inputs,
    fixed_energy_frame_edge_ops,
    pure_energy_frame_flavor_density,
    route_free_energy_frame_runtime_summary,
)


def propagate_route_free_energy_frame_runtime_analytic(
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
    dx_hist = np.stack(
        [_f64(substrate_rhs(float(L), x_hist[idx])) for idx, L in enumerate(grid)],
        axis=0,
    )
    ops = fixed_energy_frame_edge_ops(channel)
    energy_points = analytic_energy_frame_points(
        states,
        ops,
        L_grid=grid,
        x_history=x_hist,
        dx_history=dx_hist,
        mu_w=float(mu_w),
    )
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


__all__ = [
    "RouteFreeEnergyFrameChannel",
    "RouteFreeEnergyFrameRuntimeResult",
    "fixed_energy_frame_edge_ops",
    "propagate_route_free_energy_frame_runtime_analytic",
    "pure_energy_frame_flavor_density",
    "route_free_energy_frame_runtime_summary",
]
