from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_auxiliary_correlation_reproduction_v1 import _history_norm
from weak_route_free_bridge_adapter_v1 import RouteFreeBridgeState
from weak_route_free_enlarged_cp_dynamics_v1 import (
    aux_lowering_from_mode,
    auxiliary_density_from_covariance,
    lindblad_liouvillian_matrix,
)
from weak_route_free_physical_q_covariance_v1 import contractive_physical_covariance, physical_q_covariance
from weak_route_free_response_noise_split_v1 import response_noise_ports

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def _matrix_exp_eig(a: Array, t: float) -> Array:
    vals, vecs = np.linalg.eig(_c128(a))
    inv_vecs = np.linalg.inv(vecs)
    return _c128(vecs @ np.diag(np.exp(vals * float(t))) @ inv_vecs)


@dataclass(frozen=True)
class RouteFreeAuxiliaryPathPoint:
    L: float
    generator: Array
    liouvillian: Array
    force_output_modes: Array
    covariance: Array
    covariance_trace: float
    auxiliary_density: Array


@dataclass(frozen=True)
class RouteFreeNonAutonomousAuxiliaryReproduction:
    points: tuple[RouteFreeAuxiliaryPathPoint, ...]
    amplitude_propagators_to_final: tuple[Array, ...]
    liouville_propagators_to_final: tuple[Array, ...]
    target_points: tuple[Array, ...]
    regression_unscaled_points: tuple[Array, ...]
    regression_local_scale_points: tuple[Array, ...]
    regression_source_scale_points: tuple[Array, ...]


def auxiliary_path_point(state: RouteFreeBridgeState, ops: tuple[Array, ...], *, L: float) -> RouteFreeAuxiliaryPathPoint:
    ports = response_noise_ports(state, ops)
    physical = physical_q_covariance(state)
    covariance = contractive_physical_covariance(ports, physical)
    covariance_trace = float(np.trace(_hermitize(covariance)).real)
    if covariance_trace <= 0.0:
        raise ValueError("physical covariance trace must be positive")
    auxiliary_density = auxiliary_density_from_covariance(covariance)
    liouvillian = lindblad_liouvillian_matrix(
        ports.system.auxiliary_hamiltonian,
        tuple(_c128(collapse) for collapse in ports.system.collapse_ops),
    )
    return RouteFreeAuxiliaryPathPoint(
        L=float(L),
        generator=_c128(ports.system.generator),
        liouvillian=_c128(liouvillian),
        force_output_modes=_c128(ports.force_output_modes),
        covariance=_c128(covariance),
        covariance_trace=covariance_trace,
        auxiliary_density=_c128(auxiliary_density),
    )


def auxiliary_path_points(
    states: tuple[RouteFreeBridgeState, ...],
    ops: tuple[Array, ...],
    *,
    L_grid: Array,
) -> tuple[RouteFreeAuxiliaryPathPoint, ...]:
    grid = _f64(L_grid).reshape(-1)
    if len(states) != grid.size:
        raise ValueError("states and L_grid length mismatch")
    return tuple(auxiliary_path_point(state, ops, L=float(L)) for state, L in zip(states, grid))


def path_propagators_to_final(points: tuple[RouteFreeAuxiliaryPathPoint, ...], attr: str) -> tuple[Array, ...]:
    if not points:
        raise ValueError("points must not be empty")
    n = len(points)
    generator0 = _c128(getattr(points[0], attr))
    dim = generator0.shape[0]
    out: list[Array] = [np.eye(dim, dtype=np.complex128) for _ in range(n)]
    out[-1] = np.eye(dim, dtype=np.complex128)
    for idx in range(n - 2, -1, -1):
        dL = float(points[idx + 1].L - points[idx].L)
        if dL <= 0.0:
            raise ValueError("path points must have increasing L")
        out[idx] = _c128(out[idx + 1] @ _matrix_exp_eig(getattr(points[idx], attr), dL))
    return tuple(_c128(item) for item in out)


def _bath_ops(point: RouteFreeAuxiliaryPathPoint, *, scale: float) -> tuple[Array, ...]:
    return tuple(aux_lowering_from_mode(float(scale) * row) for row in point.force_output_modes)


def _regression_point(
    source: RouteFreeAuxiliaryPathPoint,
    final: RouteFreeAuxiliaryPathPoint,
    liouville_propagator: Array,
    *,
    source_scale: float,
    final_scale: float,
) -> Array:
    source_ops = _bath_ops(source, scale=float(source_scale))
    final_ops = _bath_ops(final, scale=float(final_scale))
    out = np.zeros((len(final_ops), len(source_ops)), dtype=np.complex128)
    for i, final_op in enumerate(final_ops):
        b_i = _c128(final_op)
        for j, source_op in enumerate(source_ops):
            initial = _c128(source.auxiliary_density @ _c128(source_op).conj().T)
            evolved_vec = _c128(liouville_propagator) @ initial.reshape(-1, order="F")
            evolved = evolved_vec.reshape(initial.shape, order="F")
            out[i, j] = np.trace(b_i @ evolved)
    return _c128(out)


def nonautonomous_auxiliary_reproduction(
    states: tuple[RouteFreeBridgeState, ...],
    ops: tuple[Array, ...],
    *,
    L_grid: Array,
) -> RouteFreeNonAutonomousAuxiliaryReproduction:
    points = auxiliary_path_points(states, ops, L_grid=L_grid)
    amp_props = path_propagators_to_final(points, "generator")
    liouv_props = path_propagators_to_final(points, "liouvillian")
    final = points[-1]
    target_points: list[Array] = []
    regression_unscaled: list[Array] = []
    regression_local: list[Array] = []
    regression_source: list[Array] = []
    for point, amp_prop, liouv_prop in zip(points, amp_props, liouv_props):
        target_points.append(_c128(final.force_output_modes @ amp_prop @ point.covariance @ point.force_output_modes.conj().T))
        source_scale = float(np.sqrt(point.covariance_trace))
        final_scale = float(np.sqrt(final.covariance_trace))
        regression_unscaled.append(
            _regression_point(point, final, liouv_prop, source_scale=1.0, final_scale=1.0)
        )
        regression_local.append(
            _regression_point(point, final, liouv_prop, source_scale=source_scale, final_scale=final_scale)
        )
        regression_source.append(
            _regression_point(point, final, liouv_prop, source_scale=source_scale, final_scale=source_scale)
        )
    return RouteFreeNonAutonomousAuxiliaryReproduction(
        points=points,
        amplitude_propagators_to_final=amp_props,
        liouville_propagators_to_final=liouv_props,
        target_points=tuple(target_points),
        regression_unscaled_points=tuple(regression_unscaled),
        regression_local_scale_points=tuple(regression_local),
        regression_source_scale_points=tuple(regression_source),
    )


def _residual_norm(lhs: tuple[Array, ...], rhs: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(_c128(a) - _c128(b)) ** 2) for a, b in zip(lhs, rhs))))


def nonautonomous_auxiliary_reproduction_summary(result: RouteFreeNonAutonomousAuxiliaryReproduction) -> dict[str, object]:
    target_norm = _history_norm(result.target_points)
    traces = np.asarray([point.covariance_trace for point in result.points], dtype=float)
    return {
        "point_count": len(result.points),
        "target_point_norm": target_norm,
        "trace_min": float(np.min(traces)),
        "trace_max": float(np.max(traces)),
        "trace_final": float(traces[-1]),
        "trace_relative_span": float((np.max(traces) - np.min(traces)) / max(float(np.mean(traces)), 1.0e-300)),
        "unscaled_relative_residual": _residual_norm(result.regression_unscaled_points, result.target_points)
        / max(target_norm, 1.0e-300),
        "local_scale_relative_residual": _residual_norm(result.regression_local_scale_points, result.target_points)
        / max(target_norm, 1.0e-300),
        "source_scale_relative_residual": _residual_norm(result.regression_source_scale_points, result.target_points)
        / max(target_norm, 1.0e-300),
        "target_initial_norm": float(np.linalg.norm(result.target_points[0])),
        "target_final_norm": float(np.linalg.norm(result.target_points[-1])),
        "local_scale_initial_norm": float(np.linalg.norm(result.regression_local_scale_points[0])),
        "source_scale_initial_norm": float(np.linalg.norm(result.regression_source_scale_points[0])),
    }


__all__ = [
    "RouteFreeAuxiliaryPathPoint",
    "RouteFreeNonAutonomousAuxiliaryReproduction",
    "auxiliary_path_point",
    "auxiliary_path_points",
    "nonautonomous_auxiliary_reproduction",
    "nonautonomous_auxiliary_reproduction_summary",
    "path_propagators_to_final",
]
