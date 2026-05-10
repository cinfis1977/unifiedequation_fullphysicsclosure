from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeBridgeState
from weak_route_free_exact_history_kernel_v1 import edge_mode_matrix, q_sector_history_system
from weak_route_free_fdt_identity_v1 import q_poisson_matrix
from weak_route_free_physical_q_covariance_v1 import q_energy_covariance

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


def _matrix_exp_eig(a: Array, t: float) -> Array:
    vals, vecs = np.linalg.eig(_c128(a))
    inv_vecs = np.linalg.inv(vecs)
    return _c128(vecs @ np.diag(np.exp(vals * float(t))) @ inv_vecs)


def _finite_derivative(values: tuple[Array, ...], grid: Array) -> tuple[Array, ...]:
    x = _f64(grid).reshape(-1)
    if len(values) != x.size:
        raise ValueError("values and grid length mismatch")
    if x.size < 2:
        raise ValueError("grid must contain at least two points")
    deriv: list[Array] = []
    for idx, val in enumerate(values):
        if idx == 0:
            d = (_c128(values[1]) - _c128(val)) / float(x[1] - x[0])
        elif idx == x.size - 1:
            d = (_c128(val) - _c128(values[idx - 1])) / float(x[idx] - x[idx - 1])
        else:
            d = (_c128(values[idx + 1]) - _c128(values[idx - 1])) / float(x[idx + 1] - x[idx - 1])
        deriv.append(_c128(d))
    return tuple(deriv)


@dataclass(frozen=True)
class RouteFreeNonAutonomousFDTPoint:
    L: float
    generator: Array
    input_modes: Array
    output_modes: Array
    physical_covariance: Array
    poisson_matrix: Array
    port_adjoint_residual: Array
    covariance_generator_residual: Array


@dataclass(frozen=True)
class RouteFreeNonAutonomousFDTPath:
    points: tuple[RouteFreeNonAutonomousFDTPoint, ...]
    propagators_to_final: tuple[Array, ...]
    correlation_points: tuple[Array, ...]
    response_points: tuple[Array, ...]
    correction_points: tuple[Array, ...]
    interval_response_bins: tuple[Array, ...]
    interval_correction_bins: tuple[Array, ...]
    interval_identity_residuals: tuple[Array, ...]


def fdt_path_point(state: RouteFreeBridgeState, ops: tuple[Array, ...], *, L: float) -> RouteFreeNonAutonomousFDTPoint:
    system = q_sector_history_system(state.kernel)
    v = edge_mode_matrix(tuple(_c128(op) for op in ops))
    input_modes = _c128(system.input_map @ v)
    output_modes = _c128(v.conj().T @ system.output_map)
    covariance = q_energy_covariance(state)
    poisson = q_poisson_matrix(state)
    output_adjoint = output_modes.conj().T
    port_residual = _c128(input_modes + poisson @ output_adjoint)
    covariance_residual = _c128(system.generator @ covariance @ output_adjoint - poisson @ output_adjoint)
    return RouteFreeNonAutonomousFDTPoint(
        L=float(L),
        generator=_c128(system.generator),
        input_modes=input_modes,
        output_modes=output_modes,
        physical_covariance=_c128(covariance),
        poisson_matrix=_c128(poisson),
        port_adjoint_residual=port_residual,
        covariance_generator_residual=covariance_residual,
    )


def fdt_path_points(
    states: tuple[RouteFreeBridgeState, ...],
    ops: tuple[Array, ...],
    *,
    L_grid: Array,
) -> tuple[RouteFreeNonAutonomousFDTPoint, ...]:
    grid = _f64(L_grid).reshape(-1)
    if len(states) != grid.size:
        raise ValueError("states and L_grid length mismatch")
    return tuple(fdt_path_point(state, ops, L=float(L)) for state, L in zip(states, grid))


def propagators_to_final(points: tuple[RouteFreeNonAutonomousFDTPoint, ...]) -> tuple[Array, ...]:
    if not points:
        raise ValueError("points must not be empty")
    n = len(points)
    q_dim = points[-1].generator.shape[0]
    out: list[Array] = [np.eye(q_dim, dtype=np.complex128) for _ in range(n)]
    out[-1] = np.eye(q_dim, dtype=np.complex128)
    for idx in range(n - 2, -1, -1):
        dL = float(points[idx + 1].L - points[idx].L)
        if dL <= 0.0:
            raise ValueError("path points must have increasing L")
        out[idx] = _c128(out[idx + 1] @ _matrix_exp_eig(points[idx].generator, dL))
    return tuple(_c128(u) for u in out)


def nonautonomous_fdt_path(
    states: tuple[RouteFreeBridgeState, ...],
    ops: tuple[Array, ...],
    *,
    L_grid: Array,
) -> RouteFreeNonAutonomousFDTPath:
    grid = _f64(L_grid).reshape(-1)
    points = fdt_path_points(states, ops, L_grid=grid)
    propagators = propagators_to_final(points)
    final_output = points[-1].output_modes
    cov_derivs = _finite_derivative(tuple(point.physical_covariance for point in points), grid)
    output_adjoint_derivs = _finite_derivative(tuple(point.output_modes.conj().T for point in points), grid)

    correlations: list[Array] = []
    responses: list[Array] = []
    corrections: list[Array] = []
    for point, prop, dS, dCdag in zip(points, propagators, cov_derivs, output_adjoint_derivs):
        cdag = point.output_modes.conj().T
        correlations.append(_c128(final_output @ prop @ point.physical_covariance @ cdag))
        responses.append(_c128(final_output @ prop @ point.input_modes))
        corrections.append(_c128(final_output @ prop @ (_c128(dS) @ cdag + point.physical_covariance @ _c128(dCdag))))

    response_bins: list[Array] = []
    correction_bins: list[Array] = []
    residuals: list[Array] = []
    for idx in range(grid.size - 1):
        dL = float(grid[idx + 1] - grid[idx])
        response_bin = _c128(0.5 * dL * (responses[idx] + responses[idx + 1]))
        correction_bin = _c128(0.5 * dL * (corrections[idx] + corrections[idx + 1]))
        rhs = _c128(correlations[idx + 1] - correlations[idx] - correction_bin)
        response_bins.append(response_bin)
        correction_bins.append(correction_bin)
        residuals.append(_c128(response_bin - rhs))

    return RouteFreeNonAutonomousFDTPath(
        points=points,
        propagators_to_final=propagators,
        correlation_points=tuple(correlations),
        response_points=tuple(responses),
        correction_points=tuple(corrections),
        interval_response_bins=tuple(response_bins),
        interval_correction_bins=tuple(correction_bins),
        interval_identity_residuals=tuple(residuals),
    )


def _history_norm(values: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(value) ** 2) for value in values)))


def nonautonomous_fdt_summary(path: RouteFreeNonAutonomousFDTPath) -> dict[str, object]:
    max_port = max(float(np.linalg.norm(point.port_adjoint_residual)) for point in path.points)
    max_cov = max(float(np.linalg.norm(point.covariance_generator_residual)) for point in path.points)
    response_norm = _history_norm(path.interval_response_bins)
    correction_norm = _history_norm(path.interval_correction_bins)
    residual_norm = _history_norm(path.interval_identity_residuals)
    corr_norm = _history_norm(path.correlation_points)
    return {
        "point_count": len(path.points),
        "interval_count": len(path.interval_response_bins),
        "max_port_adjoint_residual_norm": max_port,
        "max_covariance_generator_residual_norm": max_cov,
        "interval_response_norm": response_norm,
        "interval_correction_norm": correction_norm,
        "correlation_point_norm": corr_norm,
        "interval_identity_residual_norm": residual_norm,
        "interval_identity_relative_residual": residual_norm / max(response_norm, 1.0e-300),
        "correction_over_response": correction_norm / max(response_norm, 1.0e-300),
    }


__all__ = [
    "RouteFreeNonAutonomousFDTPath",
    "RouteFreeNonAutonomousFDTPoint",
    "fdt_path_point",
    "fdt_path_points",
    "nonautonomous_fdt_path",
    "nonautonomous_fdt_summary",
    "propagators_to_final",
]
