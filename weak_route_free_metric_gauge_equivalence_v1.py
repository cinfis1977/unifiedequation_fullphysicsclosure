from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeBridgeState
from weak_route_free_cp_dilation_v1 import contractive_history_system_from_kernel
from weak_route_free_exact_history_kernel_v1 import edge_mode_matrix, q_sector_history_system
from weak_route_free_physical_q_covariance_v1 import q_energy_covariance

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


def _finite_derivative(values: tuple[Array, ...], grid: Array) -> tuple[Array, ...]:
    x = _f64(grid).reshape(-1)
    if len(values) != x.size:
        raise ValueError("values and grid length mismatch")
    if x.size < 2:
        raise ValueError("grid must contain at least two points")
    out: list[Array] = []
    for idx, value in enumerate(values):
        if idx == 0:
            deriv = (_c128(values[1]) - _c128(value)) / float(x[1] - x[0])
        elif idx == x.size - 1:
            deriv = (_c128(value) - _c128(values[idx - 1])) / float(x[idx] - x[idx - 1])
        else:
            deriv = (_c128(values[idx + 1]) - _c128(values[idx - 1])) / float(x[idx + 1] - x[idx - 1])
        out.append(_c128(deriv))
    return tuple(out)


@dataclass(frozen=True)
class RouteFreeMetricGaugePoint:
    L: float
    original_generator: Array
    original_output_modes: Array
    original_covariance: Array
    sqrt_metric: Array
    inv_sqrt_metric: Array
    bare_contractive_generator: Array
    full_contractive_generator: Array
    contractive_output_modes: Array
    contractive_covariance: Array
    metric_gauge: Array


@dataclass(frozen=True)
class RouteFreeMetricGaugeEquivalence:
    points: tuple[RouteFreeMetricGaugePoint, ...]
    original_correlation_points: tuple[Array, ...]
    bare_contractive_correlation_points: tuple[Array, ...]
    full_contractive_correlation_points: tuple[Array, ...]


def _path_propagators(points: tuple[RouteFreeMetricGaugePoint, ...], attr: str) -> tuple[Array, ...]:
    if not points:
        raise ValueError("points must not be empty")
    dim = _c128(getattr(points[0], attr)).shape[0]
    out: list[Array] = [np.eye(dim, dtype=np.complex128) for _ in points]
    out[-1] = np.eye(dim, dtype=np.complex128)
    for idx in range(len(points) - 2, -1, -1):
        dL = float(points[idx + 1].L - points[idx].L)
        if dL <= 0.0:
            raise ValueError("points must have increasing L")
        out[idx] = _c128(out[idx + 1] @ _matrix_exp_eig(getattr(points[idx], attr), dL))
    return tuple(_c128(item) for item in out)


def metric_gauge_points(
    states: tuple[RouteFreeBridgeState, ...],
    ops: tuple[Array, ...],
    *,
    L_grid: Array,
) -> tuple[RouteFreeMetricGaugePoint, ...]:
    grid = _f64(L_grid).reshape(-1)
    if len(states) != grid.size:
        raise ValueError("states and L_grid length mismatch")
    ops_tuple = tuple(_c128(op) for op in ops)
    v = edge_mode_matrix(ops_tuple)

    original_generators: list[Array] = []
    original_outputs: list[Array] = []
    original_covariances: list[Array] = []
    sqrt_metrics: list[Array] = []
    inv_sqrt_metrics: list[Array] = []
    bare_generators: list[Array] = []
    contractive_outputs: list[Array] = []
    contractive_covariances: list[Array] = []

    for state in states:
        original = q_sector_history_system(state.kernel)
        contractive = contractive_history_system_from_kernel(state.kernel)
        original_generators.append(_c128(original.generator))
        original_outputs.append(_c128(v.conj().T @ original.output_map))
        original_covariances.append(_c128(q_energy_covariance(state)))
        sqrt_metrics.append(_c128(contractive.sqrt_metric))
        inv_sqrt_metrics.append(_c128(contractive.inv_sqrt_metric))
        bare_generators.append(_c128(contractive.generator))
        contractive_outputs.append(_c128(v.conj().T @ contractive.output_map))
        contractive_covariances.append(
            _hermitize(contractive.sqrt_metric @ q_energy_covariance(state) @ contractive.sqrt_metric.conj().T)
        )

    sqrt_derivs = _finite_derivative(tuple(sqrt_metrics), grid)
    points: list[RouteFreeMetricGaugePoint] = []
    for idx, L in enumerate(grid):
        metric_gauge = _c128(sqrt_derivs[idx] @ inv_sqrt_metrics[idx])
        points.append(
            RouteFreeMetricGaugePoint(
                L=float(L),
                original_generator=original_generators[idx],
                original_output_modes=original_outputs[idx],
                original_covariance=original_covariances[idx],
                sqrt_metric=sqrt_metrics[idx],
                inv_sqrt_metric=inv_sqrt_metrics[idx],
                bare_contractive_generator=bare_generators[idx],
                full_contractive_generator=_c128(bare_generators[idx] + metric_gauge),
                contractive_output_modes=contractive_outputs[idx],
                contractive_covariance=contractive_covariances[idx],
                metric_gauge=metric_gauge,
            )
        )
    return tuple(points)


def metric_gauge_equivalence(
    states: tuple[RouteFreeBridgeState, ...],
    ops: tuple[Array, ...],
    *,
    L_grid: Array,
) -> RouteFreeMetricGaugeEquivalence:
    points = metric_gauge_points(states, ops, L_grid=L_grid)
    original_props = _path_propagators(points, "original_generator")
    bare_props = _path_propagators(points, "bare_contractive_generator")
    full_props = _path_propagators(points, "full_contractive_generator")

    final_original_output = points[-1].original_output_modes
    final_contractive_output = points[-1].contractive_output_modes
    original_corr: list[Array] = []
    bare_corr: list[Array] = []
    full_corr: list[Array] = []
    for point, u_orig, u_bare, u_full in zip(points, original_props, bare_props, full_props):
        original_corr.append(
            _c128(final_original_output @ u_orig @ point.original_covariance @ point.original_output_modes.conj().T)
        )
        bare_corr.append(
            _c128(
                final_contractive_output
                @ u_bare
                @ point.contractive_covariance
                @ point.contractive_output_modes.conj().T
            )
        )
        full_corr.append(
            _c128(
                final_contractive_output
                @ u_full
                @ point.contractive_covariance
                @ point.contractive_output_modes.conj().T
            )
        )
    return RouteFreeMetricGaugeEquivalence(
        points=points,
        original_correlation_points=tuple(original_corr),
        bare_contractive_correlation_points=tuple(bare_corr),
        full_contractive_correlation_points=tuple(full_corr),
    )


def _history_norm(values: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(value) ** 2) for value in values)))


def _residual_norm(lhs: tuple[Array, ...], rhs: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(_c128(a) - _c128(b)) ** 2) for a, b in zip(lhs, rhs))))


def metric_gauge_equivalence_summary(result: RouteFreeMetricGaugeEquivalence) -> dict[str, float]:
    original_norm = _history_norm(result.original_correlation_points)
    bare_res = _residual_norm(result.bare_contractive_correlation_points, result.original_correlation_points)
    full_res = _residual_norm(result.full_contractive_correlation_points, result.original_correlation_points)
    metric_norms = np.asarray([np.linalg.norm(point.metric_gauge) for point in result.points], dtype=float)
    bare_norms = np.asarray([np.linalg.norm(point.bare_contractive_generator) for point in result.points], dtype=float)
    return {
        "point_count": len(result.points),
        "original_correlation_norm": original_norm,
        "bare_contractive_relative_residual": bare_res / max(original_norm, 1.0e-300),
        "full_metric_gauge_relative_residual": full_res / max(original_norm, 1.0e-300),
        "metric_gauge_norm_min": float(np.min(metric_norms)),
        "metric_gauge_norm_max": float(np.max(metric_norms)),
        "metric_gauge_over_generator_max": float(np.max(metric_norms / np.maximum(bare_norms, 1.0e-300))),
    }


__all__ = [
    "RouteFreeMetricGaugeEquivalence",
    "RouteFreeMetricGaugePoint",
    "metric_gauge_equivalence",
    "metric_gauge_equivalence_summary",
    "metric_gauge_points",
]
