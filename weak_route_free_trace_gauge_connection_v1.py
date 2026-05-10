from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_nonautonomous_auxiliary_reproduction_v1 import (
    RouteFreeNonAutonomousAuxiliaryReproduction,
)

Array = np.ndarray


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


@dataclass(frozen=True)
class RouteFreeTraceGaugeConnection:
    L_grid: Array
    covariance_traces: Array
    log_trace: Array
    connection: Array
    exact_cocycles_to_final: Array
    integrated_cocycles_to_final: Array


@dataclass(frozen=True)
class RouteFreeTraceGaugeReproduction:
    gauge: RouteFreeTraceGaugeConnection
    target_points: tuple[Array, ...]
    local_scale_points: tuple[Array, ...]
    exact_gauged_points: tuple[Array, ...]
    integrated_gauged_points: tuple[Array, ...]


def trace_gauge_connection_from_traces(L_grid: Array, traces: Array) -> RouteFreeTraceGaugeConnection:
    grid = _f64(L_grid).reshape(-1)
    tr = _f64(traces).reshape(-1)
    if grid.size != tr.size:
        raise ValueError("L_grid and traces length mismatch")
    if grid.size < 2:
        raise ValueError("L_grid must contain at least two points")
    if np.any(np.diff(grid) <= 0.0):
        raise ValueError("L_grid must be strictly increasing")
    if np.any(tr <= 0.0):
        raise ValueError("covariance traces must be positive")

    log_tr = np.log(tr)
    d_log = np.zeros_like(log_tr)
    for idx in range(grid.size):
        if idx == 0:
            d_log[idx] = (log_tr[1] - log_tr[0]) / (grid[1] - grid[0])
        elif idx == grid.size - 1:
            d_log[idx] = (log_tr[idx] - log_tr[idx - 1]) / (grid[idx] - grid[idx - 1])
        else:
            d_log[idx] = (log_tr[idx + 1] - log_tr[idx - 1]) / (grid[idx + 1] - grid[idx - 1])
    connection = -0.5 * d_log

    exact = np.sqrt(tr / tr[-1])
    integrated = np.ones_like(tr)
    integrated[-1] = 1.0
    for idx in range(grid.size - 2, -1, -1):
        dL = grid[idx + 1] - grid[idx]
        integral = 0.5 * dL * (connection[idx] + connection[idx + 1])
        integrated[idx] = integrated[idx + 1] * float(np.exp(integral))

    return RouteFreeTraceGaugeConnection(
        L_grid=grid,
        covariance_traces=tr,
        log_trace=log_tr,
        connection=connection,
        exact_cocycles_to_final=exact,
        integrated_cocycles_to_final=integrated,
    )


def trace_gauge_reproduction(
    result: RouteFreeNonAutonomousAuxiliaryReproduction,
) -> RouteFreeTraceGaugeReproduction:
    grid = np.asarray([point.L for point in result.points], dtype=np.float64)
    traces = np.asarray([point.covariance_trace for point in result.points], dtype=np.float64)
    gauge = trace_gauge_connection_from_traces(grid, traces)
    exact_points = tuple(
        _c128(factor * point) for factor, point in zip(gauge.exact_cocycles_to_final, result.regression_local_scale_points)
    )
    integrated_points = tuple(
        _c128(factor * point)
        for factor, point in zip(gauge.integrated_cocycles_to_final, result.regression_local_scale_points)
    )
    return RouteFreeTraceGaugeReproduction(
        gauge=gauge,
        target_points=tuple(_c128(point) for point in result.target_points),
        local_scale_points=tuple(_c128(point) for point in result.regression_local_scale_points),
        exact_gauged_points=exact_points,
        integrated_gauged_points=integrated_points,
    )


def _history_norm(values: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(value) ** 2) for value in values)))


def _residual_norm(lhs: tuple[Array, ...], rhs: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(_c128(a) - _c128(b)) ** 2) for a, b in zip(lhs, rhs))))


def trace_gauge_reproduction_summary(reproduction: RouteFreeTraceGaugeReproduction) -> dict[str, float]:
    target_norm = _history_norm(reproduction.target_points)
    local_residual = _residual_norm(reproduction.local_scale_points, reproduction.target_points)
    exact_residual = _residual_norm(reproduction.exact_gauged_points, reproduction.target_points)
    integrated_residual = _residual_norm(reproduction.integrated_gauged_points, reproduction.target_points)
    gauge = reproduction.gauge
    cocycle_residual = float(np.linalg.norm(gauge.integrated_cocycles_to_final - gauge.exact_cocycles_to_final))
    cocycle_norm = float(np.linalg.norm(gauge.exact_cocycles_to_final))
    return {
        "trace_min": float(np.min(gauge.covariance_traces)),
        "trace_max": float(np.max(gauge.covariance_traces)),
        "trace_final": float(gauge.covariance_traces[-1]),
        "trace_relative_span": float(
            (np.max(gauge.covariance_traces) - np.min(gauge.covariance_traces))
            / max(float(np.mean(gauge.covariance_traces)), 1.0e-300)
        ),
        "connection_min": float(np.min(gauge.connection)),
        "connection_max": float(np.max(gauge.connection)),
        "connection_norm": float(np.linalg.norm(gauge.connection)),
        "exact_cocycle_min": float(np.min(gauge.exact_cocycles_to_final)),
        "exact_cocycle_max": float(np.max(gauge.exact_cocycles_to_final)),
        "integrated_cocycle_relative_residual": cocycle_residual / max(cocycle_norm, 1.0e-300),
        "target_point_norm": target_norm,
        "local_scale_relative_residual": local_residual / max(target_norm, 1.0e-300),
        "exact_gauge_relative_residual": exact_residual / max(target_norm, 1.0e-300),
        "integrated_gauge_relative_residual": integrated_residual / max(target_norm, 1.0e-300),
    }


__all__ = [
    "RouteFreeTraceGaugeConnection",
    "RouteFreeTraceGaugeReproduction",
    "trace_gauge_connection_from_traces",
    "trace_gauge_reproduction",
    "trace_gauge_reproduction_summary",
]
