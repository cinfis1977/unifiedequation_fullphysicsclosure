from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeBridgeState
from weak_route_free_cp_dilation_v1 import contractive_history_system_from_kernel
from weak_route_free_exact_history_kernel_v1 import q_sector_history_system
from weak_route_free_physical_q_covariance_v1 import q_energy_matrix

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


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
class RouteFreeDifferentialPassivityPoint:
    L: float
    original_generator: Array
    original_energy_metric: Array
    original_balance: Array
    original_damping: Array
    original_damping_min_eig: float
    original_damping_max_eig: float
    original_frozen_damping_min_eig: float
    contractive_generator: Array
    contractive_metric: Array
    contractive_balance: Array
    contractive_damping: Array
    contractive_damping_min_eig: float
    contractive_damping_max_eig: float
    contractive_frozen_damping_min_eig: float


@dataclass(frozen=True)
class RouteFreeDifferentialPassivityPath:
    points: tuple[RouteFreeDifferentialPassivityPoint, ...]


def differential_passivity_path(
    states: tuple[RouteFreeBridgeState, ...],
    *,
    L_grid: Array,
) -> RouteFreeDifferentialPassivityPath:
    grid = _f64(L_grid).reshape(-1)
    if len(states) != grid.size:
        raise ValueError("states and L_grid length mismatch")
    original_generators: list[Array] = []
    original_metrics: list[Array] = []
    contractive_generators: list[Array] = []
    contractive_metrics: list[Array] = []
    for state in states:
        original = q_sector_history_system(state.kernel)
        contractive = contractive_history_system_from_kernel(state.kernel)
        original_generators.append(_c128(original.generator))
        original_metrics.append(_c128(q_energy_matrix(state)))
        contractive_generators.append(_c128(contractive.generator))
        contractive_metrics.append(_c128(contractive.metric))

    original_derivs = _finite_derivative(tuple(original_metrics), grid)
    contractive_derivs = _finite_derivative(tuple(contractive_metrics), grid)

    points: list[RouteFreeDifferentialPassivityPoint] = []
    for idx, L in enumerate(grid):
        a_o = original_generators[idx]
        m_o = _hermitize(original_metrics[idx])
        dm_o = _hermitize(original_derivs[idx])
        frozen_o = _hermitize(a_o.conj().T @ m_o + m_o @ a_o)
        balance_o = _hermitize(frozen_o + dm_o)
        damping_o = _hermitize(-balance_o)
        frozen_damping_o = _hermitize(-frozen_o)

        a_c = contractive_generators[idx]
        m_c = _hermitize(contractive_metrics[idx])
        dm_c = _hermitize(contractive_derivs[idx])
        frozen_c = _hermitize(a_c.conj().T @ m_c + m_c @ a_c)
        balance_c = _hermitize(frozen_c + dm_c)
        damping_c = _hermitize(-balance_c)
        frozen_damping_c = _hermitize(-frozen_c)

        points.append(
            RouteFreeDifferentialPassivityPoint(
                L=float(L),
                original_generator=a_o,
                original_energy_metric=m_o,
                original_balance=balance_o,
                original_damping=damping_o,
                original_damping_min_eig=float(np.min(np.linalg.eigvalsh(damping_o)).real),
                original_damping_max_eig=float(np.max(np.linalg.eigvalsh(damping_o)).real),
                original_frozen_damping_min_eig=float(np.min(np.linalg.eigvalsh(frozen_damping_o)).real),
                contractive_generator=a_c,
                contractive_metric=m_c,
                contractive_balance=balance_c,
                contractive_damping=damping_c,
                contractive_damping_min_eig=float(np.min(np.linalg.eigvalsh(damping_c)).real),
                contractive_damping_max_eig=float(np.max(np.linalg.eigvalsh(damping_c)).real),
                contractive_frozen_damping_min_eig=float(np.min(np.linalg.eigvalsh(frozen_damping_c)).real),
            )
        )
    return RouteFreeDifferentialPassivityPath(points=tuple(points))


def differential_passivity_summary(path: RouteFreeDifferentialPassivityPath) -> dict[str, float | bool | int]:
    if not path.points:
        raise ValueError("path must not be empty")
    original_min = np.asarray([point.original_damping_min_eig for point in path.points], dtype=float)
    original_max = np.asarray([point.original_damping_max_eig for point in path.points], dtype=float)
    original_frozen_min = np.asarray([point.original_frozen_damping_min_eig for point in path.points], dtype=float)
    contractive_min = np.asarray([point.contractive_damping_min_eig for point in path.points], dtype=float)
    contractive_max = np.asarray([point.contractive_damping_max_eig for point in path.points], dtype=float)
    contractive_frozen_min = np.asarray([point.contractive_frozen_damping_min_eig for point in path.points], dtype=float)
    return {
        "point_count": len(path.points),
        "original_all_differential_passive": bool(np.min(original_min) >= -1.0e-12),
        "original_differential_damping_min": float(np.min(original_min)),
        "original_differential_damping_max": float(np.max(original_max)),
        "original_frozen_damping_min": float(np.min(original_frozen_min)),
        "contractive_all_differential_passive": bool(np.min(contractive_min) >= -1.0e-12),
        "contractive_differential_damping_min": float(np.min(contractive_min)),
        "contractive_differential_damping_max": float(np.max(contractive_max)),
        "contractive_frozen_damping_min": float(np.min(contractive_frozen_min)),
    }


__all__ = [
    "RouteFreeDifferentialPassivityPath",
    "RouteFreeDifferentialPassivityPoint",
    "differential_passivity_path",
    "differential_passivity_summary",
]
