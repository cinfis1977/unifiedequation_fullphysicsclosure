from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeBridgeState
from weak_route_free_cp_dilation_v1 import collapse_operators_from_damping
from weak_route_free_metric_gauge_equivalence_v1 import RouteFreeMetricGaugePoint, metric_gauge_points

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


@dataclass(frozen=True)
class RouteFreeGaugedAuxiliaryGKSLPoint:
    L: float
    bare_generator: Array
    metric_gauge: Array
    full_generator: Array
    h_aux: Array
    damping_matrix: Array
    damping_min_eig: float
    damping_max_eig: float
    hermitian_part_max_eig: float
    spectral_abscissa: float
    is_gksl_passive: bool
    collapse_count: int
    collapse_reconstruction_error: float


@dataclass(frozen=True)
class RouteFreeGaugedAuxiliaryGKSLPath:
    points: tuple[RouteFreeGaugedAuxiliaryGKSLPoint, ...]


def gauged_auxiliary_gksl_point(point: RouteFreeMetricGaugePoint, *, tol: float = 1.0e-12) -> RouteFreeGaugedAuxiliaryGKSLPoint:
    full = _c128(point.full_contractive_generator)
    h_aux = _hermitize(0.5j * (full - full.conj().T))
    damping = _hermitize(-(full + full.conj().T))
    damping_eigs = np.linalg.eigvalsh(damping).real
    herm_eigs = np.linalg.eigvalsh(_hermitize(full + full.conj().T)).real
    spectral = np.linalg.eigvals(full)
    is_passive = float(np.min(damping_eigs)) >= -float(tol)
    if is_passive:
        collapses = collapse_operators_from_damping(damping, tol=tol)
        recon = np.zeros_like(damping, dtype=np.complex128)
        for collapse in collapses:
            row = _c128(collapse)[0, 1:]
            recon = recon + np.outer(row.conj(), row)
        recon_error = float(np.linalg.norm(recon - damping))
        collapse_count = len(collapses)
    else:
        recon_error = float("nan")
        collapse_count = 0
    return RouteFreeGaugedAuxiliaryGKSLPoint(
        L=float(point.L),
        bare_generator=_c128(point.bare_contractive_generator),
        metric_gauge=_c128(point.metric_gauge),
        full_generator=full,
        h_aux=_c128(h_aux),
        damping_matrix=_c128(damping),
        damping_min_eig=float(np.min(damping_eigs)),
        damping_max_eig=float(np.max(damping_eigs)),
        hermitian_part_max_eig=float(np.max(herm_eigs)),
        spectral_abscissa=float(np.max(spectral.real)),
        is_gksl_passive=bool(is_passive),
        collapse_count=int(collapse_count),
        collapse_reconstruction_error=recon_error,
    )


def gauged_auxiliary_gksl_path(
    states: tuple[RouteFreeBridgeState, ...],
    ops: tuple[Array, ...],
    *,
    L_grid: Array,
    tol: float = 1.0e-12,
) -> RouteFreeGaugedAuxiliaryGKSLPath:
    points = metric_gauge_points(states, ops, L_grid=L_grid)
    return RouteFreeGaugedAuxiliaryGKSLPath(
        points=tuple(gauged_auxiliary_gksl_point(point, tol=tol) for point in points)
    )


def gauged_auxiliary_gksl_summary(path: RouteFreeGaugedAuxiliaryGKSLPath) -> dict[str, object]:
    if not path.points:
        raise ValueError("path must not be empty")
    damping_min = np.asarray([point.damping_min_eig for point in path.points], dtype=float)
    damping_max = np.asarray([point.damping_max_eig for point in path.points], dtype=float)
    herm_max = np.asarray([point.hermitian_part_max_eig for point in path.points], dtype=float)
    spectral = np.asarray([point.spectral_abscissa for point in path.points], dtype=float)
    gauge_norm = np.asarray([np.linalg.norm(point.metric_gauge) for point in path.points], dtype=float)
    bare_norm = np.asarray([np.linalg.norm(point.bare_generator) for point in path.points], dtype=float)
    collapse_counts = np.asarray([point.collapse_count for point in path.points], dtype=int)
    recon_errors = np.asarray(
        [point.collapse_reconstruction_error for point in path.points if np.isfinite(point.collapse_reconstruction_error)],
        dtype=float,
    )
    return {
        "point_count": len(path.points),
        "all_points_gksl_passive": bool(all(point.is_gksl_passive for point in path.points)),
        "damping_min_eig_min": float(np.min(damping_min)),
        "damping_min_eig_max": float(np.max(damping_min)),
        "damping_max_eig_max": float(np.max(damping_max)),
        "hermitian_part_max_eig_max": float(np.max(herm_max)),
        "spectral_abscissa_max": float(np.max(spectral)),
        "metric_gauge_norm_min": float(np.min(gauge_norm)),
        "metric_gauge_norm_max": float(np.max(gauge_norm)),
        "metric_gauge_over_bare_generator_max": float(np.max(gauge_norm / np.maximum(bare_norm, 1.0e-300))),
        "collapse_count_min": int(np.min(collapse_counts)),
        "collapse_count_max": int(np.max(collapse_counts)),
        "collapse_reconstruction_error_max": float(np.max(recon_errors)) if recon_errors.size else float("nan"),
    }


__all__ = [
    "RouteFreeGaugedAuxiliaryGKSLPath",
    "RouteFreeGaugedAuxiliaryGKSLPoint",
    "gauged_auxiliary_gksl_path",
    "gauged_auxiliary_gksl_point",
    "gauged_auxiliary_gksl_summary",
]
