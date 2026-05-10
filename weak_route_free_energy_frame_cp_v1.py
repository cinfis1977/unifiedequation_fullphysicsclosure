from __future__ import annotations

from dataclasses import dataclass
from typing import Protocol

import numpy as np

from weak_route_free_cp_dilation_v1 import collapse_operators_from_damping, positive_sqrt_and_inverse
from weak_route_free_exact_history_kernel_v1 import edge_mode_matrix, q_sector_history_system
from weak_route_free_physical_q_covariance_v1 import q_energy_covariance, q_energy_matrix
from weak_route_free_kernel_core_v1 import RouteFreeWeakKernel

Array = np.ndarray


class RouteFreeKernelCarrier(Protocol):
    kernel: RouteFreeWeakKernel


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
class RouteFreeEnergyFramePoint:
    L: float
    original_generator: Array
    original_output_modes: Array
    original_covariance: Array
    energy_metric: Array
    sqrt_energy: Array
    inv_sqrt_energy: Array
    bare_energy_generator: Array
    energy_gauge: Array
    full_energy_generator: Array
    energy_output_modes: Array
    h_aux: Array
    damping_matrix: Array
    damping_min_eig: float
    damping_max_eig: float
    spectral_abscissa: float
    collapse_count: int
    collapse_reconstruction_error: float


@dataclass(frozen=True)
class RouteFreeEnergyFrameCPPath:
    points: tuple[RouteFreeEnergyFramePoint, ...]
    original_correlation_points: tuple[Array, ...]
    bare_energy_correlation_points: tuple[Array, ...]
    full_energy_correlation_points: tuple[Array, ...]


def _path_propagators(points: tuple[RouteFreeEnergyFramePoint, ...], attr: str) -> tuple[Array, ...]:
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


def energy_frame_points(
    states: tuple[RouteFreeKernelCarrier, ...],
    ops: tuple[Array, ...],
    *,
    L_grid: Array,
    tol: float = 1.0e-12,
) -> tuple[RouteFreeEnergyFramePoint, ...]:
    grid = _f64(L_grid).reshape(-1)
    if len(states) != grid.size:
        raise ValueError("states and L_grid length mismatch")
    v = edge_mode_matrix(tuple(_c128(op) for op in ops))

    original_generators: list[Array] = []
    original_outputs: list[Array] = []
    original_covariances: list[Array] = []
    energy_metrics: list[Array] = []
    sqrt_metrics: list[Array] = []
    inv_sqrt_metrics: list[Array] = []
    bare_generators: list[Array] = []
    energy_outputs: list[Array] = []
    for state in states:
        original = q_sector_history_system(state.kernel)
        energy = q_energy_matrix(state)
        sqrt_e, inv_sqrt_e = positive_sqrt_and_inverse(energy, tol=tol)
        original_generators.append(_c128(original.generator))
        original_outputs.append(_c128(v.conj().T @ original.output_map))
        original_covariances.append(_c128(q_energy_covariance(state)))
        energy_metrics.append(_c128(energy))
        sqrt_metrics.append(_c128(sqrt_e))
        inv_sqrt_metrics.append(_c128(inv_sqrt_e))
        bare_generators.append(_c128(sqrt_e @ original.generator @ inv_sqrt_e))
        energy_outputs.append(_c128(v.conj().T @ original.output_map @ inv_sqrt_e))

    sqrt_derivs = _finite_derivative(tuple(sqrt_metrics), grid)
    points: list[RouteFreeEnergyFramePoint] = []
    for idx, L in enumerate(grid):
        gauge = _c128(sqrt_derivs[idx] @ inv_sqrt_metrics[idx])
        full = _c128(bare_generators[idx] + gauge)
        h_aux = _hermitize(0.5j * (full - full.conj().T))
        damping = _hermitize(-(full + full.conj().T))
        damping_eigs = np.linalg.eigvalsh(damping).real
        spectral = np.linalg.eigvals(full)
        collapses = collapse_operators_from_damping(damping, tol=tol) if float(np.min(damping_eigs)) >= -tol else ()
        recon = np.zeros_like(damping, dtype=np.complex128)
        for collapse in collapses:
            row = _c128(collapse)[0, 1:]
            recon = recon + np.outer(row.conj(), row)
        recon_error = float(np.linalg.norm(recon - damping)) if collapses else float("nan")
        points.append(
            RouteFreeEnergyFramePoint(
                L=float(L),
                original_generator=original_generators[idx],
                original_output_modes=original_outputs[idx],
                original_covariance=original_covariances[idx],
                energy_metric=energy_metrics[idx],
                sqrt_energy=sqrt_metrics[idx],
                inv_sqrt_energy=inv_sqrt_metrics[idx],
                bare_energy_generator=bare_generators[idx],
                energy_gauge=gauge,
                full_energy_generator=full,
                energy_output_modes=energy_outputs[idx],
                h_aux=_c128(h_aux),
                damping_matrix=_c128(damping),
                damping_min_eig=float(np.min(damping_eigs)),
                damping_max_eig=float(np.max(damping_eigs)),
                spectral_abscissa=float(np.max(spectral.real)),
                collapse_count=len(collapses),
                collapse_reconstruction_error=recon_error,
            )
        )
    return tuple(points)


def energy_frame_cp_path(
    states: tuple[RouteFreeKernelCarrier, ...],
    ops: tuple[Array, ...],
    *,
    L_grid: Array,
    tol: float = 1.0e-12,
) -> RouteFreeEnergyFrameCPPath:
    points = energy_frame_points(states, ops, L_grid=L_grid, tol=tol)
    original_props = _path_propagators(points, "original_generator")
    bare_props = _path_propagators(points, "bare_energy_generator")
    full_props = _path_propagators(points, "full_energy_generator")
    final_original_output = points[-1].original_output_modes
    final_energy_output = points[-1].energy_output_modes
    original_corr: list[Array] = []
    bare_corr: list[Array] = []
    full_corr: list[Array] = []
    eye = np.eye(points[0].full_energy_generator.shape[0], dtype=np.complex128)
    for point, u_orig, u_bare, u_full in zip(points, original_props, bare_props, full_props):
        original_corr.append(
            _c128(final_original_output @ u_orig @ point.original_covariance @ point.original_output_modes.conj().T)
        )
        bare_corr.append(_c128(final_energy_output @ u_bare @ eye @ point.energy_output_modes.conj().T))
        full_corr.append(_c128(final_energy_output @ u_full @ eye @ point.energy_output_modes.conj().T))
    return RouteFreeEnergyFrameCPPath(
        points=points,
        original_correlation_points=tuple(original_corr),
        bare_energy_correlation_points=tuple(bare_corr),
        full_energy_correlation_points=tuple(full_corr),
    )


def _history_norm(values: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(value) ** 2) for value in values)))


def _residual_norm(lhs: tuple[Array, ...], rhs: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(_c128(a) - _c128(b)) ** 2) for a, b in zip(lhs, rhs))))


def energy_frame_cp_summary(path: RouteFreeEnergyFrameCPPath) -> dict[str, object]:
    original_norm = _history_norm(path.original_correlation_points)
    bare_res = _residual_norm(path.bare_energy_correlation_points, path.original_correlation_points)
    full_res = _residual_norm(path.full_energy_correlation_points, path.original_correlation_points)
    damping_min = np.asarray([point.damping_min_eig for point in path.points], dtype=float)
    damping_max = np.asarray([point.damping_max_eig for point in path.points], dtype=float)
    spectral = np.asarray([point.spectral_abscissa for point in path.points], dtype=float)
    gauge_norm = np.asarray([np.linalg.norm(point.energy_gauge) for point in path.points], dtype=float)
    generator_norm = np.asarray([np.linalg.norm(point.bare_energy_generator) for point in path.points], dtype=float)
    collapse_counts = np.asarray([point.collapse_count for point in path.points], dtype=int)
    recon_errors = np.asarray(
        [point.collapse_reconstruction_error for point in path.points if np.isfinite(point.collapse_reconstruction_error)],
        dtype=float,
    )
    return {
        "point_count": len(path.points),
        "original_correlation_norm": original_norm,
        "bare_energy_relative_residual": bare_res / max(original_norm, 1.0e-300),
        "full_energy_gauge_relative_residual": full_res / max(original_norm, 1.0e-300),
        "all_points_gksl_passive": bool(np.min(damping_min) >= -1.0e-12),
        "damping_min_eig_min": float(np.min(damping_min)),
        "damping_max_eig_max": float(np.max(damping_max)),
        "spectral_abscissa_max": float(np.max(spectral)),
        "energy_gauge_norm_min": float(np.min(gauge_norm)),
        "energy_gauge_norm_max": float(np.max(gauge_norm)),
        "energy_gauge_over_generator_max": float(np.max(gauge_norm / np.maximum(generator_norm, 1.0e-300))),
        "collapse_count_min": int(np.min(collapse_counts)),
        "collapse_count_max": int(np.max(collapse_counts)),
        "collapse_reconstruction_error_max": float(np.max(recon_errors)) if recon_errors.size else float("nan"),
    }


__all__ = [
    "RouteFreeEnergyFrameCPPath",
    "RouteFreeEnergyFramePoint",
    "energy_frame_cp_path",
    "energy_frame_cp_summary",
    "energy_frame_points",
]
