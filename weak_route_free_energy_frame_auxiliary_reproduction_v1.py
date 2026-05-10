from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_cp_dilation_v1 import auxiliary_hamiltonian_matrix, collapse_operators_from_damping
from weak_route_free_energy_frame_cp_helpers_v1 import (
    aux_lowering_from_mode,
    auxiliary_density_from_covariance,
    lindblad_liouvillian_matrix,
)
from weak_route_free_energy_frame_cp_v1 import (
    RouteFreeEnergyFrameCPPath,
    RouteFreeKernelCarrier,
    energy_frame_cp_path,
)

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _matrix_exp_eig(a: Array, t: float) -> Array:
    vals, vecs = np.linalg.eig(_c128(a))
    inv_vecs = np.linalg.inv(vecs)
    return _c128(vecs @ np.diag(np.exp(vals * float(t))) @ inv_vecs)


@dataclass(frozen=True)
class RouteFreeEnergyFrameAuxiliaryPoint:
    L: float
    liouvillian: Array
    bath_ops: tuple[Array, ...]
    auxiliary_density: Array
    auxiliary_dim: int
    excited_dim: int
    covariance_trace: float
    collapse_count: int


@dataclass(frozen=True)
class RouteFreeEnergyFrameAuxiliaryReproduction:
    energy_path: RouteFreeEnergyFrameCPPath
    points: tuple[RouteFreeEnergyFrameAuxiliaryPoint, ...]
    target_points: tuple[Array, ...]
    regression_points: tuple[Array, ...]


def energy_frame_auxiliary_points(path: RouteFreeEnergyFrameCPPath) -> tuple[RouteFreeEnergyFrameAuxiliaryPoint, ...]:
    out: list[RouteFreeEnergyFrameAuxiliaryPoint] = []
    for point in path.points:
        excited_dim = int(point.full_energy_generator.shape[0])
        covariance = np.eye(excited_dim, dtype=np.complex128)
        rho_aux = auxiliary_density_from_covariance(covariance)
        port_scale = float(np.sqrt(excited_dim))
        bath_ops = tuple(aux_lowering_from_mode(port_scale * row) for row in point.energy_output_modes)
        collapse_ops = collapse_operators_from_damping(point.damping_matrix)
        h_aux = auxiliary_hamiltonian_matrix(point.h_aux)
        liouv = lindblad_liouvillian_matrix(h_aux, collapse_ops)
        out.append(
            RouteFreeEnergyFrameAuxiliaryPoint(
                L=float(point.L),
                liouvillian=_c128(liouv),
                bath_ops=tuple(_c128(op) for op in bath_ops),
                auxiliary_density=_c128(rho_aux),
                auxiliary_dim=int(rho_aux.shape[0]),
                excited_dim=excited_dim,
                covariance_trace=float(excited_dim),
                collapse_count=len(collapse_ops),
            )
        )
    return tuple(out)


def _path_liouvillian_propagators(points: tuple[RouteFreeEnergyFrameAuxiliaryPoint, ...]) -> tuple[Array, ...]:
    if not points:
        raise ValueError("points must not be empty")
    dim = points[0].liouvillian.shape[0]
    props: list[Array] = [np.eye(dim, dtype=np.complex128) for _ in points]
    props[-1] = np.eye(dim, dtype=np.complex128)
    for idx in range(len(points) - 2, -1, -1):
        dL = float(points[idx + 1].L - points[idx].L)
        if dL <= 0.0:
            raise ValueError("points must have increasing L")
        step = _matrix_exp_eig(points[idx].liouvillian, dL)
        props[idx] = _c128(props[idx + 1] @ step)
    return tuple(_c128(prop) for prop in props)


def _regression_points(points: tuple[RouteFreeEnergyFrameAuxiliaryPoint, ...]) -> tuple[Array, ...]:
    props = _path_liouvillian_propagators(points)
    final_ops = points[-1].bath_ops
    out: list[Array] = []
    for source, prop in zip(points, props):
        rho = _c128(source.auxiliary_density)
        channel = np.zeros((len(final_ops), len(source.bath_ops)), dtype=np.complex128)
        for i, final_op in enumerate(final_ops):
            b_i = _c128(final_op)
            for j, source_op in enumerate(source.bath_ops):
                initial = _c128(rho @ _c128(source_op).conj().T)
                evolved_vec = prop @ initial.reshape(-1, order="F")
                evolved = evolved_vec.reshape(initial.shape, order="F")
                channel[i, j] = np.trace(b_i @ evolved)
        out.append(_c128(channel))
    return tuple(out)


def energy_frame_auxiliary_reproduction(
    states: tuple[RouteFreeKernelCarrier, ...],
    ops: tuple[Array, ...],
    *,
    L_grid: Array,
) -> RouteFreeEnergyFrameAuxiliaryReproduction:
    energy_path = energy_frame_cp_path(states, ops, L_grid=L_grid)
    points = energy_frame_auxiliary_points(energy_path)
    regression = _regression_points(points)
    return RouteFreeEnergyFrameAuxiliaryReproduction(
        energy_path=energy_path,
        points=points,
        target_points=tuple(_c128(point) for point in energy_path.full_energy_correlation_points),
        regression_points=regression,
    )


def _history_norm(values: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(value) ** 2) for value in values)))


def _residual_norm(lhs: tuple[Array, ...], rhs: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(_c128(a) - _c128(b)) ** 2) for a, b in zip(lhs, rhs))))


def energy_frame_auxiliary_reproduction_summary(
    result: RouteFreeEnergyFrameAuxiliaryReproduction,
) -> dict[str, object]:
    target_norm = _history_norm(result.target_points)
    regression_residual = _residual_norm(result.regression_points, result.target_points)
    traces = np.asarray([point.covariance_trace for point in result.points], dtype=float)
    aux_dims = np.asarray([point.auxiliary_dim for point in result.points], dtype=int)
    excited_dims = np.asarray([point.excited_dim for point in result.points], dtype=int)
    collapse_counts = np.asarray([point.collapse_count for point in result.points], dtype=int)
    density_traces = np.asarray([np.trace(point.auxiliary_density).real for point in result.points], dtype=float)
    density_min_eigs = np.asarray(
        [np.min(np.linalg.eigvalsh(0.5 * (point.auxiliary_density + point.auxiliary_density.conj().T))).real for point in result.points],
        dtype=float,
    )
    return {
        "point_count": len(result.points),
        "target_norm": target_norm,
        "regression_relative_residual": regression_residual / max(target_norm, 1.0e-300),
        "auxiliary_dim_min": int(np.min(aux_dims)),
        "auxiliary_dim_max": int(np.max(aux_dims)),
        "excited_dim_min": int(np.min(excited_dims)),
        "excited_dim_max": int(np.max(excited_dims)),
        "constant_covariance_trace": bool(float(np.max(traces) - np.min(traces)) <= 1.0e-12),
        "covariance_trace_min": float(np.min(traces)),
        "covariance_trace_max": float(np.max(traces)),
        "auxiliary_density_trace_min": float(np.min(density_traces)),
        "auxiliary_density_trace_max": float(np.max(density_traces)),
        "auxiliary_density_min_eig_min": float(np.min(density_min_eigs)),
        "collapse_count_min": int(np.min(collapse_counts)),
        "collapse_count_max": int(np.max(collapse_counts)),
    }


__all__ = [
    "RouteFreeEnergyFrameAuxiliaryPoint",
    "RouteFreeEnergyFrameAuxiliaryReproduction",
    "energy_frame_auxiliary_points",
    "energy_frame_auxiliary_reproduction",
    "energy_frame_auxiliary_reproduction_summary",
]
