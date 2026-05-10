from __future__ import annotations

from dataclasses import dataclass

import numpy as np

import weak_route_free_kernel_core_v1 as rf
from weak_route_free_cp_dilation_v1 import auxiliary_hamiltonian_matrix, collapse_operators_from_damping
from weak_route_free_energy_frame_cp_v1 import RouteFreeEnergyFramePoint
from weak_route_free_energy_frame_cp_helpers_v1 import (
    aux_lowering_from_mode,
    auxiliary_density_from_covariance,
    exact_liouvillian_step,
    interaction_hamiltonian_from_bath_ops,
    joint_density,
    lindblad_liouvillian_matrix,
    partial_trace_auxiliary,
)

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


@dataclass(frozen=True)
class RouteFreeEnergyFrameEnlargedCPObject:
    ops: tuple[Array, ...]
    h_system: Array
    h_auxiliary: Array
    h_interaction: Array
    h_joint: Array
    collapse_ops_auxiliary: tuple[Array, ...]
    collapse_ops_joint: tuple[Array, ...]
    bath_ops: tuple[Array, ...]
    auxiliary_density: Array
    liouvillian: Array
    covariance_trace: float
    covariance_port_scale: float
    damping_min_eig: float
    damping_max_eig: float


@dataclass(frozen=True)
class RouteFreeEnergyFrameEnlargedCPPropagation:
    objects: tuple[RouteFreeEnergyFrameEnlargedCPObject, ...]
    rho_joint_history: tuple[Array, ...]
    rho_reduced_history: tuple[Array, ...]


def energy_frame_enlarged_cp_object(
    point: RouteFreeEnergyFramePoint,
    ops: tuple[Array, ...],
    *,
    h_system: Array,
) -> RouteFreeEnergyFrameEnlargedCPObject:
    excited_dim = int(point.full_energy_generator.shape[0])
    covariance = np.eye(excited_dim, dtype=np.complex128)
    rho_aux = auxiliary_density_from_covariance(covariance)
    port_scale = float(np.sqrt(excited_dim))
    bath_ops = tuple(aux_lowering_from_mode(port_scale * row) for row in point.energy_output_modes)
    collapse_aux = collapse_operators_from_damping(point.damping_matrix)
    h_aux = auxiliary_hamiltonian_matrix(point.h_aux)
    aux_dim = h_aux.shape[0]
    h_int = interaction_hamiltonian_from_bath_ops(tuple(_c128(op) for op in ops), bath_ops)
    h_sys = _hermitize(h_system)
    h_joint = _hermitize(
        np.kron(h_sys, np.eye(aux_dim, dtype=np.complex128))
        + np.kron(np.eye(rf.FLAVOR_DIM, dtype=np.complex128), h_aux)
        + h_int
    )
    collapse_joint = tuple(np.kron(np.eye(rf.FLAVOR_DIM, dtype=np.complex128), collapse) for collapse in collapse_aux)
    liouv = lindblad_liouvillian_matrix(h_joint, collapse_joint)
    damping_eigs = np.linalg.eigvalsh(_hermitize(point.damping_matrix)).real
    return RouteFreeEnergyFrameEnlargedCPObject(
        ops=tuple(_c128(op) for op in ops),
        h_system=h_sys,
        h_auxiliary=_c128(h_aux),
        h_interaction=_c128(h_int),
        h_joint=_c128(h_joint),
        collapse_ops_auxiliary=tuple(_c128(op) for op in collapse_aux),
        collapse_ops_joint=tuple(_c128(op) for op in collapse_joint),
        bath_ops=tuple(_c128(op) for op in bath_ops),
        auxiliary_density=_c128(rho_aux),
        liouvillian=_c128(liouv),
        covariance_trace=float(excited_dim),
        covariance_port_scale=port_scale,
        damping_min_eig=float(np.min(damping_eigs)),
        damping_max_eig=float(np.max(damping_eigs)),
    )


def propagate_energy_frame_enlarged_cp(
    points: tuple[RouteFreeEnergyFramePoint, ...],
    ops: tuple[Array, ...],
    h_systems: tuple[Array, ...],
    *,
    rho_system0: Array,
) -> RouteFreeEnergyFrameEnlargedCPPropagation:
    if len(points) != len(h_systems):
        raise ValueError("points and h_systems length mismatch")
    if len(points) < 2:
        raise ValueError("at least two points are required")
    objects = tuple(
        energy_frame_enlarged_cp_object(point, ops, h_system=h_system)
        for point, h_system in zip(points, h_systems)
    )
    rho_joint = joint_density(rho_system0, objects[0].auxiliary_density)
    joint_history: list[Array] = [_c128(rho_joint)]
    reduced_history: list[Array] = [
        partial_trace_auxiliary(rho_joint, system_dim=rf.FLAVOR_DIM, auxiliary_dim=objects[0].h_auxiliary.shape[0])
    ]
    for idx in range(len(points) - 1):
        dL = float(points[idx + 1].L - points[idx].L)
        if dL <= 0.0:
            raise ValueError("points must have increasing L")
        rho_joint = exact_liouvillian_step(rho_joint, objects[idx].liouvillian, dL=dL)
        joint_history.append(_c128(rho_joint))
        reduced_history.append(
            partial_trace_auxiliary(
                rho_joint,
                system_dim=rf.FLAVOR_DIM,
                auxiliary_dim=objects[idx].h_auxiliary.shape[0],
            )
        )
    return RouteFreeEnergyFrameEnlargedCPPropagation(
        objects=objects,
        rho_joint_history=tuple(joint_history),
        rho_reduced_history=tuple(reduced_history),
    )


def energy_frame_enlarged_cp_object_summary(obj: RouteFreeEnergyFrameEnlargedCPObject) -> dict[str, object]:
    aux_eigs = np.linalg.eigvalsh(_hermitize(obj.auxiliary_density))
    return {
        "auxiliary_dim": int(obj.h_auxiliary.shape[0]),
        "joint_dim": int(obj.h_joint.shape[0]),
        "collapse_count": len(obj.collapse_ops_joint),
        "h_joint_hermiticity_error": float(np.linalg.norm(obj.h_joint - obj.h_joint.conj().T)),
        "h_interaction_norm": float(np.linalg.norm(obj.h_interaction)),
        "covariance_trace": float(obj.covariance_trace),
        "covariance_port_scale": float(obj.covariance_port_scale),
        "auxiliary_density_trace": float(np.trace(obj.auxiliary_density).real),
        "auxiliary_density_min_eig": float(np.min(aux_eigs).real),
        "damping_min_eig": float(obj.damping_min_eig),
        "damping_max_eig": float(obj.damping_max_eig),
    }


def energy_frame_enlarged_cp_propagation_summary(
    propagation: RouteFreeEnergyFrameEnlargedCPPropagation,
) -> dict[str, object]:
    joint_traces = np.asarray([np.trace(rho) for rho in propagation.rho_joint_history], dtype=np.complex128)
    reduced_traces = np.asarray([np.trace(rho) for rho in propagation.rho_reduced_history], dtype=np.complex128)
    joint_herm = np.asarray([np.linalg.norm(rho - rho.conj().T) for rho in propagation.rho_joint_history], dtype=float)
    reduced_herm = np.asarray([np.linalg.norm(rho - rho.conj().T) for rho in propagation.rho_reduced_history], dtype=float)
    joint_min = np.asarray(
        [np.min(np.linalg.eigvalsh(_hermitize(rho))).real for rho in propagation.rho_joint_history],
        dtype=float,
    )
    reduced_min = np.asarray(
        [np.min(np.linalg.eigvalsh(_hermitize(rho))).real for rho in propagation.rho_reduced_history],
        dtype=float,
    )
    final_reduced = propagation.rho_reduced_history[-1]
    return {
        "step_count": len(propagation.rho_joint_history) - 1,
        "max_joint_trace_error": float(np.max(np.abs(joint_traces - 1.0))),
        "max_reduced_trace_error": float(np.max(np.abs(reduced_traces - 1.0))),
        "max_joint_hermiticity_error": float(np.max(joint_herm)),
        "max_reduced_hermiticity_error": float(np.max(reduced_herm)),
        "min_joint_eig": float(np.min(joint_min)),
        "min_reduced_eig": float(np.min(reduced_min)),
        "final_reduced_diag": [float(v.real) for v in np.diag(final_reduced)],
    }


__all__ = [
    "RouteFreeEnergyFrameEnlargedCPObject",
    "RouteFreeEnergyFrameEnlargedCPPropagation",
    "energy_frame_enlarged_cp_object",
    "energy_frame_enlarged_cp_object_summary",
    "energy_frame_enlarged_cp_propagation_summary",
    "propagate_energy_frame_enlarged_cp",
]
