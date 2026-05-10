from __future__ import annotations

from dataclasses import dataclass

import numpy as np

import weak_route_free_kernel_v1 as rf
from weak_route_free_bridge_adapter_v1 import RouteFreeBridgeState
from weak_route_free_cp_dilation_v1 import (
    RouteFreeContractiveHistorySystem,
    contractive_history_system_from_kernel,
)
from weak_route_free_physical_q_covariance_v1 import contractive_physical_covariance, physical_q_covariance
from weak_route_free_response_noise_split_v1 import response_noise_ports

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def _matrix_exp_eig(a: Array, t: float) -> Array:
    vals, vecs = np.linalg.eig(_c128(a))
    inv_vecs = np.linalg.inv(vecs)
    return _c128(vecs @ np.diag(np.exp(vals * float(t))) @ inv_vecs)


def aux_lowering_from_mode(mode: Array) -> Array:
    vec = _c128(mode).reshape(-1)
    out = np.zeros((vec.size + 1, vec.size + 1), dtype=np.complex128)
    out[0, 1:] = vec
    return _c128(out)


def auxiliary_density_from_covariance(covariance: Array) -> Array:
    cov = _hermitize(covariance)
    tr = float(np.trace(cov).real)
    if tr <= 0.0:
        raise ValueError("covariance trace must be positive")
    out = np.zeros((cov.shape[0] + 1, cov.shape[1] + 1), dtype=np.complex128)
    out[1:, 1:] = cov / tr
    return _hermitize(out)


def interaction_hamiltonian_from_force_modes(ops: tuple[Array, ...], force_output_modes: Array) -> Array:
    ops_tuple = tuple(_c128(op) for op in ops)
    modes = _c128(force_output_modes)
    if modes.shape[0] != len(ops_tuple):
        raise ValueError("force_output_modes row count must match operator count")
    aux_dim = modes.shape[1] + 1
    out = np.zeros((rf.FLAVOR_DIM * aux_dim, rf.FLAVOR_DIM * aux_dim), dtype=np.complex128)
    for op, mode in zip(ops_tuple, modes):
        lower = aux_lowering_from_mode(mode)
        out = out + np.kron(op.conj().T, lower) + np.kron(op, lower.conj().T)
    return _hermitize(out)


def interaction_hamiltonian_from_bath_ops(ops: tuple[Array, ...], bath_ops: tuple[Array, ...]) -> Array:
    ops_tuple = tuple(_c128(op) for op in ops)
    bath_tuple = tuple(_c128(op) for op in bath_ops)
    if len(ops_tuple) != len(bath_tuple):
        raise ValueError("operator and bath-op counts must match")
    aux_dim = bath_tuple[0].shape[0] if bath_tuple else 1
    out = np.zeros((rf.FLAVOR_DIM * aux_dim, rf.FLAVOR_DIM * aux_dim), dtype=np.complex128)
    for op, bath in zip(ops_tuple, bath_tuple):
        out = out + np.kron(op.conj().T, bath) + np.kron(op, bath.conj().T)
    return _hermitize(out)


def joint_density(rho_system: Array, rho_auxiliary: Array) -> Array:
    rho_s = _hermitize(rho_system)
    rho_a = _hermitize(rho_auxiliary)
    return _hermitize(np.kron(rho_s, rho_a))


def partial_trace_auxiliary(rho_joint: Array, *, system_dim: int, auxiliary_dim: int) -> Array:
    rho = _c128(rho_joint).reshape(system_dim, auxiliary_dim, system_dim, auxiliary_dim)
    return _hermitize(np.einsum("iaja->ij", rho))


def lindblad_liouvillian_matrix(hamiltonian: Array, collapse_ops: tuple[Array, ...]) -> Array:
    h = _hermitize(hamiltonian)
    n = h.shape[0]
    eye = np.eye(n, dtype=np.complex128)
    liouv = -1j * (np.kron(eye, h) - np.kron(h.T, eye))
    for collapse in collapse_ops:
        l = _c128(collapse)
        ldl = l.conj().T @ l
        liouv = liouv + np.kron(l.conj(), l)
        liouv = liouv - 0.5 * np.kron(eye, ldl)
        liouv = liouv - 0.5 * np.kron(ldl.T, eye)
    return _c128(liouv)


def exact_liouvillian_step(rho: Array, liouvillian: Array, *, dL: float) -> Array:
    rho_arr = _c128(rho)
    evolved = _matrix_exp_eig(liouvillian, float(dL)) @ rho_arr.reshape(-1, order="F")
    return _hermitize(evolved.reshape(rho_arr.shape, order="F"))


@dataclass(frozen=True)
class RouteFreeEnlargedCPObject:
    system: RouteFreeContractiveHistorySystem
    ops: tuple[Array, ...]
    h_system: Array
    h_auxiliary: Array
    h_interaction: Array
    h_joint: Array
    collapse_ops: tuple[Array, ...]
    bath_ops: tuple[Array, ...]
    auxiliary_density: Array
    liouvillian: Array
    covariance_port_scale: float
    covariance_trace: float
    covariance_min_eig: float


def enlarged_cp_object(
    state: RouteFreeBridgeState,
    ops: tuple[Array, ...],
    *,
    h_system: Array,
) -> RouteFreeEnlargedCPObject:
    system = contractive_history_system_from_kernel(state.kernel)
    ports = response_noise_ports(state, ops)
    physical = physical_q_covariance(state)
    cov_tilde = contractive_physical_covariance(ports, physical)
    cov_trace = float(np.trace(_hermitize(cov_tilde)).real)
    if cov_trace <= 0.0:
        raise ValueError("physical covariance trace must be positive")
    port_scale = float(np.sqrt(cov_trace))
    rho_aux = auxiliary_density_from_covariance(cov_tilde)
    h_aux = _hermitize(system.auxiliary_hamiltonian)
    bath_ops = tuple(aux_lowering_from_mode(port_scale * row) for row in ports.force_output_modes)
    h_int = interaction_hamiltonian_from_bath_ops(tuple(_c128(op) for op in ops), bath_ops)
    aux_dim = h_aux.shape[0]
    h_sys = _hermitize(h_system)
    h_joint = _hermitize(np.kron(h_sys, np.eye(aux_dim, dtype=np.complex128)) + np.kron(np.eye(rf.FLAVOR_DIM), h_aux) + h_int)
    collapse_ops = tuple(np.kron(np.eye(rf.FLAVOR_DIM, dtype=np.complex128), collapse) for collapse in system.collapse_ops)
    liouv = lindblad_liouvillian_matrix(h_joint, tuple(_c128(collapse) for collapse in collapse_ops))
    eigs = np.linalg.eigvalsh(_hermitize(cov_tilde))
    return RouteFreeEnlargedCPObject(
        system=system,
        ops=tuple(_c128(op) for op in ops),
        h_system=h_sys,
        h_auxiliary=h_aux,
        h_interaction=h_int,
        h_joint=h_joint,
        collapse_ops=tuple(_c128(collapse) for collapse in collapse_ops),
        bath_ops=tuple(_c128(op) for op in bath_ops),
        auxiliary_density=rho_aux,
        liouvillian=liouv,
        covariance_port_scale=port_scale,
        covariance_trace=cov_trace,
        covariance_min_eig=float(np.min(eigs).real),
    )


def enlarged_cp_diagnostic_summary(obj: RouteFreeEnlargedCPObject) -> dict[str, object]:
    aux_eigs = np.linalg.eigvalsh(_hermitize(obj.auxiliary_density))
    h_joint_err = float(np.linalg.norm(obj.h_joint - obj.h_joint.conj().T))
    collapse_norm = float(np.sqrt(sum(float(np.linalg.norm(collapse) ** 2) for collapse in obj.collapse_ops)))
    return {
        "auxiliary_dim": int(obj.h_auxiliary.shape[0]),
        "joint_dim": int(obj.h_joint.shape[0]),
        "collapse_count": len(obj.collapse_ops),
        "collapse_norm": collapse_norm,
        "h_joint_hermiticity_error": h_joint_err,
        "h_interaction_norm": float(np.linalg.norm(obj.h_interaction)),
        "covariance_port_scale": float(obj.covariance_port_scale),
        "auxiliary_density_trace": float(np.trace(obj.auxiliary_density).real),
        "auxiliary_density_min_eig": float(np.min(aux_eigs).real),
        "covariance_trace": float(obj.covariance_trace),
        "covariance_min_eig": float(obj.covariance_min_eig),
    }


__all__ = [
    "RouteFreeEnlargedCPObject",
    "aux_lowering_from_mode",
    "auxiliary_density_from_covariance",
    "enlarged_cp_diagnostic_summary",
    "enlarged_cp_object",
    "exact_liouvillian_step",
    "interaction_hamiltonian_from_force_modes",
    "interaction_hamiltonian_from_bath_ops",
    "joint_density",
    "lindblad_liouvillian_matrix",
    "partial_trace_auxiliary",
]
