from __future__ import annotations

import numpy as np

import weak_route_free_kernel_core_v1 as rf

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
    return _hermitize(np.kron(_hermitize(rho_system), _hermitize(rho_auxiliary)))


def partial_trace_auxiliary(rho_joint: Array, *, system_dim: int, auxiliary_dim: int) -> Array:
    rho = _c128(rho_joint).reshape(system_dim, auxiliary_dim, system_dim, auxiliary_dim)
    return _hermitize(np.einsum("iaja->ij", rho))


def lindblad_liouvillian_matrix(hamiltonian: Array, collapse_ops: tuple[Array, ...]) -> Array:
    h = _hermitize(hamiltonian)
    n = h.shape[0]
    eye = np.eye(n, dtype=np.complex128)
    liouv = -1j * (np.kron(eye, h) - np.kron(h.T, eye))
    for collapse in collapse_ops:
        l_op = _c128(collapse)
        ldl = l_op.conj().T @ l_op
        liouv = liouv + np.kron(l_op.conj(), l_op)
        liouv = liouv - 0.5 * np.kron(eye, ldl)
        liouv = liouv - 0.5 * np.kron(ldl.T, eye)
    return _c128(liouv)


def exact_liouvillian_step(rho: Array, liouvillian: Array, *, dL: float) -> Array:
    rho_arr = _c128(rho)
    evolved = _matrix_exp_eig(liouvillian, float(dL)) @ rho_arr.reshape(-1, order="F")
    return _hermitize(evolved.reshape(rho_arr.shape, order="F"))


__all__ = [
    "aux_lowering_from_mode",
    "auxiliary_density_from_covariance",
    "exact_liouvillian_step",
    "interaction_hamiltonian_from_bath_ops",
    "joint_density",
    "lindblad_liouvillian_matrix",
    "partial_trace_auxiliary",
]
