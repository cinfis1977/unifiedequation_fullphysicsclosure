from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_exact_history_kernel_v1 import RouteFreeQSectorHistorySystem, q_sector_history_system
from weak_route_free_kernel_core_v1 import RouteFreeWeakKernel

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


def _matrix_exp_bin_integral(a: Array, lo: float, hi: float) -> Array:
    a_arr = _c128(a)
    delta = _matrix_exp_eig(a_arr, float(hi)) - _matrix_exp_eig(a_arr, float(lo))
    return _c128(np.linalg.solve(a_arr, delta))


def solve_lyapunov_metric(generator: Array) -> Array:
    """Solve A^dagger P + P A = -I for a stable finite-dimensional A."""

    a = _c128(generator)
    n = a.shape[0]
    if a.shape != (n, n):
        raise ValueError("generator must be square")
    lhs = np.kron(np.eye(n, dtype=np.complex128), a.conj().T) + np.kron(a.T, np.eye(n, dtype=np.complex128))
    rhs = -np.eye(n, dtype=np.complex128).reshape(n * n, order="F")
    p = np.linalg.solve(lhs, rhs).reshape((n, n), order="F")
    return _hermitize(p)


def positive_sqrt_and_inverse(metric: Array, *, tol: float = 1.0e-12) -> tuple[Array, Array]:
    p = _hermitize(metric)
    vals, vecs = np.linalg.eigh(p)
    if float(np.min(vals.real)) <= float(tol):
        raise ValueError("metric is not positive definite")
    sqrt_p = _c128(vecs @ np.diag(np.sqrt(vals.real)) @ vecs.conj().T)
    inv_sqrt_p = _c128(vecs @ np.diag(1.0 / np.sqrt(vals.real)) @ vecs.conj().T)
    return sqrt_p, inv_sqrt_p


@dataclass(frozen=True)
class RouteFreeContractiveHistorySystem:
    original: RouteFreeQSectorHistorySystem
    metric: Array
    sqrt_metric: Array
    inv_sqrt_metric: Array
    generator: Array
    input_map: Array
    output_map: Array
    h_aux: Array
    damping_matrix: Array
    auxiliary_hamiltonian: Array
    collapse_ops: tuple[Array, ...]


def auxiliary_hamiltonian_matrix(h_aux: Array) -> Array:
    h = _hermitize(h_aux)
    out = np.zeros((h.shape[0] + 1, h.shape[1] + 1), dtype=np.complex128)
    out[1:, 1:] = h
    return _c128(out)


def collapse_operators_from_damping(damping: Array, *, tol: float = 1.0e-12) -> tuple[Array, ...]:
    d = _hermitize(damping)
    vals, vecs = np.linalg.eigh(d)
    out: list[Array] = []
    aux_dim = d.shape[0] + 1
    for idx, val in enumerate(vals.real):
        rate = float(val)
        if rate <= float(tol):
            continue
        op = np.zeros((aux_dim, aux_dim), dtype=np.complex128)
        op[0, 1:] = np.sqrt(rate) * vecs[:, idx].conj()
        out.append(_c128(op))
    return tuple(out)


def contractive_history_system(
    system: RouteFreeQSectorHistorySystem,
    *,
    tol: float = 1.0e-12,
) -> RouteFreeContractiveHistorySystem:
    metric = solve_lyapunov_metric(system.generator)
    sqrt_p, inv_sqrt_p = positive_sqrt_and_inverse(metric, tol=tol)
    generator = _c128(sqrt_p @ system.generator @ inv_sqrt_p)
    input_map = _c128(sqrt_p @ system.input_map)
    output_map = _c128(system.output_map @ inv_sqrt_p)
    h_aux = _hermitize(0.5j * (generator - generator.conj().T))
    damping = _hermitize(-(generator + generator.conj().T))
    return RouteFreeContractiveHistorySystem(
        original=system,
        metric=_c128(metric),
        sqrt_metric=_c128(sqrt_p),
        inv_sqrt_metric=_c128(inv_sqrt_p),
        generator=_c128(generator),
        input_map=_c128(input_map),
        output_map=_c128(output_map),
        h_aux=_c128(h_aux),
        damping_matrix=_c128(damping),
        auxiliary_hamiltonian=auxiliary_hamiltonian_matrix(h_aux),
        collapse_ops=collapse_operators_from_damping(damping, tol=tol),
    )


def contractive_history_system_from_kernel(kernel: RouteFreeWeakKernel) -> RouteFreeContractiveHistorySystem:
    return contractive_history_system(q_sector_history_system(kernel))


def edge_memory_bin_from_system(
    system: RouteFreeQSectorHistorySystem | RouteFreeContractiveHistorySystem,
    *,
    dL: float,
    lag_index: int,
) -> Array:
    step = max(float(dL), 1.0e-12)
    lag = max(int(lag_index), 0)
    lo = float(lag) * step
    hi = float(lag + 1) * step
    integral = _matrix_exp_bin_integral(system.generator, lo, hi)
    return _c128(system.output_map @ integral @ system.input_map)


__all__ = [
    "RouteFreeContractiveHistorySystem",
    "auxiliary_hamiltonian_matrix",
    "collapse_operators_from_damping",
    "contractive_history_system",
    "contractive_history_system_from_kernel",
    "edge_memory_bin_from_system",
    "positive_sqrt_and_inverse",
    "solve_lyapunov_metric",
]
