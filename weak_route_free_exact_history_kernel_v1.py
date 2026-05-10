from __future__ import annotations

from dataclasses import dataclass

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


def _matrix_exp_bin_integral(a: Array, lo: float, hi: float) -> Array:
    a_arr = _c128(a)
    delta = _matrix_exp_eig(a_arr, float(hi)) - _matrix_exp_eig(a_arr, float(lo))
    return _c128(np.linalg.solve(a_arr, delta))


@dataclass(frozen=True)
class RouteFreeQSectorHistorySystem:
    generator: Array
    input_map: Array
    output_map: Array


def q_sector_history_system(kernel: rf.RouteFreeWeakKernel) -> RouteFreeQSectorHistorySystem:
    """Lift the Q-sector second-order equation to a first-order history system."""

    m_inv = np.linalg.inv(_c128(kernel.M_Q))
    n_q = kernel.M_Q.shape[0]
    zero = np.zeros((n_q, n_q), dtype=np.complex128)
    eye = np.eye(n_q, dtype=np.complex128)
    damping = _c128(kernel.Gamma_Q + kernel.B_Q)
    generator = _c128(
        np.block(
            [
                [zero, eye],
                [-m_inv @ _c128(kernel.K_QQ), -m_inv @ damping],
            ]
        )
    )
    input_map = _c128(np.vstack([np.zeros_like(kernel.K_EQ.conj().T), m_inv @ kernel.K_EQ.conj().T]))
    output_map = _c128(np.hstack([kernel.K_EQ, np.zeros_like(kernel.K_EQ)]))
    return RouteFreeQSectorHistorySystem(
        generator=generator,
        input_map=input_map,
        output_map=output_map,
    )


def edge_memory_bin(kernel: rf.RouteFreeWeakKernel, *, dL: float, lag_index: int) -> Array:
    """Exact finite-dimensional Q-sector impulse bin on directed edge space."""

    step = max(float(dL), 1.0e-12)
    lag = max(int(lag_index), 0)
    lo = float(lag) * step
    hi = float(lag + 1) * step
    system = q_sector_history_system(kernel)
    integral = _matrix_exp_bin_integral(system.generator, lo, hi)
    return _c128(system.output_map @ integral @ system.input_map)


def edge_mode_matrix(ops: tuple[Array, ...]) -> Array:
    if not ops:
        return np.zeros((rf.EDGE_DIM, 0), dtype=np.complex128)
    cols = [rf.edge_lift(op) for op in ops]
    return _c128(np.column_stack(cols))


def route_free_exact_history_raw_operator_history(
    state: object,
    *,
    dL: float,
    max_lags: int,
) -> tuple[Array, Array, tuple[Array, ...]]:
    """Route-free Q-sector lag kernel in raw-operator-history shape.

    The instantaneous matrix is zero because the eliminated Q-sector has been
    kept as an explicit finite-dimensional impulse response. The anti-Hermitian
    part of each lag-bin coefficient is excluded from the dissipative
    Kossakowski block; it belongs to Hamiltonian renormalization, not to the
    raw dissipator coefficient matrix consumed by the current runtime.
    """

    ops = tuple(_c128(op) for op in state.lindblad_ops)
    n_mode = len(ops)
    gamma = np.zeros((n_mode, n_mode), dtype=np.complex128)
    lag_count = max(int(max_lags), 0) + 1
    weights = np.zeros((lag_count, n_mode, n_mode), dtype=np.complex128)
    if n_mode == 0:
        return gamma, weights, ops
    v = edge_mode_matrix(ops)
    for lag in range(lag_count):
        edge_bin = edge_memory_bin(state.kernel, dL=float(dL), lag_index=lag)
        weights[lag] = _hermitize(v.conj().T @ edge_bin @ v)
    return gamma, weights, ops


def route_free_exact_history_lag_budget(
    weights: Array,
    *,
    min_lags: int,
    max_lags: int,
    tail_tol: float,
) -> int:
    w = _c128(weights)
    min_req = max(int(min_lags), 0)
    max_req = max(int(max_lags), min_req)
    if w.ndim != 3:
        raise ValueError("weights must have shape (n_lag,n_mode,n_mode)")
    norms = np.asarray([float(np.linalg.norm(w[i], ord=2)) for i in range(w.shape[0])], dtype=float)
    total = float(np.sum(norms))
    if total <= 0.0:
        return min_req
    tail = total
    for lag, norm in enumerate(norms):
        tail -= float(norm)
        if lag >= min_req and tail <= max(float(tail_tol), 0.0) * total:
            return min(lag, max_req)
    return max_req


__all__ = [
    "RouteFreeQSectorHistorySystem",
    "edge_memory_bin",
    "edge_mode_matrix",
    "q_sector_history_system",
    "route_free_exact_history_lag_budget",
    "route_free_exact_history_raw_operator_history",
]
