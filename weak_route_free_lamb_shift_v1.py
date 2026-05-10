from __future__ import annotations

from dataclasses import dataclass

import numpy as np

import weak_route_free_kernel_v1 as rf
from weak_route_free_bridge_adapter_v1 import RouteFreeBridgeState
from weak_route_free_exact_history_kernel_v1 import edge_memory_bin, edge_mode_matrix

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def _skew_hermitian(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr - arr.conj().T)


def _traceless(a: Array) -> Array:
    h = _hermitize(a)
    return _hermitize(h - np.trace(h) / rf.FLAVOR_DIM * np.eye(rf.FLAVOR_DIM, dtype=np.complex128))


def commutator(a: Array, b: Array) -> Array:
    return _c128(a) @ _c128(b) - _c128(b) @ _c128(a)


def lindblad_cross_dissipator(rho: Array, a: Array, b: Array) -> Array:
    rho_arr = _c128(rho)
    a_arr = _c128(a)
    b_arr = _c128(b)
    ad = a_arr.conj().T
    bd = b_arr.conj().T
    mixed_left = a_arr @ rho_arr @ bd + b_arr @ rho_arr @ ad
    mixed_right = 0.5 * ((bd @ a_arr + ad @ b_arr) @ rho_arr + rho_arr @ (bd @ a_arr + ad @ b_arr))
    return _c128(mixed_left - mixed_right)


@dataclass(frozen=True)
class RouteFreeMemoryCoefficientDecomposition:
    coefficient: Array
    dissipative_matrix: Array
    lamb_shift_matrix: Array
    lamb_shift_operator: Array


def route_free_memory_coefficient_bin(
    state: RouteFreeBridgeState,
    *,
    dL: float,
    lag_index: int,
) -> Array:
    ops = tuple(_c128(op) for op in state.lindblad_ops)
    v = edge_mode_matrix(ops)
    return _c128(v.conj().T @ edge_memory_bin(state.kernel, dL=float(dL), lag_index=int(lag_index)) @ v)


def dissipative_matrix_from_coefficient(coefficient: Array) -> Array:
    return _hermitize(coefficient)


def lamb_shift_matrix_from_coefficient(coefficient: Array) -> Array:
    return _hermitize(_skew_hermitian(coefficient) / 1j)


def lamb_shift_operator_from_matrix(matrix: Array, ops: tuple[Array, ...]) -> Array:
    s = _hermitize(matrix)
    if s.shape != (len(ops), len(ops)):
        raise ValueError("Lamb-shift matrix shape must match operator count")
    out = np.zeros((rf.FLAVOR_DIM, rf.FLAVOR_DIM), dtype=np.complex128)
    for i, op_i in enumerate(ops):
        op_i_arr = _c128(op_i)
        for j, op_j in enumerate(ops):
            out = out + s[i, j] * (op_i_arr.conj().T @ _c128(op_j))
    return _traceless(out)


def decompose_memory_coefficient_bin(
    state: RouteFreeBridgeState,
    *,
    dL: float,
    lag_index: int,
) -> RouteFreeMemoryCoefficientDecomposition:
    coefficient = route_free_memory_coefficient_bin(state, dL=float(dL), lag_index=int(lag_index))
    dissipative = dissipative_matrix_from_coefficient(coefficient)
    lamb_matrix = lamb_shift_matrix_from_coefficient(coefficient)
    lamb_op = lamb_shift_operator_from_matrix(lamb_matrix, tuple(_c128(op) for op in state.lindblad_ops))
    return RouteFreeMemoryCoefficientDecomposition(
        coefficient=_c128(coefficient),
        dissipative_matrix=_c128(dissipative),
        lamb_shift_matrix=_c128(lamb_matrix),
        lamb_shift_operator=_c128(lamb_op),
    )


def route_free_dissipative_lamb_shift_history(
    state: RouteFreeBridgeState,
    *,
    dL: float,
    max_lags: int,
) -> tuple[Array, tuple[Array, ...], tuple[Array, ...]]:
    lag_count = max(int(max_lags), 0) + 1
    n_mode = len(state.lindblad_ops)
    dissipative_weights = np.zeros((lag_count, n_mode, n_mode), dtype=np.complex128)
    lamb_shift_ops: list[Array] = []
    for lag in range(lag_count):
        dec = decompose_memory_coefficient_bin(state, dL=float(dL), lag_index=lag)
        dissipative_weights[lag] = dec.dissipative_matrix
        lamb_shift_ops.append(dec.lamb_shift_operator)
    return _c128(dissipative_weights), tuple(_c128(op) for op in lamb_shift_ops), tuple(
        _c128(op) for op in state.lindblad_ops
    )


def dissipative_action_from_matrix(rho: Array, matrix: Array, ops: tuple[Array, ...]) -> Array:
    c = _hermitize(matrix)
    out = np.zeros((rf.FLAVOR_DIM, rf.FLAVOR_DIM), dtype=np.complex128)
    for i, op_i in enumerate(ops):
        for j, op_j in enumerate(ops):
            out = out + c[i, j] * lindblad_cross_dissipator(rho, op_i, op_j)
    return _c128(out)


def lamb_shift_action(rho: Array, h_lamb: Array) -> Array:
    return _c128(-1j * commutator(_hermitize(h_lamb), rho))


def decomposed_memory_action(
    rho: Array,
    decomposition: RouteFreeMemoryCoefficientDecomposition,
    ops: tuple[Array, ...],
) -> Array:
    return _c128(
        dissipative_action_from_matrix(rho, decomposition.dissipative_matrix, ops)
        + lamb_shift_action(rho, decomposition.lamb_shift_operator)
    )


__all__ = [
    "RouteFreeMemoryCoefficientDecomposition",
    "commutator",
    "decompose_memory_coefficient_bin",
    "decomposed_memory_action",
    "dissipative_action_from_matrix",
    "dissipative_matrix_from_coefficient",
    "lamb_shift_action",
    "lamb_shift_matrix_from_coefficient",
    "lamb_shift_operator_from_matrix",
    "lindblad_cross_dissipator",
    "route_free_dissipative_lamb_shift_history",
    "route_free_memory_coefficient_bin",
]
