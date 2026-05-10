from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeBridgeState
from weak_route_free_exact_history_kernel_v1 import (
    RouteFreeQSectorHistorySystem,
    edge_mode_matrix,
    q_sector_history_system,
)

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _matrix_exp_eig(a: Array, t: float) -> Array:
    vals, vecs = np.linalg.eig(_c128(a))
    inv_vecs = np.linalg.inv(vecs)
    return _c128(vecs @ np.diag(np.exp(vals * float(t))) @ inv_vecs)


def _matrix_exp_bin_integral(a: Array, lo: float, hi: float) -> Array:
    a_arr = _c128(a)
    delta = _matrix_exp_eig(a_arr, float(hi)) - _matrix_exp_eig(a_arr, float(lo))
    return _c128(np.linalg.solve(a_arr, delta))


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
class RouteFreeAugmentedMemory:
    system: RouteFreeQSectorHistorySystem
    ops: tuple[Array, ...]
    input_modes: Array
    output_modes: Array
    aux: Array


def zero_route_free_augmented_memory(state: RouteFreeBridgeState) -> RouteFreeAugmentedMemory:
    system = q_sector_history_system(state.kernel)
    ops = tuple(_c128(op) for op in state.lindblad_ops)
    v = edge_mode_matrix(ops)
    input_modes = _c128(system.input_map @ v)
    output_modes = _c128(v.conj().T @ system.output_map)
    n_mode = len(ops)
    q_dim = system.generator.shape[0]
    aux = np.zeros((n_mode, n_mode, q_dim, 3, 3), dtype=np.complex128)
    return RouteFreeAugmentedMemory(
        system=system,
        ops=ops,
        input_modes=input_modes,
        output_modes=output_modes,
        aux=aux,
    )


def route_free_augmented_memory_rhs(memory: RouteFreeAugmentedMemory, rho: Array) -> Array:
    n_mode = len(memory.ops)
    q_dim = memory.system.generator.shape[0]
    rhs = np.zeros_like(memory.aux, dtype=np.complex128)
    for i in range(n_mode):
        for j in range(n_mode):
            drive = lindblad_cross_dissipator(rho, memory.ops[i], memory.ops[j])
            for q in range(q_dim):
                rhs[i, j, q] = memory.input_modes[q, j] * drive
            rhs[i, j] = rhs[i, j] + np.einsum("ab,bij->aij", memory.system.generator, memory.aux[i, j])
    return _c128(rhs)


def route_free_augmented_memory_tail(memory: RouteFreeAugmentedMemory) -> Array:
    n_mode = len(memory.ops)
    out = np.zeros((3, 3), dtype=np.complex128)
    for i in range(n_mode):
        for j in range(n_mode):
            out = out + np.einsum("a,aij->ij", memory.output_modes[i], memory.aux[i, j])
    return _c128(out)


def route_free_augmented_density_rhs(
    rho: Array,
    h_total: Array,
    memory: RouteFreeAugmentedMemory,
) -> Array:
    return _c128(-1j * commutator(h_total, rho) + route_free_augmented_memory_tail(memory))


def exact_constant_input_memory_step(
    memory: RouteFreeAugmentedMemory,
    rho: Array,
    *,
    dL: float,
) -> RouteFreeAugmentedMemory:
    step = max(float(dL), 1.0e-12)
    exp_a = _matrix_exp_eig(memory.system.generator, step)
    int_a = _matrix_exp_bin_integral(memory.system.generator, 0.0, step)
    n_mode = len(memory.ops)
    q_dim = memory.system.generator.shape[0]
    aux_next = np.zeros_like(memory.aux, dtype=np.complex128)
    for i in range(n_mode):
        for j in range(n_mode):
            drive = lindblad_cross_dissipator(rho, memory.ops[i], memory.ops[j])
            source = np.zeros((q_dim, 3, 3), dtype=np.complex128)
            for q in range(q_dim):
                source[q] = memory.input_modes[q, j] * drive
            aux_next[i, j] = np.einsum("ab,bij->aij", exp_a, memory.aux[i, j]) + np.einsum(
                "ab,bij->aij",
                int_a,
                source,
            )
    return RouteFreeAugmentedMemory(
        system=memory.system,
        ops=memory.ops,
        input_modes=memory.input_modes,
        output_modes=memory.output_modes,
        aux=_c128(aux_next),
    )


def rk4_step_augmented_density_memory(
    rho: Array,
    h_total: Array,
    memory: RouteFreeAugmentedMemory,
    *,
    dL: float,
) -> tuple[Array, RouteFreeAugmentedMemory]:
    step = float(dL)

    def pack(rho_arr: Array, aux_arr: Array) -> tuple[Array, Array]:
        mem = RouteFreeAugmentedMemory(
            system=memory.system,
            ops=memory.ops,
            input_modes=memory.input_modes,
            output_modes=memory.output_modes,
            aux=_c128(aux_arr),
        )
        return route_free_augmented_density_rhs(rho_arr, h_total, mem), route_free_augmented_memory_rhs(mem, rho_arr)

    k1_rho, k1_aux = pack(rho, memory.aux)
    k2_rho, k2_aux = pack(_c128(rho + 0.5 * step * k1_rho), _c128(memory.aux + 0.5 * step * k1_aux))
    k3_rho, k3_aux = pack(_c128(rho + 0.5 * step * k2_rho), _c128(memory.aux + 0.5 * step * k2_aux))
    k4_rho, k4_aux = pack(_c128(rho + step * k3_rho), _c128(memory.aux + step * k3_aux))
    rho_next = _c128(rho + (step / 6.0) * (k1_rho + 2.0 * k2_rho + 2.0 * k3_rho + k4_rho))
    aux_next = _c128(memory.aux + (step / 6.0) * (k1_aux + 2.0 * k2_aux + 2.0 * k3_aux + k4_aux))
    return rho_next, RouteFreeAugmentedMemory(
        system=memory.system,
        ops=memory.ops,
        input_modes=memory.input_modes,
        output_modes=memory.output_modes,
        aux=aux_next,
    )


__all__ = [
    "RouteFreeAugmentedMemory",
    "commutator",
    "exact_constant_input_memory_step",
    "lindblad_cross_dissipator",
    "rk4_step_augmented_density_memory",
    "route_free_augmented_density_rhs",
    "route_free_augmented_memory_rhs",
    "route_free_augmented_memory_tail",
    "zero_route_free_augmented_memory",
]
