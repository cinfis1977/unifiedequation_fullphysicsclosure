from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_augmented_memory_v1 import commutator, lindblad_cross_dissipator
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


def lamb_shift_basis_action(rho: Array, op_i: Array, op_j: Array) -> Array:
    return _c128(-1j * commutator(_c128(op_i).conj().T @ _c128(op_j), rho))


@dataclass(frozen=True)
class RouteFreeSplitAugmentedMemory:
    system: RouteFreeQSectorHistorySystem
    ops: tuple[Array, ...]
    input_modes: Array
    output_modes: Array
    direct_dissipative_aux: Array
    adjoint_dissipative_aux: Array
    direct_lamb_aux: Array
    adjoint_lamb_aux: Array


def route_free_split_augmented_memory_with_ops(
    state: RouteFreeBridgeState,
    ops: tuple[Array, ...],
    *,
    previous: RouteFreeSplitAugmentedMemory | None = None,
) -> RouteFreeSplitAugmentedMemory:
    system = q_sector_history_system(state.kernel)
    ops_tuple = tuple(_c128(op) for op in ops)
    v = edge_mode_matrix(ops_tuple)
    input_modes = _c128(system.input_map @ v)
    output_modes = _c128(v.conj().T @ system.output_map)
    n_mode = len(ops_tuple)
    q_dim = system.generator.shape[0]
    shape = (n_mode, n_mode, q_dim, 3, 3)
    if previous is not None and previous.direct_dissipative_aux.shape == shape:
        direct_d = _c128(previous.direct_dissipative_aux)
        adjoint_d = _c128(previous.adjoint_dissipative_aux)
        direct_l = _c128(previous.direct_lamb_aux)
        adjoint_l = _c128(previous.adjoint_lamb_aux)
    else:
        zero = np.zeros(shape, dtype=np.complex128)
        direct_d = zero.copy()
        adjoint_d = zero.copy()
        direct_l = zero.copy()
        adjoint_l = zero.copy()
    return RouteFreeSplitAugmentedMemory(
        system=system,
        ops=ops_tuple,
        input_modes=input_modes,
        output_modes=output_modes,
        direct_dissipative_aux=direct_d,
        adjoint_dissipative_aux=adjoint_d,
        direct_lamb_aux=direct_l,
        adjoint_lamb_aux=adjoint_l,
    )


def zero_route_free_split_augmented_memory(state: RouteFreeBridgeState) -> RouteFreeSplitAugmentedMemory:
    return route_free_split_augmented_memory_with_ops(state, tuple(_c128(op) for op in state.lindblad_ops))


def _advance_aux(aux: Array, generator: Array, integral: Array, source: Array) -> Array:
    return _c128(np.einsum("ab,bij->aij", generator, aux) + np.einsum("ab,bij->aij", integral, source))


def exact_constant_input_split_memory_step(
    memory: RouteFreeSplitAugmentedMemory,
    rho: Array,
    *,
    dL: float,
) -> RouteFreeSplitAugmentedMemory:
    step = max(float(dL), 1.0e-12)
    exp_a = _matrix_exp_eig(memory.system.generator, step)
    int_a = _matrix_exp_bin_integral(memory.system.generator, 0.0, step)
    exp_ac = _matrix_exp_eig(memory.system.generator.conj(), step)
    int_ac = _matrix_exp_bin_integral(memory.system.generator.conj(), 0.0, step)
    n_mode = len(memory.ops)
    q_dim = memory.system.generator.shape[0]
    direct_d = np.zeros_like(memory.direct_dissipative_aux, dtype=np.complex128)
    adjoint_d = np.zeros_like(memory.adjoint_dissipative_aux, dtype=np.complex128)
    direct_l = np.zeros_like(memory.direct_lamb_aux, dtype=np.complex128)
    adjoint_l = np.zeros_like(memory.adjoint_lamb_aux, dtype=np.complex128)
    for i in range(n_mode):
        for j in range(n_mode):
            d_drive = lindblad_cross_dissipator(rho, memory.ops[i], memory.ops[j])
            l_drive = lamb_shift_basis_action(rho, memory.ops[i], memory.ops[j])
            src_direct_d = np.zeros((q_dim, 3, 3), dtype=np.complex128)
            src_adjoint_d = np.zeros((q_dim, 3, 3), dtype=np.complex128)
            src_direct_l = np.zeros((q_dim, 3, 3), dtype=np.complex128)
            src_adjoint_l = np.zeros((q_dim, 3, 3), dtype=np.complex128)
            for q in range(q_dim):
                src_direct_d[q] = memory.input_modes[q, j] * d_drive
                src_adjoint_d[q] = np.conj(memory.input_modes[q, i]) * d_drive
                src_direct_l[q] = memory.input_modes[q, j] * l_drive
                src_adjoint_l[q] = np.conj(memory.input_modes[q, i]) * l_drive
            direct_d[i, j] = _advance_aux(memory.direct_dissipative_aux[i, j], exp_a, int_a, src_direct_d)
            adjoint_d[i, j] = _advance_aux(memory.adjoint_dissipative_aux[i, j], exp_ac, int_ac, src_adjoint_d)
            direct_l[i, j] = _advance_aux(memory.direct_lamb_aux[i, j], exp_a, int_a, src_direct_l)
            adjoint_l[i, j] = _advance_aux(memory.adjoint_lamb_aux[i, j], exp_ac, int_ac, src_adjoint_l)
    return RouteFreeSplitAugmentedMemory(
        system=memory.system,
        ops=memory.ops,
        input_modes=memory.input_modes,
        output_modes=memory.output_modes,
        direct_dissipative_aux=direct_d,
        adjoint_dissipative_aux=adjoint_d,
        direct_lamb_aux=direct_l,
        adjoint_lamb_aux=adjoint_l,
    )


def route_free_split_augmented_tails(memory: RouteFreeSplitAugmentedMemory) -> tuple[Array, Array, Array]:
    n_mode = len(memory.ops)
    dissipative = np.zeros((3, 3), dtype=np.complex128)
    lamb = np.zeros((3, 3), dtype=np.complex128)
    for i in range(n_mode):
        for j in range(n_mode):
            direct_d = np.einsum("a,aij->ij", memory.output_modes[i], memory.direct_dissipative_aux[i, j])
            adjoint_d = np.einsum("a,aij->ij", memory.output_modes[j].conj(), memory.adjoint_dissipative_aux[i, j])
            direct_l = np.einsum("a,aij->ij", memory.output_modes[i], memory.direct_lamb_aux[i, j])
            adjoint_l = np.einsum("a,aij->ij", memory.output_modes[j].conj(), memory.adjoint_lamb_aux[i, j])
            dissipative = dissipative + 0.5 * (direct_d + adjoint_d)
            lamb = lamb + (direct_l - adjoint_l) / (2.0j)
    return _c128(dissipative), _c128(lamb), _c128(dissipative + lamb)


def route_free_split_augmented_density_rhs(
    rho: Array,
    h_total: Array,
    memory: RouteFreeSplitAugmentedMemory,
) -> Array:
    _dissipative, _lamb, total_tail = route_free_split_augmented_tails(memory)
    return _c128(-1j * commutator(h_total, rho) + total_tail)


def _source_blocks(memory: RouteFreeSplitAugmentedMemory, rho: Array, i: int, j: int) -> tuple[Array, Array, Array, Array]:
    q_dim = memory.system.generator.shape[0]
    d_drive = lindblad_cross_dissipator(rho, memory.ops[i], memory.ops[j])
    l_drive = lamb_shift_basis_action(rho, memory.ops[i], memory.ops[j])
    src_direct_d = np.zeros((q_dim, 3, 3), dtype=np.complex128)
    src_adjoint_d = np.zeros((q_dim, 3, 3), dtype=np.complex128)
    src_direct_l = np.zeros((q_dim, 3, 3), dtype=np.complex128)
    src_adjoint_l = np.zeros((q_dim, 3, 3), dtype=np.complex128)
    for q in range(q_dim):
        src_direct_d[q] = memory.input_modes[q, j] * d_drive
        src_adjoint_d[q] = np.conj(memory.input_modes[q, i]) * d_drive
        src_direct_l[q] = memory.input_modes[q, j] * l_drive
        src_adjoint_l[q] = np.conj(memory.input_modes[q, i]) * l_drive
    return src_direct_d, src_adjoint_d, src_direct_l, src_adjoint_l


def route_free_split_augmented_memory_rhs(
    memory: RouteFreeSplitAugmentedMemory,
    rho: Array,
) -> tuple[Array, Array, Array, Array]:
    n_mode = len(memory.ops)
    direct_d = np.zeros_like(memory.direct_dissipative_aux, dtype=np.complex128)
    adjoint_d = np.zeros_like(memory.adjoint_dissipative_aux, dtype=np.complex128)
    direct_l = np.zeros_like(memory.direct_lamb_aux, dtype=np.complex128)
    adjoint_l = np.zeros_like(memory.adjoint_lamb_aux, dtype=np.complex128)
    a = memory.system.generator
    ac = memory.system.generator.conj()
    for i in range(n_mode):
        for j in range(n_mode):
            src_direct_d, src_adjoint_d, src_direct_l, src_adjoint_l = _source_blocks(memory, rho, i, j)
            direct_d[i, j] = np.einsum("ab,bij->aij", a, memory.direct_dissipative_aux[i, j]) + src_direct_d
            adjoint_d[i, j] = np.einsum("ab,bij->aij", ac, memory.adjoint_dissipative_aux[i, j]) + src_adjoint_d
            direct_l[i, j] = np.einsum("ab,bij->aij", a, memory.direct_lamb_aux[i, j]) + src_direct_l
            adjoint_l[i, j] = np.einsum("ab,bij->aij", ac, memory.adjoint_lamb_aux[i, j]) + src_adjoint_l
    return _c128(direct_d), _c128(adjoint_d), _c128(direct_l), _c128(adjoint_l)


def _replace_aux(
    memory: RouteFreeSplitAugmentedMemory,
    direct_d: Array,
    adjoint_d: Array,
    direct_l: Array,
    adjoint_l: Array,
) -> RouteFreeSplitAugmentedMemory:
    return RouteFreeSplitAugmentedMemory(
        system=memory.system,
        ops=memory.ops,
        input_modes=memory.input_modes,
        output_modes=memory.output_modes,
        direct_dissipative_aux=_c128(direct_d),
        adjoint_dissipative_aux=_c128(adjoint_d),
        direct_lamb_aux=_c128(direct_l),
        adjoint_lamb_aux=_c128(adjoint_l),
    )


def rk4_step_split_augmented_density_memory(
    rho: Array,
    h_total: Array,
    memory: RouteFreeSplitAugmentedMemory,
    *,
    dL: float,
) -> tuple[Array, RouteFreeSplitAugmentedMemory]:
    step = float(dL)

    def rhs(rho_arr: Array, mem: RouteFreeSplitAugmentedMemory) -> tuple[Array, tuple[Array, Array, Array, Array]]:
        return route_free_split_augmented_density_rhs(rho_arr, h_total, mem), route_free_split_augmented_memory_rhs(mem, rho_arr)

    k1_rho, k1_aux = rhs(rho, memory)
    mem2 = _replace_aux(
        memory,
        memory.direct_dissipative_aux + 0.5 * step * k1_aux[0],
        memory.adjoint_dissipative_aux + 0.5 * step * k1_aux[1],
        memory.direct_lamb_aux + 0.5 * step * k1_aux[2],
        memory.adjoint_lamb_aux + 0.5 * step * k1_aux[3],
    )
    k2_rho, k2_aux = rhs(_c128(rho + 0.5 * step * k1_rho), mem2)
    mem3 = _replace_aux(
        memory,
        memory.direct_dissipative_aux + 0.5 * step * k2_aux[0],
        memory.adjoint_dissipative_aux + 0.5 * step * k2_aux[1],
        memory.direct_lamb_aux + 0.5 * step * k2_aux[2],
        memory.adjoint_lamb_aux + 0.5 * step * k2_aux[3],
    )
    k3_rho, k3_aux = rhs(_c128(rho + 0.5 * step * k2_rho), mem3)
    mem4 = _replace_aux(
        memory,
        memory.direct_dissipative_aux + step * k3_aux[0],
        memory.adjoint_dissipative_aux + step * k3_aux[1],
        memory.direct_lamb_aux + step * k3_aux[2],
        memory.adjoint_lamb_aux + step * k3_aux[3],
    )
    k4_rho, k4_aux = rhs(_c128(rho + step * k3_rho), mem4)
    rho_next = _c128(rho + (step / 6.0) * (k1_rho + 2.0 * k2_rho + 2.0 * k3_rho + k4_rho))
    memory_next = _replace_aux(
        memory,
        memory.direct_dissipative_aux + (step / 6.0) * (k1_aux[0] + 2.0 * k2_aux[0] + 2.0 * k3_aux[0] + k4_aux[0]),
        memory.adjoint_dissipative_aux + (step / 6.0) * (k1_aux[1] + 2.0 * k2_aux[1] + 2.0 * k3_aux[1] + k4_aux[1]),
        memory.direct_lamb_aux + (step / 6.0) * (k1_aux[2] + 2.0 * k2_aux[2] + 2.0 * k3_aux[2] + k4_aux[2]),
        memory.adjoint_lamb_aux + (step / 6.0) * (k1_aux[3] + 2.0 * k2_aux[3] + 2.0 * k3_aux[3] + k4_aux[3]),
    )
    return rho_next, memory_next


__all__ = [
    "RouteFreeSplitAugmentedMemory",
    "exact_constant_input_split_memory_step",
    "lamb_shift_basis_action",
    "rk4_step_split_augmented_density_memory",
    "route_free_split_augmented_density_rhs",
    "route_free_split_augmented_memory_rhs",
    "route_free_split_augmented_memory_with_ops",
    "route_free_split_augmented_tails",
    "zero_route_free_split_augmented_memory",
]
