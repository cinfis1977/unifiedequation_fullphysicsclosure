from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_direct_symbolic_full_graph_generator_v1 import (
    DirectSymbolicFullGraphSpec,
    _build_full_graph_spec,
    _embed_from_local,
    _full_lift,
    _local_total_matrices,
    _orthogonal_penalty,
    _project_back,
)
from weak_uploaded_hsub_direct_symbolic_sector_term_family_v1 import (
    DirectSymbolicSectorTermFamilyWeakHSubBlocks,
    SectorizedHermitianQuadraticTermFamilies,
)
from weak_uploaded_hsub_direct_symbolic_term_family_v1 import (
    HermitianQuadraticTermArrays,
)
from weak_uploaded_hsub_local_coordinate_lift_v1 import (
    LocalCoordinateLiftedWeakHSubBlocks,
    build_local_coordinate_lifted_hsub_block_differentials,
    build_local_coordinate_lifted_hsub_blocks,
)

Array = np.ndarray


def _c128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _zeros(n: int) -> Array:
    return np.zeros((n, n), dtype=np.complex128)


@dataclass(frozen=True)
class SectorizedHermitianMatrices:
    ct: Array
    rt: Array
    bubble: Array
    plane: Array
    coup: Array
    mis: Array


def _decompose_hermitian_matrix(mat: Array, *, tol: float = 1.0e-15) -> HermitianQuadraticTermArrays:
    mat = _c128(mat)
    diag = np.diag(mat)
    diag_mask = np.abs(diag) > tol
    diag_indices = np.nonzero(diag_mask)[0].astype(np.int64)
    diag_coeff = _c128(diag[diag_mask])
    iu, ju = np.triu_indices(mat.shape[0], k=1)
    vals = mat[iu, ju]
    mask = np.abs(vals) > tol
    return HermitianQuadraticTermArrays(
        diag_indices=diag_indices,
        diag_coeff=diag_coeff,
        upper_left=iu[mask].astype(np.int64),
        upper_right=ju[mask].astype(np.int64),
        upper_coeff=_c128(vals[mask]),
    )


def _sector_terms_from_matrices(sec: SectorizedHermitianMatrices) -> SectorizedHermitianQuadraticTermFamilies:
    return SectorizedHermitianQuadraticTermFamilies(
        ct_terms=_decompose_hermitian_matrix(sec.ct),
        rt_terms=_decompose_hermitian_matrix(sec.rt),
        bubble_terms=_decompose_hermitian_matrix(sec.bubble),
        plane_terms=_decompose_hermitian_matrix(sec.plane),
        coup_terms=_decompose_hermitian_matrix(sec.coup),
        mis_terms=_decompose_hermitian_matrix(sec.mis),
    )


def _sum_sector_matrices(sec: SectorizedHermitianMatrices) -> Array:
    return _c128(sec.ct + sec.rt + sec.bubble + sec.plane + sec.coup + sec.mis)


def _sector_mask_matrix(n: int, rows: Array, cols: Array) -> Array:
    mask = np.zeros((n, n), dtype=bool)
    if rows.size and cols.size:
        mask[np.ix_(rows, cols)] = True
    return mask


def _sectorize_matrix(mat: Array, groups: tuple[Array, Array, Array, Array]) -> SectorizedHermitianMatrices:
    mat = _c128(mat)
    n = mat.shape[0]
    edge, bubble, plane, rt = groups

    ct_mask = _sector_mask_matrix(n, edge, edge)
    bubble_mask = _sector_mask_matrix(n, bubble, bubble)
    plane_mask = _sector_mask_matrix(n, plane, plane)
    rt_mask = _sector_mask_matrix(n, rt, rt)
    sector_core = ct_mask | bubble_mask | plane_mask | rt_mask

    coup_mask = np.zeros((n, n), dtype=bool)
    all_groups = (edge, bubble, plane, rt)
    for i in range(len(all_groups)):
        for j in range(i + 1, len(all_groups)):
            coup_mask |= _sector_mask_matrix(n, all_groups[i], all_groups[j])
            coup_mask |= _sector_mask_matrix(n, all_groups[j], all_groups[i])

    ct = _c128(np.where(ct_mask, mat, 0.0))
    bubble_m = _c128(np.where(bubble_mask, mat, 0.0))
    plane_m = _c128(np.where(plane_mask, mat, 0.0))
    rt_m = _c128(np.where(rt_mask, mat, 0.0))
    coup = _c128(np.where(coup_mask, mat, 0.0))
    covered = ct + bubble_m + plane_m + rt_m + coup
    mis = _c128(mat - covered)
    return SectorizedHermitianMatrices(
        ct=ct,
        rt=rt_m,
        bubble=bubble_m,
        plane=plane_m,
        coup=coup,
        mis=mis,
    )


def _local_group_indices(local: LocalCoordinateLiftedWeakHSubBlocks) -> tuple[Array, Array, Array, Array]:
    edge: list[int] = []
    bubble: list[int] = []
    plane: list[int] = []
    rt: list[int] = []
    for idx, label in enumerate(local.coordinate_labels):
        if label.startswith("x_"):
            edge.append(idx)
        elif label in {"q", "b"}:
            bubble.append(idx)
        elif label in {"phi", "tau", "kappa"}:
            plane.append(idx)
        elif label.startswith("y_"):
            rt.append(idx)
    return (
        np.asarray(edge, dtype=np.int64),
        np.asarray(bubble, dtype=np.int64),
        np.asarray(plane, dtype=np.int64),
        np.asarray(rt, dtype=np.int64),
    )


def _local_sector_matrices(local: LocalCoordinateLiftedWeakHSubBlocks) -> tuple[SectorizedHermitianMatrices, ...]:
    groups = _local_group_indices(local)
    local_mats = _local_total_matrices(local)
    return tuple(_sectorize_matrix(mat, groups) for mat in local_mats)


def _zeros_sector(n: int) -> SectorizedHermitianMatrices:
    z = _zeros(n)
    return SectorizedHermitianMatrices(ct=z.copy(), rt=z.copy(), bubble=z.copy(), plane=z.copy(), coup=z.copy(), mis=z.copy())


def _add_sector(a: SectorizedHermitianMatrices, b: SectorizedHermitianMatrices) -> SectorizedHermitianMatrices:
    return SectorizedHermitianMatrices(
        ct=_c128(a.ct + b.ct),
        rt=_c128(a.rt + b.rt),
        bubble=_c128(a.bubble + b.bubble),
        plane=_c128(a.plane + b.plane),
        coup=_c128(a.coup + b.coup),
        mis=_c128(a.mis + b.mis),
    )


def _lift_local_sectors(
    local_secs: tuple[SectorizedHermitianMatrices, ...],
    lift: Array,
) -> tuple[SectorizedHermitianMatrices, ...]:
    out: list[SectorizedHermitianMatrices] = []
    for sec in local_secs:
        out.append(
            SectorizedHermitianMatrices(
                ct=_embed_from_local(sec.ct, lift, None),
                rt=_embed_from_local(sec.rt, lift, None),
                bubble=_embed_from_local(sec.bubble, lift, None),
                plane=_embed_from_local(sec.plane, lift, None),
                coup=_embed_from_local(sec.coup, lift, None),
                mis=_embed_from_local(sec.mis, lift, None),
            )
        )
    return tuple(out)


def _extra_symbolic_sector_matrices(
    spec: DirectSymbolicFullGraphSpec,
    *,
    weights: Array,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    geom_scale: float,
    aux_scale: float,
    sheet_scale: float,
    channel_type: str,
) -> tuple[SectorizedHermitianMatrices, ...]:
    n = spec.full_dim
    K = _zeros_sector(n)
    M = _zeros_sector(n)
    Gamma = _zeros_sector(n)
    B = _zeros_sector(n)

    weights = np.asarray(weights, dtype=float)
    delays = np.asarray(delays, dtype=float)
    locks = np.asarray(locks, dtype=float)
    gates = np.asarray(gates, dtype=float)
    holos = np.asarray(holos, dtype=float)
    lock_def = np.clip(1.0 - locks, 0.0, None)
    delay2 = delays**2
    gate2 = gates**2
    holo2 = holos**2
    mean_delay2 = float(np.mean(delay2))
    mean_lock = float(np.mean(lock_def))
    mean_gate2 = float(np.mean(gate2))
    mean_holo2 = float(np.mean(holo2))

    for i, idx_b2 in enumerate(spec.secondary_b_indices):
        idx_q = spec.q_indices[i]
        idx_b = spec.b_indices[i]
        idx_phi = spec.phi_indices[i]
        idx_tau = spec.tau_indices[i]
        k_diag = 1.10 + 0.18 * aux_scale + 0.08 * mean_delay2 + 0.05 * mean_lock
        K.bubble[idx_b2, idx_b2] += k_diag
        qb = -(0.10 + 0.04 * aux_scale + 0.02 * abs(delays[i]))
        bb = -(0.16 + 0.06 * aux_scale + 0.03 * lock_def[i])
        pb = -(0.04 + 0.02 * mean_gate2)
        tb = -(0.03 + 0.02 * mean_lock)
        for left, val in ((idx_q, qb), (idx_b, bb)):
            K.bubble[left, idx_b2] += val
            K.bubble[idx_b2, left] += val
        for left, val in ((idx_phi, pb), (idx_tau, tb)):
            K.coup[left, idx_b2] += val
            K.coup[idx_b2, left] += val
        M.bubble[idx_b2, idx_b2] += 1.05 + 0.07 * aux_scale + 0.04 * mean_delay2
        g_scale = 0.038 + 0.012 * aux_scale + 0.006 * mean_lock
        if str(channel_type) == "disappearance":
            g_scale *= 1.0 + 0.25 * geom_scale
        Gamma.bubble[idx_b2, idx_b2] += g_scale
        B.bubble[idx_b2, idx_b2] += 0.008 + 0.003 * aux_scale + 0.002 * mean_holo2

    for pair_idx, sl in enumerate(spec.relay_pair_slices):
        i, j = spec.route_pairs[pair_idx]
        idx = np.arange(sl.start, sl.stop, dtype=int)
        coh = np.sqrt(max(weights[i] * weights[j], 0.0))
        lock_avg = 0.5 * (locks[i] + locks[j])
        delay_avg = 0.5 * (abs(delays[i]) + abs(delays[j]))
        gate_avg = 0.5 * (abs(gates[i]) + abs(gates[j]))
        holo_avg = 0.5 * (abs(holos[i]) + abs(holos[j]))
        diag = 0.62 + 0.12 * geom_scale * coh + 0.08 * sheet_scale + 0.05 * (1.0 - lock_avg + delay_avg)
        for a in range(16):
            K.rt[idx[a], idx[a]] += diag
        for a in range(16):
            for b in range(a + 1, 16):
                weight = -(0.010 + 0.008 * coh + 0.004 * gate_avg + 0.003 * holo_avg)
                if (a // 4) == (b // 4):
                    weight *= 1.35
                K.rt[idx[a], idx[b]] += weight
                K.rt[idx[b], idx[a]] += weight
        M.rt[np.ix_(idx, idx)] += (0.78 + 0.05 * sheet_scale) * np.eye(16, dtype=np.complex128)
        Gamma.rt[np.ix_(idx, idx)] += (0.022 + 0.008 * sheet_scale + 0.004 * delay_avg) * np.eye(16, dtype=np.complex128)
        phase_bias = 0.0025 + 0.002 * holo_avg + 0.001 * gate_avg
        B.rt[np.ix_(idx, idx)] += phase_bias * np.eye(16, dtype=np.complex128)

    return M, Gamma, B, K


def _signed_abs_derivative(values: Array, d_values: Array) -> Array:
    values = np.asarray(values, dtype=float)
    d_values = np.asarray(d_values, dtype=float)
    out = np.zeros_like(values, dtype=float)
    mask = np.abs(values) > 1.0e-12
    out[mask] = np.sign(values[mask]) * d_values[mask]
    return out


def _extra_symbolic_sector_matrices_differential(
    spec: DirectSymbolicFullGraphSpec,
    *,
    weights: Array,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    d_delays: Array,
    d_locks: Array,
    d_gates: Array,
    d_holos: Array,
    geom_scale: float,
    channel_type: str,
) -> tuple[SectorizedHermitianMatrices, ...]:
    n = spec.full_dim
    K = _zeros_sector(n)
    M = _zeros_sector(n)
    Gamma = _zeros_sector(n)
    B = _zeros_sector(n)

    weights = np.asarray(weights, dtype=float)
    delays = np.asarray(delays, dtype=float)
    locks = np.asarray(locks, dtype=float)
    gates = np.asarray(gates, dtype=float)
    holos = np.asarray(holos, dtype=float)
    d_delays = np.asarray(d_delays, dtype=float)
    d_locks = np.asarray(d_locks, dtype=float)
    d_gates = np.asarray(d_gates, dtype=float)
    d_holos = np.asarray(d_holos, dtype=float)

    d_lock_def = np.where(locks < 1.0, -d_locks, 0.0)
    d_abs_delays = _signed_abs_derivative(delays, d_delays)
    d_abs_gates = _signed_abs_derivative(gates, d_gates)
    d_abs_holos = _signed_abs_derivative(holos, d_holos)
    mean_d_delay2 = float(np.mean(2.0 * delays * d_delays))
    mean_d_lock = float(np.mean(d_lock_def))
    mean_d_gate2 = float(np.mean(2.0 * gates * d_gates))
    mean_d_holo2 = float(np.mean(2.0 * holos * d_holos))

    for i, idx_b2 in enumerate(spec.secondary_b_indices):
        idx_q = spec.q_indices[i]
        idx_b = spec.b_indices[i]
        idx_phi = spec.phi_indices[i]
        idx_tau = spec.tau_indices[i]
        K.bubble[idx_b2, idx_b2] += 0.08 * mean_d_delay2 + 0.05 * mean_d_lock
        qb = -(0.02 * d_abs_delays[i])
        bb = -(0.03 * d_lock_def[i])
        pb = -(0.02 * mean_d_gate2)
        tb = -(0.02 * mean_d_lock)
        for left, val in ((idx_q, qb), (idx_b, bb)):
            K.bubble[left, idx_b2] += val
            K.bubble[idx_b2, left] += val
        for left, val in ((idx_phi, pb), (idx_tau, tb)):
            K.coup[left, idx_b2] += val
            K.coup[idx_b2, left] += val
        M.bubble[idx_b2, idx_b2] += 0.04 * mean_d_delay2
        g_scale = 0.006 * mean_d_lock
        if str(channel_type) == "disappearance":
            g_scale *= 1.0 + 0.25 * geom_scale
        Gamma.bubble[idx_b2, idx_b2] += g_scale
        B.bubble[idx_b2, idx_b2] += 0.002 * mean_d_holo2

    for pair_idx, sl in enumerate(spec.relay_pair_slices):
        i, j = spec.route_pairs[pair_idx]
        idx = np.arange(sl.start, sl.stop, dtype=int)
        delay_avg = 0.5 * (d_abs_delays[i] + d_abs_delays[j])
        lock_avg = -0.5 * (d_locks[i] + d_locks[j])
        gate_avg = 0.5 * (d_abs_gates[i] + d_abs_gates[j])
        holo_avg = 0.5 * (d_abs_holos[i] + d_abs_holos[j])
        diag = 0.05 * (delay_avg + lock_avg)
        for a in range(16):
            K.rt[idx[a], idx[a]] += diag
        Gamma.rt[np.ix_(idx, idx)] += (0.004 * delay_avg) * np.eye(16, dtype=np.complex128)
        phase_bias = 0.002 * holo_avg + 0.001 * gate_avg
        B.rt[np.ix_(idx, idx)] += phase_bias * np.eye(16, dtype=np.complex128)
        for a in range(16):
            for b in range(a + 1, 16):
                weight = -(0.004 * gate_avg + 0.003 * holo_avg)
                if (a // 4) == (b // 4):
                    weight *= 1.35
                K.rt[idx[a], idx[b]] += weight
                K.rt[idx[b], idx[a]] += weight

    return M, Gamma, B, K


def _build_direct_from_primitive(
    local: LocalCoordinateLiftedWeakHSubBlocks,
    *,
    weights: Array,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    geom_scale: float,
    aux_scale: float,
    sheet_scale: float,
    channel_type: str,
    d_delays: Array | None = None,
    d_locks: Array | None = None,
    d_gates: Array | None = None,
    d_holos: Array | None = None,
) -> DirectSymbolicSectorTermFamilyWeakHSubBlocks:
    edge_dim = len(local.edge_indices)
    spec = _build_full_graph_spec(edge_dim)
    lift = _full_lift(spec)
    local_M, local_Gamma, local_B, local_K = _local_sector_matrices(local)
    M_full_sec, Gamma_full_sec, B_full_sec, K_full_sec = _lift_local_sectors((local_M, local_Gamma, local_B, local_K), lift)

    # The full-graph orthogonal-complement penalties are explicit numerical support terms.
    M_full_sec = SectorizedHermitianMatrices(
        ct=M_full_sec.ct,
        rt=M_full_sec.rt,
        bubble=M_full_sec.bubble,
        plane=M_full_sec.plane,
        coup=M_full_sec.coup,
        mis=_c128(M_full_sec.mis + _orthogonal_penalty(lift, 1.20)),
    )
    Gamma_full_sec = SectorizedHermitianMatrices(
        ct=Gamma_full_sec.ct,
        rt=Gamma_full_sec.rt,
        bubble=Gamma_full_sec.bubble,
        plane=Gamma_full_sec.plane,
        coup=Gamma_full_sec.coup,
        mis=_c128(Gamma_full_sec.mis + _orthogonal_penalty(lift, 0.07)),
    )
    K_full_sec = SectorizedHermitianMatrices(
        ct=K_full_sec.ct,
        rt=K_full_sec.rt,
        bubble=K_full_sec.bubble,
        plane=K_full_sec.plane,
        coup=K_full_sec.coup,
        mis=_c128(K_full_sec.mis + _orthogonal_penalty(lift, 3.40)),
    )

    if d_delays is None or d_locks is None or d_gates is None or d_holos is None:
        extra_M, extra_Gamma, extra_B, extra_K = _extra_symbolic_sector_matrices(
            spec,
            weights=weights,
            delays=delays,
            locks=locks,
            gates=gates,
            holos=holos,
            geom_scale=geom_scale,
            aux_scale=aux_scale,
            sheet_scale=sheet_scale,
            channel_type=channel_type,
        )
    else:
        extra_M, extra_Gamma, extra_B, extra_K = _extra_symbolic_sector_matrices_differential(
            spec,
            weights=weights,
            delays=delays,
            locks=locks,
            gates=gates,
            holos=holos,
            d_delays=d_delays,
            d_locks=d_locks,
            d_gates=d_gates,
            d_holos=d_holos,
            geom_scale=geom_scale,
            channel_type=channel_type,
        )

    M_full_sec = _add_sector(M_full_sec, extra_M)
    Gamma_full_sec = _add_sector(Gamma_full_sec, extra_Gamma)
    B_full_sec = _add_sector(B_full_sec, extra_B)
    K_full_sec = _add_sector(K_full_sec, extra_K)

    M_full = _sum_sector_matrices(M_full_sec)
    Gamma_full = _sum_sector_matrices(Gamma_full_sec)
    B_full = _sum_sector_matrices(B_full_sec)
    K_full = _sum_sector_matrices(K_full_sec)

    M_E, M_Q, _ = _project_back(M_full, lift, edge_dim)
    Gamma_E, Gamma_Q, _ = _project_back(Gamma_full, lift, edge_dim)
    B_E, B_Q, _ = _project_back(B_full, lift, edge_dim)
    K_EE, K_QQ, K_EQ = _project_back(K_full, lift, edge_dim)

    return DirectSymbolicSectorTermFamilyWeakHSubBlocks(
        coordinate_labels_full=spec.coordinate_labels_full,
        local_coordinate_labels=local.coordinate_labels,
        M_sectors=_sector_terms_from_matrices(M_full_sec),
        Gamma_sectors=_sector_terms_from_matrices(Gamma_full_sec),
        B_sectors=_sector_terms_from_matrices(B_full_sec),
        K_sectors=_sector_terms_from_matrices(K_full_sec),
        M_full=M_full,
        Gamma_full=Gamma_full,
        B_full=B_full,
        K_full=K_full,
        M_E=_c128(M_E),
        M_Q=_c128(M_Q),
        Gamma_E=_c128(Gamma_E),
        Gamma_Q=_c128(Gamma_Q),
        B_E=_c128(B_E),
        B_Q=_c128(B_Q),
        K_EE=_c128(K_EE),
        K_QQ=_c128(K_QQ),
        K_EQ=_c128(K_EQ),
    )


def build_direct_symbolic_primitive_sector_term_family_hsub_blocks(**kwargs: object) -> DirectSymbolicSectorTermFamilyWeakHSubBlocks:
    local = build_local_coordinate_lifted_hsub_blocks(**kwargs)
    return _build_direct_from_primitive(
        local,
        weights=np.asarray(kwargs["weights"], dtype=float),
        delays=np.asarray(kwargs["delays"], dtype=float),
        locks=np.asarray(kwargs["locks"], dtype=float),
        gates=np.asarray(kwargs["gates"], dtype=float),
        holos=np.asarray(kwargs["holos"], dtype=float),
        geom_scale=float(kwargs["geom_scale"]),
        aux_scale=float(kwargs["aux_scale"]),
        sheet_scale=float(kwargs["sheet_scale"]),
        channel_type=str(kwargs["channel_type"]),
    )


def build_direct_symbolic_primitive_sector_term_family_hsub_block_differentials(**kwargs: object) -> DirectSymbolicSectorTermFamilyWeakHSubBlocks:
    local = build_local_coordinate_lifted_hsub_block_differentials(**kwargs)
    return _build_direct_from_primitive(
        local,
        weights=np.asarray(kwargs["weights"], dtype=float),
        delays=np.asarray(kwargs["delays"], dtype=float),
        locks=np.asarray(kwargs["locks"], dtype=float),
        gates=np.asarray(kwargs["gates"], dtype=float),
        holos=np.asarray(kwargs["holos"], dtype=float),
        geom_scale=float(kwargs["geom_scale"]),
        aux_scale=float(kwargs["aux_scale"]),
        sheet_scale=float(kwargs["sheet_scale"]),
        channel_type=str(kwargs["channel_type"]),
        d_delays=np.asarray(kwargs["d_delays"], dtype=float),
        d_locks=np.asarray(kwargs["d_locks"], dtype=float),
        d_gates=np.asarray(kwargs["d_gates"], dtype=float),
        d_holos=np.asarray(kwargs["d_holos"], dtype=float),
    )


__all__ = [
    "build_direct_symbolic_primitive_sector_term_family_hsub_blocks",
    "build_direct_symbolic_primitive_sector_term_family_hsub_block_differentials",
]
