from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_direct_symbolic_contribution_term_family_v1 import (
    ContributionResolvedDirectSymbolicWeakHSubBlocks,
    _decompose_hermitian_matrix,
)
from weak_uploaded_hsub_direct_symbolic_full_graph_generator_v1 import (
    DirectSymbolicFullGraphSpec,
    _build_full_graph_spec,
)
from weak_uploaded_hsub_direct_symbolic_primitive_sector_term_family_v1 import (
    SectorizedHermitianMatrices,
    _c128,
)
from weak_uploaded_hsub_direct_symbolic_sector_term_family_v1 import (
    SectorizedHermitianQuadraticTermFamilies,
)
from weak_uploaded_hsub_direct_symbolic_contribution_term_family_v1 import (
    build_direct_symbolic_contribution_term_family_hsub_block_differentials,
    build_direct_symbolic_contribution_term_family_hsub_blocks,
)

Array = np.ndarray


def _zeros(n: int) -> Array:
    return np.zeros((n, n), dtype=np.complex128)


def _sector_terms_from_matrices(sec: SectorizedHermitianMatrices) -> SectorizedHermitianQuadraticTermFamilies:
    return SectorizedHermitianQuadraticTermFamilies(
        ct_terms=_decompose_hermitian_matrix(sec.ct),
        rt_terms=_decompose_hermitian_matrix(sec.rt),
        bubble_terms=_decompose_hermitian_matrix(sec.bubble),
        plane_terms=_decompose_hermitian_matrix(sec.plane),
        coup_terms=_decompose_hermitian_matrix(sec.coup),
        mis_terms=_decompose_hermitian_matrix(sec.mis),
    )


@dataclass(frozen=True)
class PrimitiveSourceResolvedTermFamilies:
    local_lift_terms: SectorizedHermitianQuadraticTermFamilies
    orth_support_terms: SectorizedHermitianQuadraticTermFamilies
    secondary_bubble_terms: SectorizedHermitianQuadraticTermFamilies
    relay_pair_terms: SectorizedHermitianQuadraticTermFamilies


@dataclass(frozen=True)
class SourceResolvedDirectSymbolicWeakHSubBlocks:
    coordinate_labels_full: tuple[str, ...]
    local_coordinate_labels: tuple[str, ...]
    M_contributions: PrimitiveSourceResolvedTermFamilies
    Gamma_contributions: PrimitiveSourceResolvedTermFamilies
    B_contributions: PrimitiveSourceResolvedTermFamilies
    K_contributions: PrimitiveSourceResolvedTermFamilies
    B_local_lift_matrix: Array
    B_orth_support_matrix: Array
    B_secondary_bubble_matrix: Array
    B_relay_pair_matrix: Array
    M_sectors: SectorizedHermitianQuadraticTermFamilies
    Gamma_sectors: SectorizedHermitianQuadraticTermFamilies
    B_sectors: SectorizedHermitianQuadraticTermFamilies
    K_sectors: SectorizedHermitianQuadraticTermFamilies
    M_full: Array
    Gamma_full: Array
    B_full: Array
    K_full: Array
    M_E: Array
    M_Q: Array
    Gamma_E: Array
    Gamma_Q: Array
    B_E: Array
    B_Q: Array
    K_EE: Array
    K_QQ: Array
    K_EQ: Array


def _zero_sector(n: int) -> SectorizedHermitianMatrices:
    z = _zeros(n)
    return SectorizedHermitianMatrices(ct=z.copy(), rt=z.copy(), bubble=z.copy(), plane=z.copy(), coup=z.copy(), mis=z.copy())


def _secondary_bubble_source_sector_matrices(
    spec: DirectSymbolicFullGraphSpec,
    *,
    weights: Array,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    geom_scale: float,
    aux_scale: float,
    channel_type: str,
) -> tuple[SectorizedHermitianMatrices, SectorizedHermitianMatrices, SectorizedHermitianMatrices, SectorizedHermitianMatrices]:
    n = spec.full_dim
    M = _zero_sector(n)
    Gamma = _zero_sector(n)
    B = _zero_sector(n)
    K = _zero_sector(n)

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
        K.bubble[idx_b2, idx_b2] += 1.10 + 0.18 * aux_scale + 0.08 * mean_delay2 + 0.05 * mean_lock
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
    return M, Gamma, B, K


def _relay_pair_source_sector_matrices(
    spec: DirectSymbolicFullGraphSpec,
    *,
    weights: Array,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    sheet_scale: float,
) -> tuple[SectorizedHermitianMatrices, SectorizedHermitianMatrices, SectorizedHermitianMatrices, SectorizedHermitianMatrices]:
    n = spec.full_dim
    M = _zero_sector(n)
    Gamma = _zero_sector(n)
    B = _zero_sector(n)
    K = _zero_sector(n)

    weights = np.asarray(weights, dtype=float)
    delays = np.asarray(delays, dtype=float)
    locks = np.asarray(locks, dtype=float)
    gates = np.asarray(gates, dtype=float)
    holos = np.asarray(holos, dtype=float)

    for pair_idx, sl in enumerate(spec.relay_pair_slices):
        i, j = spec.route_pairs[pair_idx]
        idx = np.arange(sl.start, sl.stop, dtype=int)
        coh = np.sqrt(max(weights[i] * weights[j], 0.0))
        lock_avg = 0.5 * (locks[i] + locks[j])
        delay_avg = 0.5 * (abs(delays[i]) + abs(delays[j]))
        gate_avg = 0.5 * (abs(gates[i]) + abs(gates[j]))
        holo_avg = 0.5 * (abs(holos[i]) + abs(holos[j]))
        diag = 0.62 + 0.12 * coh + 0.08 * sheet_scale + 0.05 * (1.0 - lock_avg + delay_avg)
        for a in idx:
            K.rt[a, a] += diag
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


def _secondary_bubble_source_sector_matrices_differential(
    spec: DirectSymbolicFullGraphSpec,
    *,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    d_delays: Array,
    d_locks: Array,
    d_gates: Array,
    d_holos: Array,
    geom_scale: float,
    aux_scale: float,
    channel_type: str,
) -> tuple[SectorizedHermitianMatrices, SectorizedHermitianMatrices, SectorizedHermitianMatrices, SectorizedHermitianMatrices]:
    n = spec.full_dim
    M = _zero_sector(n)
    Gamma = _zero_sector(n)
    B = _zero_sector(n)
    K = _zero_sector(n)

    delays = np.asarray(delays, dtype=float)
    locks = np.asarray(locks, dtype=float)
    gates = np.asarray(gates, dtype=float)
    holos = np.asarray(holos, dtype=float)
    d_delays = np.asarray(d_delays, dtype=float)
    d_locks = np.asarray(d_locks, dtype=float)
    d_gates = np.asarray(d_gates, dtype=float)
    d_holos = np.asarray(d_holos, dtype=float)
    lock_def = np.clip(1.0 - locks, 0.0, None)
    d_lock_def = np.where(locks < 1.0, -d_locks, 0.0)
    d_delay_abs = _signed_abs_derivative(delays, d_delays)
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
        qb = -(0.02 * d_delay_abs[i])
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
    return M, Gamma, B, K


def _relay_pair_source_sector_matrices_differential(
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
) -> tuple[SectorizedHermitianMatrices, SectorizedHermitianMatrices, SectorizedHermitianMatrices, SectorizedHermitianMatrices]:
    n = spec.full_dim
    M = _zero_sector(n)
    Gamma = _zero_sector(n)
    B = _zero_sector(n)
    K = _zero_sector(n)

    weights = np.asarray(weights, dtype=float)
    delays = np.asarray(delays, dtype=float)
    locks = np.asarray(locks, dtype=float)
    gates = np.asarray(gates, dtype=float)
    holos = np.asarray(holos, dtype=float)
    d_delays = np.asarray(d_delays, dtype=float)
    d_locks = np.asarray(d_locks, dtype=float)
    d_gates = np.asarray(d_gates, dtype=float)
    d_holos = np.asarray(d_holos, dtype=float)
    d_abs_delays = _signed_abs_derivative(delays, d_delays)
    d_abs_gates = _signed_abs_derivative(gates, d_gates)
    d_abs_holos = _signed_abs_derivative(holos, d_holos)

    for pair_idx, sl in enumerate(spec.relay_pair_slices):
        i, j = spec.route_pairs[pair_idx]
        idx = np.arange(sl.start, sl.stop, dtype=int)
        delay_avg = 0.5 * (d_abs_delays[i] + d_abs_delays[j])
        lock_avg = -0.5 * (d_locks[i] + d_locks[j])
        gate_avg = 0.5 * (d_abs_gates[i] + d_abs_gates[j])
        holo_avg = 0.5 * (d_abs_holos[i] + d_abs_holos[j])
        diag = 0.05 * (delay_avg + lock_avg)
        for a in idx:
            K.rt[a, a] += diag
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


def _build_source_resolved_from_base(
    base: ContributionResolvedDirectSymbolicWeakHSubBlocks,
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
) -> SourceResolvedDirectSymbolicWeakHSubBlocks:
    edge_dim = sum(1 for label in base.coordinate_labels_full if label.startswith("x_") and label.count("_") == 2) // 8
    spec = _build_full_graph_spec(edge_dim)
    sec_M, sec_Gamma, sec_B, sec_K = _secondary_bubble_source_sector_matrices(
        spec,
        weights=weights,
        delays=delays,
        locks=locks,
        gates=gates,
        holos=holos,
        geom_scale=geom_scale,
        aux_scale=aux_scale,
        channel_type=channel_type,
    )
    rel_M, rel_Gamma, rel_B, rel_K = _relay_pair_source_sector_matrices(
        spec,
        weights=weights,
        delays=delays,
        locks=locks,
        gates=gates,
        holos=holos,
        sheet_scale=sheet_scale,
    )

    M_contrib = PrimitiveSourceResolvedTermFamilies(
        local_lift_terms=base.M_contributions.local_lift_terms,
        orth_support_terms=base.M_contributions.orth_support_terms,
        secondary_bubble_terms=_sector_terms_from_matrices(sec_M),
        relay_pair_terms=_sector_terms_from_matrices(rel_M),
    )
    Gamma_contrib = PrimitiveSourceResolvedTermFamilies(
        local_lift_terms=base.Gamma_contributions.local_lift_terms,
        orth_support_terms=base.Gamma_contributions.orth_support_terms,
        secondary_bubble_terms=_sector_terms_from_matrices(sec_Gamma),
        relay_pair_terms=_sector_terms_from_matrices(rel_Gamma),
    )
    B_contrib = PrimitiveSourceResolvedTermFamilies(
        local_lift_terms=base.B_contributions.local_lift_terms,
        orth_support_terms=base.B_contributions.orth_support_terms,
        secondary_bubble_terms=_sector_terms_from_matrices(sec_B),
        relay_pair_terms=_sector_terms_from_matrices(rel_B),
    )
    K_contrib = PrimitiveSourceResolvedTermFamilies(
        local_lift_terms=base.K_contributions.local_lift_terms,
        orth_support_terms=base.K_contributions.orth_support_terms,
        secondary_bubble_terms=_sector_terms_from_matrices(sec_K),
        relay_pair_terms=_sector_terms_from_matrices(rel_K),
    )

    return SourceResolvedDirectSymbolicWeakHSubBlocks(
        coordinate_labels_full=base.coordinate_labels_full,
        local_coordinate_labels=base.local_coordinate_labels,
        M_contributions=M_contrib,
        Gamma_contributions=Gamma_contrib,
        B_contributions=B_contrib,
        K_contributions=K_contrib,
        B_local_lift_matrix=base.B_local_lift_matrix,
        B_orth_support_matrix=base.B_orth_support_matrix,
        B_secondary_bubble_matrix=_c128(sec_B.ct + sec_B.rt + sec_B.bubble + sec_B.plane + sec_B.coup + sec_B.mis),
        B_relay_pair_matrix=_c128(rel_B.ct + rel_B.rt + rel_B.bubble + rel_B.plane + rel_B.coup + rel_B.mis),
        M_sectors=base.M_sectors,
        Gamma_sectors=base.Gamma_sectors,
        B_sectors=base.B_sectors,
        K_sectors=base.K_sectors,
        M_full=base.M_full,
        Gamma_full=base.Gamma_full,
        B_full=base.B_full,
        K_full=base.K_full,
        M_E=base.M_E,
        M_Q=base.M_Q,
        Gamma_E=base.Gamma_E,
        Gamma_Q=base.Gamma_Q,
        B_E=base.B_E,
        B_Q=base.B_Q,
        K_EE=base.K_EE,
        K_QQ=base.K_QQ,
        K_EQ=base.K_EQ,
    )


def build_direct_symbolic_source_resolved_term_family_hsub_blocks(**kwargs: object) -> SourceResolvedDirectSymbolicWeakHSubBlocks:
    base = build_direct_symbolic_contribution_term_family_hsub_blocks(**kwargs)
    return _build_source_resolved_from_base(
        base,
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


def build_direct_symbolic_source_resolved_term_family_hsub_block_differentials(**kwargs: object) -> SourceResolvedDirectSymbolicWeakHSubBlocks:
    base = build_direct_symbolic_contribution_term_family_hsub_block_differentials(**kwargs)
    edge_dim = sum(1 for label in base.coordinate_labels_full if label.startswith("x_") and label.count("_") == 2) // 8
    spec = _build_full_graph_spec(edge_dim)
    sec_M, sec_Gamma, sec_B, sec_K = _secondary_bubble_source_sector_matrices_differential(
        spec,
        delays=np.asarray(kwargs["delays"], dtype=float),
        locks=np.asarray(kwargs["locks"], dtype=float),
        gates=np.asarray(kwargs["gates"], dtype=float),
        holos=np.asarray(kwargs["holos"], dtype=float),
        d_delays=np.asarray(kwargs["d_delays"], dtype=float),
        d_locks=np.asarray(kwargs["d_locks"], dtype=float),
        d_gates=np.asarray(kwargs["d_gates"], dtype=float),
        d_holos=np.asarray(kwargs["d_holos"], dtype=float),
        geom_scale=float(kwargs["geom_scale"]),
        aux_scale=float(kwargs["aux_scale"]),
        channel_type=str(kwargs["channel_type"]),
    )
    rel_M, rel_Gamma, rel_B, rel_K = _relay_pair_source_sector_matrices_differential(
        spec,
        weights=np.asarray(kwargs["weights"], dtype=float),
        delays=np.asarray(kwargs["delays"], dtype=float),
        locks=np.asarray(kwargs["locks"], dtype=float),
        gates=np.asarray(kwargs["gates"], dtype=float),
        holos=np.asarray(kwargs["holos"], dtype=float),
        d_delays=np.asarray(kwargs["d_delays"], dtype=float),
        d_locks=np.asarray(kwargs["d_locks"], dtype=float),
        d_gates=np.asarray(kwargs["d_gates"], dtype=float),
        d_holos=np.asarray(kwargs["d_holos"], dtype=float),
    )

    return SourceResolvedDirectSymbolicWeakHSubBlocks(
        coordinate_labels_full=base.coordinate_labels_full,
        local_coordinate_labels=base.local_coordinate_labels,
        M_contributions=PrimitiveSourceResolvedTermFamilies(
            local_lift_terms=base.M_contributions.local_lift_terms,
            orth_support_terms=base.M_contributions.orth_support_terms,
            secondary_bubble_terms=_sector_terms_from_matrices(sec_M),
            relay_pair_terms=_sector_terms_from_matrices(rel_M),
        ),
        Gamma_contributions=PrimitiveSourceResolvedTermFamilies(
            local_lift_terms=base.Gamma_contributions.local_lift_terms,
            orth_support_terms=base.Gamma_contributions.orth_support_terms,
            secondary_bubble_terms=_sector_terms_from_matrices(sec_Gamma),
            relay_pair_terms=_sector_terms_from_matrices(rel_Gamma),
        ),
        B_contributions=PrimitiveSourceResolvedTermFamilies(
            local_lift_terms=base.B_contributions.local_lift_terms,
            orth_support_terms=base.B_contributions.orth_support_terms,
            secondary_bubble_terms=_sector_terms_from_matrices(sec_B),
            relay_pair_terms=_sector_terms_from_matrices(rel_B),
        ),
        K_contributions=PrimitiveSourceResolvedTermFamilies(
            local_lift_terms=base.K_contributions.local_lift_terms,
            orth_support_terms=base.K_contributions.orth_support_terms,
            secondary_bubble_terms=_sector_terms_from_matrices(sec_K),
            relay_pair_terms=_sector_terms_from_matrices(rel_K),
        ),
        B_local_lift_matrix=base.B_local_lift_matrix,
        B_orth_support_matrix=base.B_orth_support_matrix,
        B_secondary_bubble_matrix=_c128(sec_B.ct + sec_B.rt + sec_B.bubble + sec_B.plane + sec_B.coup + sec_B.mis),
        B_relay_pair_matrix=_c128(rel_B.ct + rel_B.rt + rel_B.bubble + rel_B.plane + rel_B.coup + rel_B.mis),
        M_sectors=base.M_sectors,
        Gamma_sectors=base.Gamma_sectors,
        B_sectors=base.B_sectors,
        K_sectors=base.K_sectors,
        M_full=base.M_full,
        Gamma_full=base.Gamma_full,
        B_full=base.B_full,
        K_full=base.K_full,
        M_E=base.M_E,
        M_Q=base.M_Q,
        Gamma_E=base.Gamma_E,
        Gamma_Q=base.Gamma_Q,
        B_E=base.B_E,
        B_Q=base.B_Q,
        K_EE=base.K_EE,
        K_QQ=base.K_QQ,
        K_EQ=base.K_EQ,
    )


__all__ = [
    "PrimitiveSourceResolvedTermFamilies",
    "SourceResolvedDirectSymbolicWeakHSubBlocks",
    "build_direct_symbolic_source_resolved_term_family_hsub_blocks",
    "build_direct_symbolic_source_resolved_term_family_hsub_block_differentials",
]
