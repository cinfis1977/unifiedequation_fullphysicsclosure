from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_direct_symbolic_full_graph_generator_v1 import (
    DirectSymbolicFullGraphSpec,
    _build_full_graph_spec,
)
from weak_uploaded_hsub_direct_symbolic_source_resolved_term_family_v1 import (
    SourceResolvedDirectSymbolicWeakHSubBlocks,
    build_direct_symbolic_source_resolved_term_family_hsub_block_differentials,
    build_direct_symbolic_source_resolved_term_family_hsub_blocks,
)
from weak_uploaded_hsub_direct_symbolic_sector_term_family_v1 import (
    SectorizedHermitianQuadraticTermFamilies,
)
from weak_uploaded_hsub_direct_symbolic_term_family_v1 import (
    HermitianQuadraticTermArrays,
)

Array = np.ndarray


def _empty_terms() -> HermitianQuadraticTermArrays:
    return HermitianQuadraticTermArrays(
        diag_indices=np.zeros(0, dtype=np.int64),
        diag_coeff=np.zeros(0, dtype=np.complex128),
        upper_left=np.zeros(0, dtype=np.int64),
        upper_right=np.zeros(0, dtype=np.int64),
        upper_coeff=np.zeros(0, dtype=np.complex128),
    )


def _make_terms(
    diag_entries: list[tuple[int, complex]] | None = None,
    offdiag_entries: list[tuple[int, int, complex]] | None = None,
) -> HermitianQuadraticTermArrays:
    diag_entries = diag_entries or []
    offdiag_entries = offdiag_entries or []
    if diag_entries:
        diag_indices = np.asarray([i for i, _ in diag_entries], dtype=np.int64)
        diag_coeff = np.asarray([c for _, c in diag_entries], dtype=np.complex128)
    else:
        diag_indices = np.zeros(0, dtype=np.int64)
        diag_coeff = np.zeros(0, dtype=np.complex128)
    if offdiag_entries:
        upper_left = np.asarray([min(i, j) for i, j, _ in offdiag_entries], dtype=np.int64)
        upper_right = np.asarray([max(i, j) for i, j, _ in offdiag_entries], dtype=np.int64)
        upper_coeff = np.asarray([c for _, _, c in offdiag_entries], dtype=np.complex128)
    else:
        upper_left = np.zeros(0, dtype=np.int64)
        upper_right = np.zeros(0, dtype=np.int64)
        upper_coeff = np.zeros(0, dtype=np.complex128)
    return HermitianQuadraticTermArrays(
        diag_indices=diag_indices,
        diag_coeff=diag_coeff,
        upper_left=upper_left,
        upper_right=upper_right,
        upper_coeff=upper_coeff,
    )


@dataclass(frozen=True)
class PrimitiveLiteralSourceResolvedTermFamilies:
    local_lift_terms: SectorizedHermitianQuadraticTermFamilies
    orth_support_terms: SectorizedHermitianQuadraticTermFamilies
    secondary_bubble_terms: SectorizedHermitianQuadraticTermFamilies
    relay_pair_terms: SectorizedHermitianQuadraticTermFamilies


@dataclass(frozen=True)
class PrimitiveLiteralSourceResolvedWeakHSubBlocks:
    coordinate_labels_full: tuple[str, ...]
    local_coordinate_labels: tuple[str, ...]
    M_contributions: PrimitiveLiteralSourceResolvedTermFamilies
    Gamma_contributions: PrimitiveLiteralSourceResolvedTermFamilies
    B_contributions: PrimitiveLiteralSourceResolvedTermFamilies
    K_contributions: PrimitiveLiteralSourceResolvedTermFamilies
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


def _secondary_bubble_direct_terms(
    spec: DirectSymbolicFullGraphSpec,
    *,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    geom_scale: float,
    aux_scale: float,
    channel_type: str,
) -> tuple[SectorizedHermitianQuadraticTermFamilies, SectorizedHermitianQuadraticTermFamilies, SectorizedHermitianQuadraticTermFamilies, SectorizedHermitianQuadraticTermFamilies]:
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

    M_bubble_diag: list[tuple[int, complex]] = []
    Gamma_bubble_diag: list[tuple[int, complex]] = []
    B_bubble_diag: list[tuple[int, complex]] = []
    K_bubble_diag: list[tuple[int, complex]] = []
    K_bubble_offdiag: list[tuple[int, int, complex]] = []
    K_coup_offdiag: list[tuple[int, int, complex]] = []

    for i, idx_b2 in enumerate(spec.secondary_b_indices):
        idx_q = spec.q_indices[i]
        idx_b = spec.b_indices[i]
        idx_phi = spec.phi_indices[i]
        idx_tau = spec.tau_indices[i]
        K_bubble_diag.append((idx_b2, 1.10 + 0.18 * aux_scale + 0.08 * mean_delay2 + 0.05 * mean_lock))
        K_bubble_offdiag.append((idx_q, idx_b2, -(0.10 + 0.04 * aux_scale + 0.02 * abs(delays[i]))))
        K_bubble_offdiag.append((idx_b, idx_b2, -(0.16 + 0.06 * aux_scale + 0.03 * lock_def[i])))
        K_coup_offdiag.append((idx_phi, idx_b2, -(0.04 + 0.02 * mean_gate2)))
        K_coup_offdiag.append((idx_tau, idx_b2, -(0.03 + 0.02 * mean_lock)))
        M_bubble_diag.append((idx_b2, 1.05 + 0.07 * aux_scale + 0.04 * mean_delay2))
        g_scale = 0.038 + 0.012 * aux_scale + 0.006 * mean_lock
        if str(channel_type) == "disappearance":
            g_scale *= 1.0 + 0.25 * geom_scale
        Gamma_bubble_diag.append((idx_b2, g_scale))
        B_bubble_diag.append((idx_b2, 0.008 + 0.003 * aux_scale + 0.002 * mean_holo2))

    empty = _empty_terms()
    M_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=empty, bubble_terms=_make_terms(M_bubble_diag), plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    Gamma_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=empty, bubble_terms=_make_terms(Gamma_bubble_diag), plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    B_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=empty, bubble_terms=_make_terms(B_bubble_diag), plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    K_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty,
        rt_terms=empty,
        bubble_terms=_make_terms(K_bubble_diag, K_bubble_offdiag),
        plane_terms=empty,
        coup_terms=_make_terms(offdiag_entries=K_coup_offdiag),
        mis_terms=empty,
    )
    return M_terms, Gamma_terms, B_terms, K_terms


def _relay_pair_direct_terms(
    spec: DirectSymbolicFullGraphSpec,
    *,
    weights: Array,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    sheet_scale: float,
) -> tuple[SectorizedHermitianQuadraticTermFamilies, SectorizedHermitianQuadraticTermFamilies, SectorizedHermitianQuadraticTermFamilies, SectorizedHermitianQuadraticTermFamilies]:
    weights = np.asarray(weights, dtype=float)
    delays = np.asarray(delays, dtype=float)
    locks = np.asarray(locks, dtype=float)
    gates = np.asarray(gates, dtype=float)
    holos = np.asarray(holos, dtype=float)

    M_rt_diag: list[tuple[int, complex]] = []
    Gamma_rt_diag: list[tuple[int, complex]] = []
    B_rt_diag: list[tuple[int, complex]] = []
    K_rt_diag: list[tuple[int, complex]] = []
    K_rt_offdiag: list[tuple[int, int, complex]] = []

    for pair_idx, sl in enumerate(spec.relay_pair_slices):
        i, j = spec.route_pairs[pair_idx]
        idx = np.arange(sl.start, sl.stop, dtype=int)
        coh = np.sqrt(max(weights[i] * weights[j], 0.0))
        lock_avg = 0.5 * (locks[i] + locks[j])
        delay_avg = 0.5 * (abs(delays[i]) + abs(delays[j]))
        gate_avg = 0.5 * (abs(gates[i]) + abs(gates[j]))
        holo_avg = 0.5 * (abs(holos[i]) + abs(holos[j]))
        diag = 0.62 + 0.12 * coh + 0.08 * sheet_scale + 0.05 * (1.0 - lock_avg + delay_avg)
        for a in range(16):
            M_rt_diag.append((int(idx[a]), 0.78 + 0.05 * sheet_scale))
            Gamma_rt_diag.append((int(idx[a]), 0.022 + 0.008 * sheet_scale + 0.004 * delay_avg))
            B_rt_diag.append((int(idx[a]), 0.0025 + 0.002 * holo_avg + 0.001 * gate_avg))
            K_rt_diag.append((int(idx[a]), diag))
            for b in range(a + 1, 16):
                weight = -(0.010 + 0.008 * coh + 0.004 * gate_avg + 0.003 * holo_avg)
                if (a // 4) == (b // 4):
                    weight *= 1.35
                K_rt_offdiag.append((int(idx[a]), int(idx[b]), weight))

    empty = _empty_terms()
    M_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=_make_terms(M_rt_diag), bubble_terms=empty, plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    Gamma_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=_make_terms(Gamma_rt_diag), bubble_terms=empty, plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    B_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=_make_terms(B_rt_diag), bubble_terms=empty, plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    K_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=_make_terms(K_rt_diag, K_rt_offdiag), bubble_terms=empty, plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    return M_terms, Gamma_terms, B_terms, K_terms


def _signed_abs_derivative(values: Array, d_values: Array) -> Array:
    values = np.asarray(values, dtype=float)
    d_values = np.asarray(d_values, dtype=float)
    out = np.zeros_like(values, dtype=float)
    mask = np.abs(values) > 1.0e-12
    out[mask] = np.sign(values[mask]) * d_values[mask]
    return out


def _secondary_bubble_direct_terms_differential(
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
    channel_type: str,
) -> tuple[SectorizedHermitianQuadraticTermFamilies, SectorizedHermitianQuadraticTermFamilies, SectorizedHermitianQuadraticTermFamilies, SectorizedHermitianQuadraticTermFamilies]:
    delays = np.asarray(delays, dtype=float)
    locks = np.asarray(locks, dtype=float)
    gates = np.asarray(gates, dtype=float)
    holos = np.asarray(holos, dtype=float)
    d_delays = np.asarray(d_delays, dtype=float)
    d_locks = np.asarray(d_locks, dtype=float)
    d_gates = np.asarray(d_gates, dtype=float)
    d_holos = np.asarray(d_holos, dtype=float)
    d_lock_def = np.where(locks < 1.0, -d_locks, 0.0)
    d_delay_abs = _signed_abs_derivative(delays, d_delays)
    mean_d_delay2 = float(np.mean(2.0 * delays * d_delays))
    mean_d_lock = float(np.mean(d_lock_def))
    mean_d_gate2 = float(np.mean(2.0 * gates * d_gates))
    mean_d_holo2 = float(np.mean(2.0 * holos * d_holos))

    M_bubble_diag: list[tuple[int, complex]] = []
    Gamma_bubble_diag: list[tuple[int, complex]] = []
    B_bubble_diag: list[tuple[int, complex]] = []
    K_bubble_diag: list[tuple[int, complex]] = []
    K_bubble_offdiag: list[tuple[int, int, complex]] = []
    K_coup_offdiag: list[tuple[int, int, complex]] = []

    for i, idx_b2 in enumerate(spec.secondary_b_indices):
        idx_q = spec.q_indices[i]
        idx_b = spec.b_indices[i]
        idx_phi = spec.phi_indices[i]
        idx_tau = spec.tau_indices[i]
        K_bubble_diag.append((idx_b2, 0.08 * mean_d_delay2 + 0.05 * mean_d_lock))
        K_bubble_offdiag.append((idx_q, idx_b2, -(0.02 * d_delay_abs[i])))
        K_bubble_offdiag.append((idx_b, idx_b2, -(0.03 * d_lock_def[i])))
        K_coup_offdiag.append((idx_phi, idx_b2, -(0.02 * mean_d_gate2)))
        K_coup_offdiag.append((idx_tau, idx_b2, -(0.02 * mean_d_lock)))
        M_bubble_diag.append((idx_b2, 0.04 * mean_d_delay2))
        g_scale = 0.006 * mean_d_lock
        if str(channel_type) == "disappearance":
            g_scale *= 1.0 + 0.25 * geom_scale
        Gamma_bubble_diag.append((idx_b2, g_scale))
        B_bubble_diag.append((idx_b2, 0.002 * mean_d_holo2))

    empty = _empty_terms()
    M_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=empty, bubble_terms=_make_terms(M_bubble_diag), plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    Gamma_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=empty, bubble_terms=_make_terms(Gamma_bubble_diag), plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    B_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=empty, bubble_terms=_make_terms(B_bubble_diag), plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    K_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty,
        rt_terms=empty,
        bubble_terms=_make_terms(K_bubble_diag, K_bubble_offdiag),
        plane_terms=empty,
        coup_terms=_make_terms(offdiag_entries=K_coup_offdiag),
        mis_terms=empty,
    )
    return M_terms, Gamma_terms, B_terms, K_terms


def _relay_pair_direct_terms_differential(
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
) -> tuple[SectorizedHermitianQuadraticTermFamilies, SectorizedHermitianQuadraticTermFamilies, SectorizedHermitianQuadraticTermFamilies, SectorizedHermitianQuadraticTermFamilies]:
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

    M_rt_diag: list[tuple[int, complex]] = []
    Gamma_rt_diag: list[tuple[int, complex]] = []
    B_rt_diag: list[tuple[int, complex]] = []
    K_rt_diag: list[tuple[int, complex]] = []
    K_rt_offdiag: list[tuple[int, int, complex]] = []

    for pair_idx, sl in enumerate(spec.relay_pair_slices):
        i, j = spec.route_pairs[pair_idx]
        idx = np.arange(sl.start, sl.stop, dtype=int)
        delay_avg = 0.5 * (d_abs_delays[i] + d_abs_delays[j])
        lock_avg = -0.5 * (d_locks[i] + d_locks[j])
        gate_avg = 0.5 * (d_abs_gates[i] + d_abs_gates[j])
        holo_avg = 0.5 * (d_abs_holos[i] + d_abs_holos[j])
        for a in range(16):
            M_rt_diag.append((int(idx[a]), 0.0))
            Gamma_rt_diag.append((int(idx[a]), 0.004 * delay_avg))
            B_rt_diag.append((int(idx[a]), 0.002 * holo_avg + 0.001 * gate_avg))
            K_rt_diag.append((int(idx[a]), 0.05 * (delay_avg + lock_avg)))
            for b in range(a + 1, 16):
                weight = -(0.004 * gate_avg + 0.003 * holo_avg)
                if (a // 4) == (b // 4):
                    weight *= 1.35
                K_rt_offdiag.append((int(idx[a]), int(idx[b]), weight))

    empty = _empty_terms()
    M_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=_make_terms(M_rt_diag), bubble_terms=empty, plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    Gamma_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=_make_terms(Gamma_rt_diag), bubble_terms=empty, plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    B_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=_make_terms(B_rt_diag), bubble_terms=empty, plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    K_terms = SectorizedHermitianQuadraticTermFamilies(
        ct_terms=empty, rt_terms=_make_terms(K_rt_diag, K_rt_offdiag), bubble_terms=empty, plane_terms=empty, coup_terms=empty, mis_terms=empty
    )
    return M_terms, Gamma_terms, B_terms, K_terms


def _build_from_base(
    base: SourceResolvedDirectSymbolicWeakHSubBlocks,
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
) -> PrimitiveLiteralSourceResolvedWeakHSubBlocks:
    edge_dim = sum(1 for label in base.coordinate_labels_full if label.startswith("x_") and label.count("_") == 2) // 8
    spec = _build_full_graph_spec(edge_dim)
    sec_M, sec_Gamma, sec_B, sec_K = _secondary_bubble_direct_terms(
        spec,
        delays=delays,
        locks=locks,
        gates=gates,
        holos=holos,
        geom_scale=geom_scale,
        aux_scale=aux_scale,
        channel_type=channel_type,
    )
    rel_M, rel_Gamma, rel_B, rel_K = _relay_pair_direct_terms(
        spec,
        weights=weights,
        delays=delays,
        locks=locks,
        gates=gates,
        holos=holos,
        sheet_scale=sheet_scale,
    )

    return PrimitiveLiteralSourceResolvedWeakHSubBlocks(
        coordinate_labels_full=base.coordinate_labels_full,
        local_coordinate_labels=base.local_coordinate_labels,
        M_contributions=PrimitiveLiteralSourceResolvedTermFamilies(
            local_lift_terms=base.M_contributions.local_lift_terms,
            orth_support_terms=base.M_contributions.orth_support_terms,
            secondary_bubble_terms=sec_M,
            relay_pair_terms=rel_M,
        ),
        Gamma_contributions=PrimitiveLiteralSourceResolvedTermFamilies(
            local_lift_terms=base.Gamma_contributions.local_lift_terms,
            orth_support_terms=base.Gamma_contributions.orth_support_terms,
            secondary_bubble_terms=sec_Gamma,
            relay_pair_terms=rel_Gamma,
        ),
        B_contributions=PrimitiveLiteralSourceResolvedTermFamilies(
            local_lift_terms=base.B_contributions.local_lift_terms,
            orth_support_terms=base.B_contributions.orth_support_terms,
            secondary_bubble_terms=sec_B,
            relay_pair_terms=rel_B,
        ),
        K_contributions=PrimitiveLiteralSourceResolvedTermFamilies(
            local_lift_terms=base.K_contributions.local_lift_terms,
            orth_support_terms=base.K_contributions.orth_support_terms,
            secondary_bubble_terms=sec_K,
            relay_pair_terms=rel_K,
        ),
        B_local_lift_matrix=base.B_local_lift_matrix,
        B_orth_support_matrix=base.B_orth_support_matrix,
        B_secondary_bubble_matrix=base.B_secondary_bubble_matrix,
        B_relay_pair_matrix=base.B_relay_pair_matrix,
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


def build_direct_symbolic_primitive_source_term_family_hsub_blocks(**kwargs: object) -> PrimitiveLiteralSourceResolvedWeakHSubBlocks:
    base = build_direct_symbolic_source_resolved_term_family_hsub_blocks(**kwargs)
    return _build_from_base(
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


def build_direct_symbolic_primitive_source_term_family_hsub_block_differentials(**kwargs: object) -> PrimitiveLiteralSourceResolvedWeakHSubBlocks:
    base = build_direct_symbolic_source_resolved_term_family_hsub_block_differentials(**kwargs)
    edge_dim = sum(1 for label in base.coordinate_labels_full if label.startswith("x_") and label.count("_") == 2) // 8
    spec = _build_full_graph_spec(edge_dim)
    sec_M, sec_Gamma, sec_B, sec_K = _secondary_bubble_direct_terms_differential(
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
        channel_type=str(kwargs["channel_type"]),
    )
    rel_M, rel_Gamma, rel_B, rel_K = _relay_pair_direct_terms_differential(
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
    return PrimitiveLiteralSourceResolvedWeakHSubBlocks(
        coordinate_labels_full=base.coordinate_labels_full,
        local_coordinate_labels=base.local_coordinate_labels,
        M_contributions=PrimitiveLiteralSourceResolvedTermFamilies(
            local_lift_terms=base.M_contributions.local_lift_terms,
            orth_support_terms=base.M_contributions.orth_support_terms,
            secondary_bubble_terms=sec_M,
            relay_pair_terms=rel_M,
        ),
        Gamma_contributions=PrimitiveLiteralSourceResolvedTermFamilies(
            local_lift_terms=base.Gamma_contributions.local_lift_terms,
            orth_support_terms=base.Gamma_contributions.orth_support_terms,
            secondary_bubble_terms=sec_Gamma,
            relay_pair_terms=rel_Gamma,
        ),
        B_contributions=PrimitiveLiteralSourceResolvedTermFamilies(
            local_lift_terms=base.B_contributions.local_lift_terms,
            orth_support_terms=base.B_contributions.orth_support_terms,
            secondary_bubble_terms=sec_B,
            relay_pair_terms=rel_B,
        ),
        K_contributions=PrimitiveLiteralSourceResolvedTermFamilies(
            local_lift_terms=base.K_contributions.local_lift_terms,
            orth_support_terms=base.K_contributions.orth_support_terms,
            secondary_bubble_terms=sec_K,
            relay_pair_terms=rel_K,
        ),
        B_local_lift_matrix=base.B_local_lift_matrix,
        B_orth_support_matrix=base.B_orth_support_matrix,
        B_secondary_bubble_matrix=base.B_secondary_bubble_matrix,
        B_relay_pair_matrix=base.B_relay_pair_matrix,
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
    "PrimitiveLiteralSourceResolvedTermFamilies",
    "PrimitiveLiteralSourceResolvedWeakHSubBlocks",
    "build_direct_symbolic_primitive_source_term_family_hsub_blocks",
    "build_direct_symbolic_primitive_source_term_family_hsub_block_differentials",
]
