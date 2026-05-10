from __future__ import annotations

from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np

from weak_uploaded_hsub_complete_full_graph_hessian_skeleton_v1 import (
    build_complete_full_graph_hessian_skeleton_block_differentials,
    build_complete_full_graph_hessian_skeleton_blocks,
)
from weak_uploaded_hsub_direct_symbolic_primitive_source_term_family_v1 import (
    PrimitiveLiteralSourceResolvedTermFamilies,
    PrimitiveLiteralSourceResolvedWeakHSubBlocks,
    _relay_pair_direct_terms,
    _relay_pair_direct_terms_differential,
    _secondary_bubble_direct_terms,
    _secondary_bubble_direct_terms_differential,
    build_direct_symbolic_primitive_source_term_family_hsub_block_differentials,
    build_direct_symbolic_primitive_source_term_family_hsub_blocks,
)
from weak_uploaded_hsub_direct_symbolic_sector_term_family_v1 import (
    SectorizedHermitianQuadraticTermFamilies,
)
from weak_uploaded_hsub_direct_symbolic_term_family_v1 import (
    HermitianQuadraticTermArrays,
)

Array = np.ndarray


def _c128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _zeros(n: int) -> Array:
    return np.zeros((n, n), dtype=np.complex128)


def _empty_terms() -> HermitianQuadraticTermArrays:
    return HermitianQuadraticTermArrays(
        diag_indices=np.zeros(0, dtype=np.int64),
        diag_coeff=np.zeros(0, dtype=np.complex128),
        upper_left=np.zeros(0, dtype=np.int64),
        upper_right=np.zeros(0, dtype=np.int64),
        upper_coeff=np.zeros(0, dtype=np.complex128),
    )


def _assemble_terms(n: int, terms: HermitianQuadraticTermArrays) -> Array:
    out = _zeros(n)
    if terms.diag_indices.size:
        out[terms.diag_indices, terms.diag_indices] += _c128(terms.diag_coeff)
    if terms.upper_left.size:
        out[terms.upper_left, terms.upper_right] += _c128(terms.upper_coeff)
        out[terms.upper_right, terms.upper_left] += np.conjugate(_c128(terms.upper_coeff))
    return _c128(0.5 * (out + out.conj().T))


def _concat_terms(*families: HermitianQuadraticTermArrays) -> HermitianQuadraticTermArrays:
    diag_idx = [np.asarray(t.diag_indices, dtype=np.int64) for t in families if np.asarray(t.diag_indices).size]
    diag_coeff = [np.asarray(t.diag_coeff, dtype=np.complex128) for t in families if np.asarray(t.diag_coeff).size]
    upper_left = [np.asarray(t.upper_left, dtype=np.int64) for t in families if np.asarray(t.upper_left).size]
    upper_right = [np.asarray(t.upper_right, dtype=np.int64) for t in families if np.asarray(t.upper_right).size]
    upper_coeff = [np.asarray(t.upper_coeff, dtype=np.complex128) for t in families if np.asarray(t.upper_coeff).size]
    return HermitianQuadraticTermArrays(
        diag_indices=np.concatenate(diag_idx).astype(np.int64) if diag_idx else np.zeros(0, dtype=np.int64),
        diag_coeff=np.concatenate(diag_coeff).astype(np.complex128) if diag_coeff else np.zeros(0, dtype=np.complex128),
        upper_left=np.concatenate(upper_left).astype(np.int64) if upper_left else np.zeros(0, dtype=np.int64),
        upper_right=np.concatenate(upper_right).astype(np.int64) if upper_right else np.zeros(0, dtype=np.int64),
        upper_coeff=np.concatenate(upper_coeff).astype(np.complex128) if upper_coeff else np.zeros(0, dtype=np.complex128),
    )


def _map_terms(
    terms: HermitianQuadraticTermArrays,
    old_labels: tuple[str, ...],
    new_labels: tuple[str, ...],
) -> HermitianQuadraticTermArrays:
    lookup = {label: i for i, label in enumerate(new_labels)}
    if terms.diag_indices.size:
        diag_indices = np.asarray([lookup[old_labels[int(i)]] for i in np.asarray(terms.diag_indices, dtype=np.int64)], dtype=np.int64)
        diag_coeff = _c128(terms.diag_coeff)
    else:
        diag_indices = np.zeros(0, dtype=np.int64)
        diag_coeff = np.zeros(0, dtype=np.complex128)
    if terms.upper_left.size:
        left = np.asarray([lookup[old_labels[int(i)]] for i in np.asarray(terms.upper_left, dtype=np.int64)], dtype=np.int64)
        right = np.asarray([lookup[old_labels[int(i)]] for i in np.asarray(terms.upper_right, dtype=np.int64)], dtype=np.int64)
        upper_left = np.minimum(left, right).astype(np.int64)
        upper_right = np.maximum(left, right).astype(np.int64)
        upper_coeff = _c128(terms.upper_coeff)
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


def _map_sectorized(
    sectors: SectorizedHermitianQuadraticTermFamilies,
    old_labels: tuple[str, ...],
    new_labels: tuple[str, ...],
) -> SectorizedHermitianQuadraticTermFamilies:
    return SectorizedHermitianQuadraticTermFamilies(
        ct_terms=_map_terms(sectors.ct_terms, old_labels, new_labels),
        rt_terms=_map_terms(sectors.rt_terms, old_labels, new_labels),
        bubble_terms=_map_terms(sectors.bubble_terms, old_labels, new_labels),
        plane_terms=_map_terms(sectors.plane_terms, old_labels, new_labels),
        coup_terms=_map_terms(sectors.coup_terms, old_labels, new_labels),
        mis_terms=_map_terms(sectors.mis_terms, old_labels, new_labels),
    )


def _sum_sectorized(
    *families: SectorizedHermitianQuadraticTermFamilies,
) -> SectorizedHermitianQuadraticTermFamilies:
    if not families:
        empty = _empty_terms()
        return SectorizedHermitianQuadraticTermFamilies(
            ct_terms=empty,
            rt_terms=empty,
            bubble_terms=empty,
            plane_terms=empty,
            coup_terms=empty,
            mis_terms=empty,
        )
    return SectorizedHermitianQuadraticTermFamilies(
        ct_terms=_concat_terms(*(f.ct_terms for f in families)),
        rt_terms=_concat_terms(*(f.rt_terms for f in families)),
        bubble_terms=_concat_terms(*(f.bubble_terms for f in families)),
        plane_terms=_concat_terms(*(f.plane_terms for f in families)),
        coup_terms=_concat_terms(*(f.coup_terms for f in families)),
        mis_terms=_concat_terms(*(f.mis_terms for f in families)),
    )


def _assemble_sectorized(n: int, sectors: SectorizedHermitianQuadraticTermFamilies) -> Array:
    return _c128(
        _assemble_terms(n, sectors.ct_terms)
        + _assemble_terms(n, sectors.rt_terms)
        + _assemble_terms(n, sectors.bubble_terms)
        + _assemble_terms(n, sectors.plane_terms)
        + _assemble_terms(n, sectors.coup_terms)
        + _assemble_terms(n, sectors.mis_terms)
    )


def _project_back(full: Array, G: Array, n_edge: int) -> tuple[Array, Array, Array]:
    red = _c128(G).conj().T @ _c128(full) @ _c128(G)
    return _c128(red[:n_edge, :n_edge]), _c128(red[n_edge:, n_edge:]), _c128(red[:n_edge, n_edge:])


@dataclass(frozen=True)
class CompleteGraphPrimitiveSourceResolvedWeakHSubBlocks:
    coordinate_labels_full: tuple[str, ...]
    local_coordinate_labels: tuple[str, ...]
    reduced_basis_labels: tuple[str, ...]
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


def _build_from_base(
    base: PrimitiveLiteralSourceResolvedWeakHSubBlocks,
    *,
    complete_spec: object,
    reduced_basis_labels: tuple[str, ...],
    G: Array,
    weights: Array,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    geom_scale: float,
    aux_scale: float,
    sheet_scale: float,
    channel_type: str,
) -> CompleteGraphPrimitiveSourceResolvedWeakHSubBlocks:
    new_labels = tuple(complete_spec.coordinate_labels_full)
    n = len(new_labels)
    old_labels = tuple(base.coordinate_labels_full)
    direct_like_spec = SimpleNamespace(
        edge_dim=int(complete_spec.edge_dim),
        full_dim=int(complete_spec.full_dim),
        coordinate_labels_full=new_labels,
        q_indices=tuple(complete_spec.base_spec.q_indices),
        b_indices=tuple(complete_spec.base_spec.b_indices),
        phi_indices=tuple(complete_spec.base_spec.phi_indices),
        tau_indices=tuple(complete_spec.base_spec.tau_indices),
        kappa_indices=tuple(complete_spec.base_spec.kappa_indices),
        y_index_slices=tuple(complete_spec.base_spec.y_index_slices),
        secondary_b_indices=tuple(complete_spec.secondary_b_indices),
        relay_pair_slices=tuple(complete_spec.relay_pair_slices),
        route_pairs=tuple(complete_spec.route_pairs),
    )

    m_local = _map_sectorized(base.M_contributions.local_lift_terms, old_labels, new_labels)
    m_orth = _map_sectorized(base.M_contributions.orth_support_terms, old_labels, new_labels)
    g_local = _map_sectorized(base.Gamma_contributions.local_lift_terms, old_labels, new_labels)
    g_orth = _map_sectorized(base.Gamma_contributions.orth_support_terms, old_labels, new_labels)
    b_local = _map_sectorized(base.B_contributions.local_lift_terms, old_labels, new_labels)
    b_orth = _map_sectorized(base.B_contributions.orth_support_terms, old_labels, new_labels)
    k_local = _map_sectorized(base.K_contributions.local_lift_terms, old_labels, new_labels)
    k_orth = _map_sectorized(base.K_contributions.orth_support_terms, old_labels, new_labels)

    sec_M, sec_Gamma, sec_B, sec_K = _secondary_bubble_direct_terms(
        direct_like_spec,
        delays=weights * 0.0 + delays,
        locks=locks,
        gates=gates,
        holos=holos,
        geom_scale=geom_scale,
        aux_scale=aux_scale,
        channel_type=channel_type,
    )
    rel_M, rel_Gamma, rel_B, rel_K = _relay_pair_direct_terms(
        direct_like_spec,
        weights=weights,
        delays=delays,
        locks=locks,
        gates=gates,
        holos=holos,
        sheet_scale=sheet_scale,
    )

    M_contrib = PrimitiveLiteralSourceResolvedTermFamilies(
        local_lift_terms=m_local,
        orth_support_terms=m_orth,
        secondary_bubble_terms=sec_M,
        relay_pair_terms=rel_M,
    )
    Gamma_contrib = PrimitiveLiteralSourceResolvedTermFamilies(
        local_lift_terms=g_local,
        orth_support_terms=g_orth,
        secondary_bubble_terms=sec_Gamma,
        relay_pair_terms=rel_Gamma,
    )
    B_contrib = PrimitiveLiteralSourceResolvedTermFamilies(
        local_lift_terms=b_local,
        orth_support_terms=b_orth,
        secondary_bubble_terms=sec_B,
        relay_pair_terms=rel_B,
    )
    K_contrib = PrimitiveLiteralSourceResolvedTermFamilies(
        local_lift_terms=k_local,
        orth_support_terms=k_orth,
        secondary_bubble_terms=sec_K,
        relay_pair_terms=rel_K,
    )

    M_sectors = _sum_sectorized(m_local, m_orth, sec_M, rel_M)
    Gamma_sectors = _sum_sectorized(g_local, g_orth, sec_Gamma, rel_Gamma)
    B_sectors = _sum_sectorized(b_local, b_orth, sec_B, rel_B)
    K_sectors = _sum_sectorized(k_local, k_orth, sec_K, rel_K)

    M_full = _assemble_sectorized(n, M_sectors)
    Gamma_full = _assemble_sectorized(n, Gamma_sectors)
    B_full = _assemble_sectorized(n, B_sectors)
    K_full = _assemble_sectorized(n, K_sectors)

    B_local = _assemble_sectorized(n, b_local)
    B_orth = _assemble_sectorized(n, b_orth)
    B_secondary = _assemble_sectorized(n, sec_B)
    B_relay = _assemble_sectorized(n, rel_B)

    edge_dim = int(complete_spec.edge_dim)
    M_E, M_Q, _ = _project_back(M_full, G, edge_dim)
    Gamma_E, Gamma_Q, _ = _project_back(Gamma_full, G, edge_dim)
    B_E, B_Q, _ = _project_back(B_full, G, edge_dim)
    K_EE, K_QQ, K_EQ = _project_back(K_full, G, edge_dim)

    return CompleteGraphPrimitiveSourceResolvedWeakHSubBlocks(
        coordinate_labels_full=new_labels,
        local_coordinate_labels=base.local_coordinate_labels,
        reduced_basis_labels=tuple(reduced_basis_labels),
        M_contributions=M_contrib,
        Gamma_contributions=Gamma_contrib,
        B_contributions=B_contrib,
        K_contributions=K_contrib,
        B_local_lift_matrix=B_local,
        B_orth_support_matrix=B_orth,
        B_secondary_bubble_matrix=B_secondary,
        B_relay_pair_matrix=B_relay,
        M_sectors=M_sectors,
        Gamma_sectors=Gamma_sectors,
        B_sectors=B_sectors,
        K_sectors=K_sectors,
        M_full=M_full,
        Gamma_full=Gamma_full,
        B_full=B_full,
        K_full=K_full,
        M_E=M_E,
        M_Q=M_Q,
        Gamma_E=Gamma_E,
        Gamma_Q=Gamma_Q,
        B_E=B_E,
        B_Q=B_Q,
        K_EE=K_EE,
        K_QQ=K_QQ,
        K_EQ=K_EQ,
    )


def build_complete_full_graph_primitive_source_term_family_hsub_blocks(**kwargs: object) -> CompleteGraphPrimitiveSourceResolvedWeakHSubBlocks:
    skeleton = build_complete_full_graph_hessian_skeleton_blocks(**kwargs)
    base = build_direct_symbolic_primitive_source_term_family_hsub_blocks(**kwargs)
    from weak_uploaded_hsub_complete_full_graph_hessian_skeleton_v1 import _complete_graph_projection

    G = _complete_graph_projection(skeleton.complete_graph_spec, skeleton.reduced_basis_labels)
    return _build_from_base(
        base,
        complete_spec=skeleton.complete_graph_spec,
        reduced_basis_labels=skeleton.reduced_basis_labels,
        G=G,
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


def build_complete_full_graph_primitive_source_term_family_hsub_block_differentials(**kwargs: object) -> CompleteGraphPrimitiveSourceResolvedWeakHSubBlocks:
    skeleton = build_complete_full_graph_hessian_skeleton_block_differentials(**kwargs)
    base = build_direct_symbolic_primitive_source_term_family_hsub_block_differentials(**kwargs)
    from weak_uploaded_hsub_complete_full_graph_hessian_skeleton_v1 import _complete_graph_projection

    G = _complete_graph_projection(skeleton.complete_graph_spec, skeleton.reduced_basis_labels)
    new_labels = tuple(skeleton.complete_graph_spec.coordinate_labels_full)
    old_labels = tuple(base.coordinate_labels_full)
    direct_like_spec = SimpleNamespace(
        edge_dim=int(skeleton.complete_graph_spec.edge_dim),
        full_dim=int(skeleton.complete_graph_spec.full_dim),
        coordinate_labels_full=new_labels,
        q_indices=tuple(skeleton.complete_graph_spec.base_spec.q_indices),
        b_indices=tuple(skeleton.complete_graph_spec.base_spec.b_indices),
        phi_indices=tuple(skeleton.complete_graph_spec.base_spec.phi_indices),
        tau_indices=tuple(skeleton.complete_graph_spec.base_spec.tau_indices),
        kappa_indices=tuple(skeleton.complete_graph_spec.base_spec.kappa_indices),
        y_index_slices=tuple(skeleton.complete_graph_spec.base_spec.y_index_slices),
        secondary_b_indices=tuple(skeleton.complete_graph_spec.secondary_b_indices),
        relay_pair_slices=tuple(skeleton.complete_graph_spec.relay_pair_slices),
        route_pairs=tuple(skeleton.complete_graph_spec.route_pairs),
    )

    m_local = _map_sectorized(base.M_contributions.local_lift_terms, old_labels, new_labels)
    m_orth = _map_sectorized(base.M_contributions.orth_support_terms, old_labels, new_labels)
    g_local = _map_sectorized(base.Gamma_contributions.local_lift_terms, old_labels, new_labels)
    g_orth = _map_sectorized(base.Gamma_contributions.orth_support_terms, old_labels, new_labels)
    b_local = _map_sectorized(base.B_contributions.local_lift_terms, old_labels, new_labels)
    b_orth = _map_sectorized(base.B_contributions.orth_support_terms, old_labels, new_labels)
    k_local = _map_sectorized(base.K_contributions.local_lift_terms, old_labels, new_labels)
    k_orth = _map_sectorized(base.K_contributions.orth_support_terms, old_labels, new_labels)

    sec_M, sec_Gamma, sec_B, sec_K = _secondary_bubble_direct_terms_differential(
        direct_like_spec,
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
        direct_like_spec,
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

    M_contrib = PrimitiveLiteralSourceResolvedTermFamilies(m_local, m_orth, sec_M, rel_M)
    Gamma_contrib = PrimitiveLiteralSourceResolvedTermFamilies(g_local, g_orth, sec_Gamma, rel_Gamma)
    B_contrib = PrimitiveLiteralSourceResolvedTermFamilies(b_local, b_orth, sec_B, rel_B)
    K_contrib = PrimitiveLiteralSourceResolvedTermFamilies(k_local, k_orth, sec_K, rel_K)

    M_sectors = _sum_sectorized(m_local, m_orth, sec_M, rel_M)
    Gamma_sectors = _sum_sectorized(g_local, g_orth, sec_Gamma, rel_Gamma)
    B_sectors = _sum_sectorized(b_local, b_orth, sec_B, rel_B)
    K_sectors = _sum_sectorized(k_local, k_orth, sec_K, rel_K)

    n = len(new_labels)
    M_full = _assemble_sectorized(n, M_sectors)
    Gamma_full = _assemble_sectorized(n, Gamma_sectors)
    B_full = _assemble_sectorized(n, B_sectors)
    K_full = _assemble_sectorized(n, K_sectors)

    edge_dim = int(skeleton.complete_graph_spec.edge_dim)
    M_E, M_Q, _ = _project_back(M_full, G, edge_dim)
    Gamma_E, Gamma_Q, _ = _project_back(Gamma_full, G, edge_dim)
    B_E, B_Q, _ = _project_back(B_full, G, edge_dim)
    K_EE, K_QQ, K_EQ = _project_back(K_full, G, edge_dim)

    return CompleteGraphPrimitiveSourceResolvedWeakHSubBlocks(
        coordinate_labels_full=new_labels,
        local_coordinate_labels=base.local_coordinate_labels,
        reduced_basis_labels=tuple(skeleton.reduced_basis_labels),
        M_contributions=M_contrib,
        Gamma_contributions=Gamma_contrib,
        B_contributions=B_contrib,
        K_contributions=K_contrib,
        B_local_lift_matrix=_assemble_sectorized(n, b_local),
        B_orth_support_matrix=_assemble_sectorized(n, b_orth),
        B_secondary_bubble_matrix=_assemble_sectorized(n, sec_B),
        B_relay_pair_matrix=_assemble_sectorized(n, rel_B),
        M_sectors=M_sectors,
        Gamma_sectors=Gamma_sectors,
        B_sectors=B_sectors,
        K_sectors=K_sectors,
        M_full=M_full,
        Gamma_full=Gamma_full,
        B_full=B_full,
        K_full=K_full,
        M_E=M_E,
        M_Q=M_Q,
        Gamma_E=Gamma_E,
        Gamma_Q=Gamma_Q,
        B_E=B_E,
        B_Q=B_Q,
        K_EE=K_EE,
        K_QQ=K_QQ,
        K_EQ=K_EQ,
    )


__all__ = [
    "CompleteGraphPrimitiveSourceResolvedWeakHSubBlocks",
    "build_complete_full_graph_primitive_source_term_family_hsub_blocks",
    "build_complete_full_graph_primitive_source_term_family_hsub_block_differentials",
]
