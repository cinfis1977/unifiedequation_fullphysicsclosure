from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_direct_symbolic_primitive_sector_term_family_v1 import (
    SectorizedHermitianMatrices,
    _add_sector,
    _build_full_graph_spec,
    _c128,
    _extra_symbolic_sector_matrices_differential,
    _extra_symbolic_sector_matrices,
    _full_lift,
    _lift_local_sectors,
    _local_sector_matrices,
    _orthogonal_penalty,
    _project_back,
)
from weak_uploaded_hsub_direct_symbolic_sector_term_family_v1 import (
    DirectSymbolicSectorTermFamilyWeakHSubBlocks,
    SectorizedHermitianQuadraticTermFamilies,
)
from weak_uploaded_hsub_direct_symbolic_term_family_v1 import HermitianQuadraticTermArrays
from weak_uploaded_hsub_local_coordinate_lift_v1 import (
    build_local_coordinate_lifted_hsub_block_differentials,
    build_local_coordinate_lifted_hsub_blocks,
)

Array = np.ndarray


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


def _assemble_terms(n: int, terms: HermitianQuadraticTermArrays) -> Array:
    out = np.zeros((n, n), dtype=np.complex128)
    if terms.diag_indices.size:
        out[terms.diag_indices, terms.diag_indices] += terms.diag_coeff
    if terms.upper_left.size:
        out[terms.upper_left, terms.upper_right] += terms.upper_coeff
        out[terms.upper_right, terms.upper_left] += np.conjugate(terms.upper_coeff)
    return _c128(0.5 * (out + out.conj().T))


def _concat_terms(*families: HermitianQuadraticTermArrays) -> HermitianQuadraticTermArrays:
    return HermitianQuadraticTermArrays(
        diag_indices=np.concatenate([f.diag_indices for f in families if f.diag_indices.size], dtype=np.int64)
        if any(f.diag_indices.size for f in families)
        else np.zeros(0, dtype=np.int64),
        diag_coeff=np.concatenate([_c128(f.diag_coeff) for f in families if f.diag_coeff.size], dtype=np.complex128)
        if any(f.diag_coeff.size for f in families)
        else np.zeros(0, dtype=np.complex128),
        upper_left=np.concatenate([f.upper_left for f in families if f.upper_left.size], dtype=np.int64)
        if any(f.upper_left.size for f in families)
        else np.zeros(0, dtype=np.int64),
        upper_right=np.concatenate([f.upper_right for f in families if f.upper_right.size], dtype=np.int64)
        if any(f.upper_right.size for f in families)
        else np.zeros(0, dtype=np.int64),
        upper_coeff=np.concatenate([_c128(f.upper_coeff) for f in families if f.upper_coeff.size], dtype=np.complex128)
        if any(f.upper_coeff.size for f in families)
        else np.zeros(0, dtype=np.complex128),
    )


def _sum_sector_term_families(
    a: SectorizedHermitianQuadraticTermFamilies,
    b: SectorizedHermitianQuadraticTermFamilies,
    c: SectorizedHermitianQuadraticTermFamilies,
) -> SectorizedHermitianQuadraticTermFamilies:
    return SectorizedHermitianQuadraticTermFamilies(
        ct_terms=_concat_terms(a.ct_terms, b.ct_terms, c.ct_terms),
        rt_terms=_concat_terms(a.rt_terms, b.rt_terms, c.rt_terms),
        bubble_terms=_concat_terms(a.bubble_terms, b.bubble_terms, c.bubble_terms),
        plane_terms=_concat_terms(a.plane_terms, b.plane_terms, c.plane_terms),
        coup_terms=_concat_terms(a.coup_terms, b.coup_terms, c.coup_terms),
        mis_terms=_concat_terms(a.mis_terms, b.mis_terms, c.mis_terms),
    )


def _assemble_sector_families(n: int, sec: SectorizedHermitianQuadraticTermFamilies) -> Array:
    return _c128(
        _assemble_terms(n, sec.ct_terms)
        + _assemble_terms(n, sec.rt_terms)
        + _assemble_terms(n, sec.bubble_terms)
        + _assemble_terms(n, sec.plane_terms)
        + _assemble_terms(n, sec.coup_terms)
        + _assemble_terms(n, sec.mis_terms)
    )


@dataclass(frozen=True)
class PrimitiveContributionResolvedTermFamilies:
    local_lift_terms: SectorizedHermitianQuadraticTermFamilies
    orth_support_terms: SectorizedHermitianQuadraticTermFamilies
    extra_symbolic_terms: SectorizedHermitianQuadraticTermFamilies


@dataclass(frozen=True)
class ContributionResolvedDirectSymbolicWeakHSubBlocks:
    coordinate_labels_full: tuple[str, ...]
    local_coordinate_labels: tuple[str, ...]
    M_contributions: PrimitiveContributionResolvedTermFamilies
    Gamma_contributions: PrimitiveContributionResolvedTermFamilies
    B_contributions: PrimitiveContributionResolvedTermFamilies
    K_contributions: PrimitiveContributionResolvedTermFamilies
    B_local_lift_matrix: Array
    B_orth_support_matrix: Array
    B_extra_symbolic_matrix: Array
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


def _orth_support_sector_matrices(n: int, lift: Array) -> tuple[SectorizedHermitianMatrices, SectorizedHermitianMatrices, SectorizedHermitianMatrices]:
    z = np.zeros((n, n), dtype=np.complex128)
    return (
        SectorizedHermitianMatrices(ct=z.copy(), rt=z.copy(), bubble=z.copy(), plane=z.copy(), coup=z.copy(), mis=_orthogonal_penalty(lift, 1.20)),
        SectorizedHermitianMatrices(ct=z.copy(), rt=z.copy(), bubble=z.copy(), plane=z.copy(), coup=z.copy(), mis=_orthogonal_penalty(lift, 0.07)),
        SectorizedHermitianMatrices(ct=z.copy(), rt=z.copy(), bubble=z.copy(), plane=z.copy(), coup=z.copy(), mis=_orthogonal_penalty(lift, 3.40)),
    )


def _build_from_contributions(
    *,
    local,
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
) -> ContributionResolvedDirectSymbolicWeakHSubBlocks:
    edge_dim = len(local.edge_indices)
    spec = _build_full_graph_spec(edge_dim)
    lift = _full_lift(spec)
    n = spec.full_dim

    local_M, local_Gamma, local_B, local_K = _local_sector_matrices(local)
    local_M_lift, local_Gamma_lift, local_B_lift, local_K_lift = _lift_local_sectors((local_M, local_Gamma, local_B, local_K), lift)
    orth_M, orth_Gamma, orth_K = _orth_support_sector_matrices(n, lift)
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
    zero = np.zeros((n, n), dtype=np.complex128)
    zero_sec = SectorizedHermitianMatrices(ct=zero.copy(), rt=zero.copy(), bubble=zero.copy(), plane=zero.copy(), coup=zero.copy(), mis=zero.copy())

    M_contrib = PrimitiveContributionResolvedTermFamilies(
        local_lift_terms=_sector_terms_from_matrices(local_M_lift),
        orth_support_terms=_sector_terms_from_matrices(orth_M),
        extra_symbolic_terms=_sector_terms_from_matrices(extra_M),
    )
    Gamma_contrib = PrimitiveContributionResolvedTermFamilies(
        local_lift_terms=_sector_terms_from_matrices(local_Gamma_lift),
        orth_support_terms=_sector_terms_from_matrices(orth_Gamma),
        extra_symbolic_terms=_sector_terms_from_matrices(extra_Gamma),
    )
    B_contrib = PrimitiveContributionResolvedTermFamilies(
        local_lift_terms=_sector_terms_from_matrices(local_B_lift),
        orth_support_terms=_sector_terms_from_matrices(zero_sec),
        extra_symbolic_terms=_sector_terms_from_matrices(extra_B),
    )
    K_contrib = PrimitiveContributionResolvedTermFamilies(
        local_lift_terms=_sector_terms_from_matrices(local_K_lift),
        orth_support_terms=_sector_terms_from_matrices(orth_K),
        extra_symbolic_terms=_sector_terms_from_matrices(extra_K),
    )

    M_sectors = _sum_sector_term_families(M_contrib.local_lift_terms, M_contrib.orth_support_terms, M_contrib.extra_symbolic_terms)
    Gamma_sectors = _sum_sector_term_families(Gamma_contrib.local_lift_terms, Gamma_contrib.orth_support_terms, Gamma_contrib.extra_symbolic_terms)
    B_sectors = _sum_sector_term_families(B_contrib.local_lift_terms, B_contrib.orth_support_terms, B_contrib.extra_symbolic_terms)
    K_sectors = _sum_sector_term_families(K_contrib.local_lift_terms, K_contrib.orth_support_terms, K_contrib.extra_symbolic_terms)

    M_full = _assemble_sector_families(n, M_sectors)
    Gamma_full = _assemble_sector_families(n, Gamma_sectors)
    B_full = _c128(local_B_lift.ct + local_B_lift.rt + local_B_lift.bubble + local_B_lift.plane + local_B_lift.coup + local_B_lift.mis)
    B_full = _c128(B_full + extra_B.ct + extra_B.rt + extra_B.bubble + extra_B.plane + extra_B.coup + extra_B.mis)
    K_full = _assemble_sector_families(n, K_sectors)

    M_E, M_Q, _ = _project_back(M_full, lift, edge_dim)
    Gamma_E, Gamma_Q, _ = _project_back(Gamma_full, lift, edge_dim)
    B_E, B_Q, _ = _project_back(B_full, lift, edge_dim)
    K_EE, K_QQ, K_EQ = _project_back(K_full, lift, edge_dim)

    return ContributionResolvedDirectSymbolicWeakHSubBlocks(
        coordinate_labels_full=spec.coordinate_labels_full,
        local_coordinate_labels=local.coordinate_labels,
        M_contributions=M_contrib,
        Gamma_contributions=Gamma_contrib,
        B_contributions=B_contrib,
        K_contributions=K_contrib,
        B_local_lift_matrix=_c128(local_B_lift.ct + local_B_lift.rt + local_B_lift.bubble + local_B_lift.plane + local_B_lift.coup + local_B_lift.mis),
        B_orth_support_matrix=_c128(zero),
        B_extra_symbolic_matrix=_c128(extra_B.ct + extra_B.rt + extra_B.bubble + extra_B.plane + extra_B.coup + extra_B.mis),
        M_sectors=M_sectors,
        Gamma_sectors=Gamma_sectors,
        B_sectors=B_sectors,
        K_sectors=K_sectors,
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


def build_direct_symbolic_contribution_term_family_hsub_blocks(**kwargs: object) -> ContributionResolvedDirectSymbolicWeakHSubBlocks:
    local = build_local_coordinate_lifted_hsub_blocks(**kwargs)
    return _build_from_contributions(
        local=local,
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


def build_direct_symbolic_contribution_term_family_hsub_block_differentials(**kwargs: object) -> ContributionResolvedDirectSymbolicWeakHSubBlocks:
    local = build_local_coordinate_lifted_hsub_block_differentials(**kwargs)
    return _build_from_contributions(
        local=local,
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
    "PrimitiveContributionResolvedTermFamilies",
    "ContributionResolvedDirectSymbolicWeakHSubBlocks",
    "build_direct_symbolic_contribution_term_family_hsub_blocks",
    "build_direct_symbolic_contribution_term_family_hsub_block_differentials",
]
