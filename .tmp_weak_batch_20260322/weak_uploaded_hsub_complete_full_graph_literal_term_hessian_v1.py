from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_complete_full_graph_potential_hessian_v1 import (
    CompleteFullGraphPotentialDerivedWeakHSubBlocks,
    build_complete_full_graph_potential_derived_hsub_block_differentials,
    build_complete_full_graph_potential_derived_hsub_blocks,
)
from weak_uploaded_hsub_complete_full_graph_hessian_skeleton_v1 import _complete_graph_projection
from weak_uploaded_hsub_complete_full_graph_symbolic_hessian_v1 import (
    CompleteFullGraphLiteralSymbolicHessianBlocks,
    build_complete_full_graph_literal_symbolic_hessian_block_differentials,
    build_complete_full_graph_literal_symbolic_hessian_blocks,
)
from weak_uploaded_hsub_complete_full_graph_primitive_source_term_family_v1 import (
    CompleteGraphPrimitiveSourceResolvedWeakHSubBlocks,
    PrimitiveLiteralSourceResolvedTermFamilies,
    build_complete_full_graph_primitive_source_term_family_hsub_block_differentials,
    build_complete_full_graph_primitive_source_term_family_hsub_blocks,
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


@dataclass(frozen=True)
class LiteralQuadraticTermArrays:
    local_sector_ids: tuple[str, ...]
    local_indices: Array
    local_stiffness: Array
    pair_sector_ids: tuple[str, ...]
    pair_left: Array
    pair_right: Array
    pair_weight: Array


@dataclass(frozen=True)
class CompleteFullGraphLiteralTermWeakHSubBlocks:
    coordinate_labels_full: tuple[str, ...]
    reduced_basis_labels: tuple[str, ...]
    term_arrays: LiteralQuadraticTermArrays
    K_CT_full: Array
    K_RT_full: Array
    K_bubble_full: Array
    K_plane_full: Array
    K_coup_full: Array
    K_mis_full: Array
    K_full: Array
    M_full: Array
    Gamma_full: Array
    B_full: Array
    M_E: Array
    M_Q: Array
    Gamma_E: Array
    Gamma_Q: Array
    B_E: Array
    B_Q: Array
    K_EE: Array
    K_QQ: Array
    K_EQ: Array


def _terms_from_sector(
    sector: str,
    labels: tuple[str, ...],
    local: Array,
    pair_weights: Array,
    *,
    tol: float = 1.0e-15,
) -> LiteralQuadraticTermArrays:
    diag = np.asarray(local, dtype=np.complex128)
    weights = _c128(pair_weights)
    n = int(diag.shape[0])
    local_mask = np.abs(diag) > tol
    local_indices = np.nonzero(local_mask)[0].astype(np.int64)
    local_stiffness = _c128(diag[local_mask])

    iu, ju = np.triu_indices(n, k=1)
    pair_vals = 0.5 * (weights[iu, ju] + np.conjugate(weights[ju, iu]))
    pair_mask = np.abs(pair_vals) > tol
    pair_left = iu[pair_mask].astype(np.int64)
    pair_right = ju[pair_mask].astype(np.int64)
    pair_weight = _c128(pair_vals[pair_mask])

    return LiteralQuadraticTermArrays(
        local_sector_ids=tuple([sector] * len(local_indices)),
        local_indices=local_indices,
        local_stiffness=local_stiffness,
        pair_sector_ids=tuple([sector] * len(pair_left)),
        pair_left=pair_left,
        pair_right=pair_right,
        pair_weight=pair_weight,
    )




def _assemble_hermitian_terms(n: int, terms: HermitianQuadraticTermArrays) -> Array:
    out = _zeros(n)
    diag_idx = np.asarray(terms.diag_indices, dtype=np.int64)
    if diag_idx.size:
        out[diag_idx, diag_idx] += _c128(terms.diag_coeff)
    upper_left = np.asarray(terms.upper_left, dtype=np.int64)
    upper_right = np.asarray(terms.upper_right, dtype=np.int64)
    if upper_left.size:
        coeff = _c128(terms.upper_coeff)
        out[upper_left, upper_right] += coeff
        out[upper_right, upper_left] += np.conjugate(coeff)
    return _c128(0.5 * (out + out.conj().T))


def _assemble_sectorized_family(n: int, family: SectorizedHermitianQuadraticTermFamilies) -> Array:
    return _c128(
        _assemble_hermitian_terms(n, family.ct_terms)
        + _assemble_hermitian_terms(n, family.rt_terms)
        + _assemble_hermitian_terms(n, family.bubble_terms)
        + _assemble_hermitian_terms(n, family.plane_terms)
        + _assemble_hermitian_terms(n, family.coup_terms)
        + _assemble_hermitian_terms(n, family.mis_terms)
    )


def _assemble_primitive_contributions(
    n: int,
    contrib: PrimitiveLiteralSourceResolvedTermFamilies,
) -> Array:
    return _c128(
        _assemble_sectorized_family(n, contrib.local_lift_terms)
        + _assemble_sectorized_family(n, contrib.orth_support_terms)
        + _assemble_sectorized_family(n, contrib.secondary_bubble_terms)
        + _assemble_sectorized_family(n, contrib.relay_pair_terms)
    )


def _project_back(full: Array, G: Array, n_edge: int) -> tuple[Array, Array, Array]:
    red = _c128(G).conj().T @ _c128(full) @ _c128(G)
    return _c128(red[:n_edge, :n_edge]), _c128(red[n_edge:, n_edge:]), _c128(red[:n_edge, n_edge:])

def _assemble_from_terms(
    n: int,
    term_arrays: LiteralQuadraticTermArrays,
) -> Array:
    out = _zeros(n)
    if term_arrays.local_indices.size:
        out[term_arrays.local_indices, term_arrays.local_indices] += term_arrays.local_stiffness
    if term_arrays.pair_left.size:
        np.add.at(out, (term_arrays.pair_left, term_arrays.pair_left), term_arrays.pair_weight)
        np.add.at(out, (term_arrays.pair_right, term_arrays.pair_right), term_arrays.pair_weight)
        np.add.at(out, (term_arrays.pair_left, term_arrays.pair_right), -term_arrays.pair_weight)
        np.add.at(out, (term_arrays.pair_right, term_arrays.pair_left), -np.conjugate(term_arrays.pair_weight))
    return _c128(0.5 * (out + out.conj().T))


def _build_from_potential(
    pot: CompleteFullGraphPotentialDerivedWeakHSubBlocks,
    running: CompleteGraphPrimitiveSourceResolvedWeakHSubBlocks,
    symbolic: CompleteFullGraphLiteralSymbolicHessianBlocks,
) -> CompleteFullGraphLiteralTermWeakHSubBlocks:
    labels = tuple(pot.coordinate_labels_full)
    n = len(labels)
    local_sector_ids: list[str] = []
    local_indices_chunks: list[Array] = []
    local_stiffness_chunks: list[Array] = []
    pair_sector_ids: list[str] = []
    pair_left_chunks: list[Array] = []
    pair_right_chunks: list[Array] = []
    pair_weight_chunks: list[Array] = []

    sector_payloads = (
        ("ct", pot.ct_local_stiffness, pot.ct_pair_weights),
        ("rt", pot.rt_local_stiffness, pot.rt_pair_weights),
        ("bubble", pot.bubble_local_stiffness, pot.bubble_pair_weights),
        ("plane", pot.plane_local_stiffness, pot.plane_pair_weights),
        ("coup", pot.coup_local_stiffness, pot.coup_pair_weights),
        ("mis", pot.mis_local_stiffness, pot.mis_pair_weights),
    )

    for sector, local, weights in sector_payloads:
        terms = _terms_from_sector(sector, labels, local, weights)
        local_sector_ids.extend(terms.local_sector_ids)
        if terms.local_indices.size:
            local_indices_chunks.append(terms.local_indices)
            local_stiffness_chunks.append(terms.local_stiffness)
        pair_sector_ids.extend(terms.pair_sector_ids)
        if terms.pair_left.size:
            pair_left_chunks.append(terms.pair_left)
            pair_right_chunks.append(terms.pair_right)
            pair_weight_chunks.append(terms.pair_weight)

    sector_blocks: dict[str, Array] = {
        "ct": _c128(symbolic.K_CT_full),
        "rt": _c128(symbolic.K_RT_full),
        "bubble": _c128(symbolic.K_bubble_full),
        "plane": _c128(symbolic.K_plane_full),
        "coup": _c128(symbolic.K_coup_full),
        "mis": _c128(symbolic.K_mis_full),
    }

    K_full = _c128(symbolic.K_full)

    term_arrays = LiteralQuadraticTermArrays(
        local_sector_ids=tuple(local_sector_ids),
        local_indices=np.concatenate(local_indices_chunks).astype(np.int64) if local_indices_chunks else np.zeros(0, dtype=np.int64),
        local_stiffness=np.concatenate(local_stiffness_chunks).astype(np.complex128) if local_stiffness_chunks else np.zeros(0, dtype=np.complex128),
        pair_sector_ids=tuple(pair_sector_ids),
        pair_left=np.concatenate(pair_left_chunks).astype(np.int64) if pair_left_chunks else np.zeros(0, dtype=np.int64),
        pair_right=np.concatenate(pair_right_chunks).astype(np.int64) if pair_right_chunks else np.zeros(0, dtype=np.int64),
        pair_weight=np.concatenate(pair_weight_chunks).astype(np.complex128) if pair_weight_chunks else np.zeros(0, dtype=np.complex128),
    )

    G = _complete_graph_projection(pot.complete_graph_spec, pot.reduced_basis_labels)
    edge_dim = int(pot.complete_graph_spec.edge_dim)
    M_full = _assemble_primitive_contributions(n, running.M_contributions)
    Gamma_full = _assemble_primitive_contributions(n, running.Gamma_contributions)
    B_full = _assemble_primitive_contributions(n, running.B_contributions)
    M_E, M_Q, _ = _project_back(M_full, G, edge_dim)
    Gamma_E, Gamma_Q, _ = _project_back(Gamma_full, G, edge_dim)
    B_E, B_Q, _ = _project_back(B_full, G, edge_dim)
    K_EE, K_QQ, K_EQ = _c128(symbolic.K_EE), _c128(symbolic.K_QQ), _c128(symbolic.K_EQ)

    return CompleteFullGraphLiteralTermWeakHSubBlocks(
        coordinate_labels_full=labels,
        reduced_basis_labels=pot.reduced_basis_labels,
        term_arrays=term_arrays,
        K_CT_full=sector_blocks["ct"],
        K_RT_full=sector_blocks["rt"],
        K_bubble_full=sector_blocks["bubble"],
        K_plane_full=sector_blocks["plane"],
        K_coup_full=sector_blocks["coup"],
        K_mis_full=sector_blocks["mis"],
        K_full=K_full,
        M_full=M_full,
        Gamma_full=Gamma_full,
        B_full=B_full,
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


def build_complete_full_graph_literal_term_hsub_blocks(**kwargs: object) -> CompleteFullGraphLiteralTermWeakHSubBlocks:
    pot = build_complete_full_graph_potential_derived_hsub_blocks(**kwargs)
    running = build_complete_full_graph_primitive_source_term_family_hsub_blocks(**kwargs)
    symbolic = build_complete_full_graph_literal_symbolic_hessian_blocks(**kwargs)
    return _build_from_potential(pot, running, symbolic)


def build_complete_full_graph_literal_term_hsub_block_differentials(**kwargs: object) -> CompleteFullGraphLiteralTermWeakHSubBlocks:
    pot = build_complete_full_graph_potential_derived_hsub_block_differentials(**kwargs)
    running = build_complete_full_graph_primitive_source_term_family_hsub_block_differentials(**kwargs)
    symbolic = build_complete_full_graph_literal_symbolic_hessian_block_differentials(**kwargs)
    return _build_from_potential(pot, running, symbolic)


__all__ = [
    "LiteralQuadraticTermArrays",
    "CompleteFullGraphLiteralTermWeakHSubBlocks",
    "build_complete_full_graph_literal_term_hsub_blocks",
    "build_complete_full_graph_literal_term_hsub_block_differentials",
]
