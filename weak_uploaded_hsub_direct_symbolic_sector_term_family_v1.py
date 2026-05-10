from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_direct_symbolic_term_family_v1 import (
    DirectSymbolicTermFamilyWeakHSubBlocks,
    HermitianQuadraticTermArrays,
    build_direct_symbolic_term_family_hsub_block_differentials,
    build_direct_symbolic_term_family_hsub_blocks,
)
from weak_uploaded_hsub_direct_symbolic_full_graph_generator_v1 import (
    DirectSymbolicFullGraphSpec,
)

Array = np.ndarray


def _c128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _zeros(n: int) -> Array:
    return np.zeros((n, n), dtype=np.complex128)


@dataclass(frozen=True)
class SectorizedHermitianQuadraticTermFamilies:
    ct_terms: HermitianQuadraticTermArrays
    rt_terms: HermitianQuadraticTermArrays
    bubble_terms: HermitianQuadraticTermArrays
    plane_terms: HermitianQuadraticTermArrays
    coup_terms: HermitianQuadraticTermArrays
    mis_terms: HermitianQuadraticTermArrays


@dataclass(frozen=True)
class DirectSymbolicSectorTermFamilyWeakHSubBlocks:
    coordinate_labels_full: tuple[str, ...]
    local_coordinate_labels: tuple[str, ...]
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


def _assemble_terms(n: int, terms: HermitianQuadraticTermArrays) -> Array:
    out = _zeros(n)
    if terms.diag_indices.size:
        out[terms.diag_indices, terms.diag_indices] += terms.diag_coeff
    if terms.upper_left.size:
        out[terms.upper_left, terms.upper_right] += terms.upper_coeff
        out[terms.upper_right, terms.upper_left] += np.conjugate(terms.upper_coeff)
    return _c128(0.5 * (out + out.conj().T))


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
        diag_coeff=_c128(diag_coeff),
        upper_left=iu[mask].astype(np.int64),
        upper_right=ju[mask].astype(np.int64),
        upper_coeff=_c128(vals[mask]),
    )


def _group_indices(spec: DirectSymbolicFullGraphSpec) -> tuple[Array, Array, Array, Array]:
    edge = np.concatenate([np.arange(sl.start, sl.stop, dtype=np.int64) for sl in spec.x_index_slices])
    bubble = np.asarray(list(spec.q_indices) + list(spec.b_indices) + list(spec.secondary_b_indices), dtype=np.int64)
    plane = np.asarray(list(spec.phi_indices) + list(spec.tau_indices) + list(spec.kappa_indices), dtype=np.int64)
    rt_chunks = [np.arange(sl.start, sl.stop, dtype=np.int64) for sl in spec.y_index_slices]
    rt_chunks.extend(np.arange(sl.start, sl.stop, dtype=np.int64) for sl in spec.relay_pair_slices)
    rt = np.concatenate(rt_chunks) if rt_chunks else np.zeros(0, dtype=np.int64)
    return edge, bubble, plane, rt


def _sector_mask_matrix(n: int, rows: Array, cols: Array) -> Array:
    mask = np.zeros((n, n), dtype=bool)
    if rows.size and cols.size:
        mask[np.ix_(rows, cols)] = True
    return mask


def _sectorize_matrix(mat: Array, spec: DirectSymbolicFullGraphSpec) -> SectorizedHermitianQuadraticTermFamilies:
    mat = _c128(mat)
    n = mat.shape[0]
    edge, bubble, plane, rt = _group_indices(spec)

    ct_mask = _sector_mask_matrix(n, edge, edge)
    bubble_mask = _sector_mask_matrix(n, bubble, bubble)
    plane_mask = _sector_mask_matrix(n, plane, plane)
    rt_mask = _sector_mask_matrix(n, rt, rt)

    sector_core = ct_mask | bubble_mask | plane_mask | rt_mask
    coup_mask = np.zeros((n, n), dtype=bool)
    groups = (edge, bubble, plane, rt)
    for i in range(len(groups)):
        for j in range(i + 1, len(groups)):
            coup_mask |= _sector_mask_matrix(n, groups[i], groups[j])
            coup_mask |= _sector_mask_matrix(n, groups[j], groups[i])
    mis_mask = ~(sector_core | coup_mask)

    ct = _c128(np.where(ct_mask, mat, 0.0))
    bubble_m = _c128(np.where(bubble_mask, mat, 0.0))
    plane_m = _c128(np.where(plane_mask, mat, 0.0))
    rt_m = _c128(np.where(rt_mask, mat, 0.0))
    coup = _c128(np.where(coup_mask, mat, 0.0))
    covered = ct + bubble_m + plane_m + rt_m + coup
    mis = _c128(mat - covered)
    if np.any(mis_mask):
        mis = _c128(np.where(mis_mask, mis, mis))  # keep exact remainder; mask retained for semantics

    return SectorizedHermitianQuadraticTermFamilies(
        ct_terms=_decompose_hermitian_matrix(ct),
        rt_terms=_decompose_hermitian_matrix(rt_m),
        bubble_terms=_decompose_hermitian_matrix(bubble_m),
        plane_terms=_decompose_hermitian_matrix(plane_m),
        coup_terms=_decompose_hermitian_matrix(coup),
        mis_terms=_decompose_hermitian_matrix(mis),
    )


def _build_from_total(
    total: DirectSymbolicTermFamilyWeakHSubBlocks,
) -> DirectSymbolicSectorTermFamilyWeakHSubBlocks:
    # Recover the spec from the coordinate naming convention already fixed by the direct symbolic path.
    edge_dim = sum(1 for label in total.coordinate_labels_full if label.startswith("q_"))
    from weak_uploaded_hsub_direct_symbolic_full_graph_generator_v1 import _build_full_graph_spec  # local import

    spec = _build_full_graph_spec(edge_dim)
    M_sectors = _sectorize_matrix(total.M_full, spec)
    Gamma_sectors = _sectorize_matrix(total.Gamma_full, spec)
    B_sectors = _sectorize_matrix(total.B_full, spec)
    K_sectors = _sectorize_matrix(total.K_full, spec)

    def _sum_sectors(fams: SectorizedHermitianQuadraticTermFamilies) -> Array:
        return _c128(
            _assemble_terms(len(total.coordinate_labels_full), fams.ct_terms)
            + _assemble_terms(len(total.coordinate_labels_full), fams.rt_terms)
            + _assemble_terms(len(total.coordinate_labels_full), fams.bubble_terms)
            + _assemble_terms(len(total.coordinate_labels_full), fams.plane_terms)
            + _assemble_terms(len(total.coordinate_labels_full), fams.coup_terms)
            + _assemble_terms(len(total.coordinate_labels_full), fams.mis_terms)
        )

    return DirectSymbolicSectorTermFamilyWeakHSubBlocks(
        coordinate_labels_full=total.coordinate_labels_full,
        local_coordinate_labels=total.local_coordinate_labels,
        M_sectors=M_sectors,
        Gamma_sectors=Gamma_sectors,
        B_sectors=B_sectors,
        K_sectors=K_sectors,
        M_full=_sum_sectors(M_sectors),
        Gamma_full=_sum_sectors(Gamma_sectors),
        B_full=_sum_sectors(B_sectors),
        K_full=_sum_sectors(K_sectors),
        M_E=_c128(total.M_E),
        M_Q=_c128(total.M_Q),
        Gamma_E=_c128(total.Gamma_E),
        Gamma_Q=_c128(total.Gamma_Q),
        B_E=_c128(total.B_E),
        B_Q=_c128(total.B_Q),
        K_EE=_c128(total.K_EE),
        K_QQ=_c128(total.K_QQ),
        K_EQ=_c128(total.K_EQ),
    )


def build_direct_symbolic_sector_term_family_hsub_blocks(**kwargs: object) -> DirectSymbolicSectorTermFamilyWeakHSubBlocks:
    total = build_direct_symbolic_term_family_hsub_blocks(**kwargs)
    return _build_from_total(total)


def build_direct_symbolic_sector_term_family_hsub_block_differentials(**kwargs: object) -> DirectSymbolicSectorTermFamilyWeakHSubBlocks:
    total = build_direct_symbolic_term_family_hsub_block_differentials(**kwargs)
    return _build_from_total(total)


__all__ = [
    "SectorizedHermitianQuadraticTermFamilies",
    "DirectSymbolicSectorTermFamilyWeakHSubBlocks",
    "build_direct_symbolic_sector_term_family_hsub_blocks",
    "build_direct_symbolic_sector_term_family_hsub_block_differentials",
]
