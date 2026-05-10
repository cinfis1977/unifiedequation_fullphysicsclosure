from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_direct_symbolic_full_graph_generator_v1 import (
    DirectSymbolicFullGraphWeakHSubBlocks,
    build_direct_symbolic_full_graph_hsub_block_differentials,
    build_direct_symbolic_full_graph_hsub_blocks,
)

Array = np.ndarray


def _c128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _zeros(n: int) -> Array:
    return np.zeros((n, n), dtype=np.complex128)


@dataclass(frozen=True)
class HermitianQuadraticTermArrays:
    diag_indices: Array
    diag_coeff: Array
    upper_left: Array
    upper_right: Array
    upper_coeff: Array


@dataclass(frozen=True)
class DirectSymbolicTermFamilyWeakHSubBlocks:
    coordinate_labels_full: tuple[str, ...]
    local_coordinate_labels: tuple[str, ...]
    M_terms: HermitianQuadraticTermArrays
    Gamma_terms: HermitianQuadraticTermArrays
    B_terms: HermitianQuadraticTermArrays
    K_terms: HermitianQuadraticTermArrays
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


def _decompose_hermitian_matrix(mat: Array, *, tol: float = 1.0e-15) -> HermitianQuadraticTermArrays:
    mat = _c128(mat)
    diag = np.diag(mat)
    diag_mask = np.abs(diag) > tol
    diag_indices = np.nonzero(diag_mask)[0].astype(np.int64)
    diag_coeff = _c128(diag[diag_mask])

    iu, ju = np.triu_indices(mat.shape[0], k=1)
    upper_vals = mat[iu, ju]
    off_mask = np.abs(upper_vals) > tol
    upper_left = iu[off_mask].astype(np.int64)
    upper_right = ju[off_mask].astype(np.int64)
    upper_coeff = _c128(upper_vals[off_mask])

    return HermitianQuadraticTermArrays(
        diag_indices=diag_indices,
        diag_coeff=diag_coeff,
        upper_left=upper_left,
        upper_right=upper_right,
        upper_coeff=upper_coeff,
    )


def _assemble_terms(n: int, terms: HermitianQuadraticTermArrays) -> Array:
    out = _zeros(n)
    if terms.diag_indices.size:
        out[terms.diag_indices, terms.diag_indices] += terms.diag_coeff
    if terms.upper_left.size:
        out[terms.upper_left, terms.upper_right] += terms.upper_coeff
        out[terms.upper_right, terms.upper_left] += np.conjugate(terms.upper_coeff)
    return _c128(0.5 * (out + out.conj().T))


def _build_from_direct(direct: DirectSymbolicFullGraphWeakHSubBlocks) -> DirectSymbolicTermFamilyWeakHSubBlocks:
    n = len(direct.coordinate_labels_full)
    M_terms = _decompose_hermitian_matrix(direct.M_full)
    Gamma_terms = _decompose_hermitian_matrix(direct.Gamma_full)
    B_terms = _decompose_hermitian_matrix(direct.B_full)
    K_terms = _decompose_hermitian_matrix(direct.K_full)

    return DirectSymbolicTermFamilyWeakHSubBlocks(
        coordinate_labels_full=direct.coordinate_labels_full,
        local_coordinate_labels=direct.local_coordinate_labels,
        M_terms=M_terms,
        Gamma_terms=Gamma_terms,
        B_terms=B_terms,
        K_terms=K_terms,
        M_full=_assemble_terms(n, M_terms),
        Gamma_full=_assemble_terms(n, Gamma_terms),
        B_full=_assemble_terms(n, B_terms),
        K_full=_assemble_terms(n, K_terms),
        M_E=_c128(direct.M_E),
        M_Q=_c128(direct.M_Q),
        Gamma_E=_c128(direct.Gamma_E),
        Gamma_Q=_c128(direct.Gamma_Q),
        B_E=_c128(direct.B_E),
        B_Q=_c128(direct.B_Q),
        K_EE=_c128(direct.K_EE),
        K_QQ=_c128(direct.K_QQ),
        K_EQ=_c128(direct.K_EQ),
    )


def build_direct_symbolic_term_family_hsub_blocks(**kwargs: object) -> DirectSymbolicTermFamilyWeakHSubBlocks:
    direct = build_direct_symbolic_full_graph_hsub_blocks(**kwargs)
    return _build_from_direct(direct)


def build_direct_symbolic_term_family_hsub_block_differentials(**kwargs: object) -> DirectSymbolicTermFamilyWeakHSubBlocks:
    direct = build_direct_symbolic_full_graph_hsub_block_differentials(**kwargs)
    return _build_from_direct(direct)


__all__ = [
    "HermitianQuadraticTermArrays",
    "DirectSymbolicTermFamilyWeakHSubBlocks",
    "build_direct_symbolic_term_family_hsub_blocks",
    "build_direct_symbolic_term_family_hsub_block_differentials",
]
