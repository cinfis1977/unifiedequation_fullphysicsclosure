from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_complete_full_graph_hessian_skeleton_v1 import (
    CompleteFullGraphWeakHSubSkeletonBlocks,
    WeakUploadedCompleteGraphSkeletonSpec,
    build_complete_full_graph_hessian_skeleton_block_differentials,
    build_complete_full_graph_hessian_skeleton_blocks,
)

Array = np.ndarray


def _c128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _zeros(n: int) -> Array:
    return np.zeros((n, n), dtype=np.complex128)


def _pairwise_decompose(k_block: Array) -> tuple[Array, Array, Array]:
    k_block = _c128(k_block)
    weights = -_c128(k_block)
    np.fill_diagonal(weights, 0.0)
    local = np.diag(k_block) - np.sum(weights, axis=1)
    recon = -_c128(weights)
    np.fill_diagonal(recon, local + np.sum(weights, axis=1))
    return _c128(local), _c128(weights), _c128(recon)


@dataclass(frozen=True)
class CompleteFullGraphPotentialDerivedWeakHSubBlocks:
    complete_graph_spec: WeakUploadedCompleteGraphSkeletonSpec
    coordinate_labels_full: tuple[str, ...]
    reduced_basis_labels: tuple[str, ...]
    ct_local_stiffness: Array
    ct_pair_weights: Array
    rt_local_stiffness: Array
    rt_pair_weights: Array
    bubble_local_stiffness: Array
    bubble_pair_weights: Array
    plane_local_stiffness: Array
    plane_pair_weights: Array
    coup_local_stiffness: Array
    coup_pair_weights: Array
    mis_local_stiffness: Array
    mis_pair_weights: Array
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


def _build_from_skeleton(
    skeleton: CompleteFullGraphWeakHSubSkeletonBlocks,
) -> CompleteFullGraphPotentialDerivedWeakHSubBlocks:
    ct_local, ct_w, K_CT_full = _pairwise_decompose(skeleton.K_CT_full)
    rt_local, rt_w, K_RT_full = _pairwise_decompose(skeleton.K_RT_full)
    bubble_local, bubble_w, K_bubble_full = _pairwise_decompose(skeleton.K_bubble_full)
    plane_local, plane_w, K_plane_full = _pairwise_decompose(skeleton.K_plane_full)
    coup_local, coup_w, K_coup_full = _pairwise_decompose(skeleton.K_coup_full)
    mis_local, mis_w, K_mis_full = _pairwise_decompose(skeleton.K_mis_full)
    K_full = _c128(K_CT_full + K_RT_full + K_bubble_full + K_plane_full + K_coup_full + K_mis_full)

    return CompleteFullGraphPotentialDerivedWeakHSubBlocks(
        complete_graph_spec=skeleton.complete_graph_spec,
        coordinate_labels_full=skeleton.coordinate_labels_full,
        reduced_basis_labels=skeleton.reduced_basis_labels,
        ct_local_stiffness=ct_local,
        ct_pair_weights=ct_w,
        rt_local_stiffness=rt_local,
        rt_pair_weights=rt_w,
        bubble_local_stiffness=bubble_local,
        bubble_pair_weights=bubble_w,
        plane_local_stiffness=plane_local,
        plane_pair_weights=plane_w,
        coup_local_stiffness=coup_local,
        coup_pair_weights=coup_w,
        mis_local_stiffness=mis_local,
        mis_pair_weights=mis_w,
        K_CT_full=K_CT_full,
        K_RT_full=K_RT_full,
        K_bubble_full=K_bubble_full,
        K_plane_full=K_plane_full,
        K_coup_full=K_coup_full,
        K_mis_full=K_mis_full,
        K_full=K_full,
        M_full=_c128(skeleton.M_full),
        Gamma_full=_c128(skeleton.Gamma_full),
        B_full=_c128(skeleton.B_full),
        M_E=_c128(skeleton.M_E),
        M_Q=_c128(skeleton.M_Q),
        Gamma_E=_c128(skeleton.Gamma_E),
        Gamma_Q=_c128(skeleton.Gamma_Q),
        B_E=_c128(skeleton.B_E),
        B_Q=_c128(skeleton.B_Q),
        K_EE=_c128(skeleton.K_EE),
        K_QQ=_c128(skeleton.K_QQ),
        K_EQ=_c128(skeleton.K_EQ),
    )


def build_complete_full_graph_potential_derived_hsub_blocks(**kwargs: object) -> CompleteFullGraphPotentialDerivedWeakHSubBlocks:
    skeleton = build_complete_full_graph_hessian_skeleton_blocks(**kwargs)
    return _build_from_skeleton(skeleton)


def build_complete_full_graph_potential_derived_hsub_block_differentials(**kwargs: object) -> CompleteFullGraphPotentialDerivedWeakHSubBlocks:
    skeleton = build_complete_full_graph_hessian_skeleton_block_differentials(**kwargs)
    return _build_from_skeleton(skeleton)


__all__ = [
    "CompleteFullGraphPotentialDerivedWeakHSubBlocks",
    "build_complete_full_graph_potential_derived_hsub_blocks",
    "build_complete_full_graph_potential_derived_hsub_block_differentials",
]
