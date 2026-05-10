from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_complete_uploaded_graph_spec_v1 import (
    WeakUploadedCoordinateGraphSpec,
)
from weak_uploaded_hsub_direct_finite_full_graph_hessian_v1 import (
    DirectFiniteFullGraphWeakHSubBlocks,
    build_direct_finite_full_graph_hsub_block_differentials,
    build_direct_finite_full_graph_hsub_blocks,
)

Array = np.ndarray


def _c128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _zeros(n: int) -> Array:
    return np.zeros((n, n), dtype=np.complex128)


def _secondary_b_profile() -> complex:
    return np.complex128(0.42)


def _relay_pair_primary_profile() -> Array:
    prof = np.asarray([0.58, 0.42, 0.42, 0.58], dtype=float)
    prof /= np.linalg.norm(prof)
    return _c128(prof)


def _relay_pair_tail_profile() -> Array:
    prof = np.asarray([0.46, 0.54, 0.54, 0.46], dtype=float)
    prof /= np.linalg.norm(prof)
    return _c128(prof)


def _normalize_columns(G: Array) -> Array:
    out = _c128(G).copy()
    for col in range(out.shape[1]):
        norm = float(np.linalg.norm(out[:, col]))
        if norm > 1.0e-12:
            out[:, col] /= norm
    return _c128(out)


@dataclass(frozen=True)
class WeakUploadedCompleteGraphSkeletonSpec:
    edge_dim: int
    full_dim: int
    base_spec: WeakUploadedCoordinateGraphSpec
    coordinate_labels_full: tuple[str, ...]
    secondary_b_indices: tuple[int, ...]
    relay_pair_slices: tuple[slice, ...]
    relay_pair_labels: tuple[str, ...]
    route_pairs: tuple[tuple[int, int], ...]


@dataclass(frozen=True)
class CompleteFullGraphWeakHSubSkeletonBlocks:
    complete_graph_spec: WeakUploadedCompleteGraphSkeletonSpec
    coordinate_labels_full: tuple[str, ...]
    reduced_basis_labels: tuple[str, ...]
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


def _build_complete_graph_spec(base_spec: WeakUploadedCoordinateGraphSpec) -> WeakUploadedCompleteGraphSkeletonSpec:
    labels = list(base_spec.coordinate_labels_full)

    secondary_b_indices: list[int] = []
    for i in range(base_spec.edge_dim):
        secondary_b_indices.append(len(labels))
        labels.append(f"b_{i}_2")

    relay_pair_slices: list[slice] = []
    relay_pair_labels: list[str] = []
    edge_dim = int(base_spec.edge_dim)
    route_pairs_seen: set[tuple[int, int]] = set()
    route_pairs: list[tuple[int, int]] = []
    for i, j in base_spec.relay_route_edges:
        key = (min(int(i), int(j)), max(int(i), int(j)))
        if key[0] == key[1] or key in route_pairs_seen:
            continue
        route_pairs_seen.add(key)
        route_pairs.append(key)
    for span in range(2, edge_dim):
        for i in range(max(edge_dim - span, 0)):
            key = (i, i + span)
            if key in route_pairs_seen:
                continue
            route_pairs_seen.add(key)
            route_pairs.append(key)
    for i, j in route_pairs:
        start = len(labels)
        for m in range(1, 5):
            for n in range(1, 5):
                label = f"y_{i}_{j}_{m}{n}"
                labels.append(label)
                relay_pair_labels.append(label)
        relay_pair_slices.append(slice(start, start + 16))

    return WeakUploadedCompleteGraphSkeletonSpec(
        edge_dim=base_spec.edge_dim,
        full_dim=len(labels),
        base_spec=base_spec,
        coordinate_labels_full=tuple(labels),
        secondary_b_indices=tuple(secondary_b_indices),
        relay_pair_slices=tuple(relay_pair_slices),
        relay_pair_labels=tuple(relay_pair_labels),
        route_pairs=tuple(route_pairs),
    )


def _embed_base_block(base_block: Array, n_full: int, n_base: int) -> Array:
    out = _zeros(n_full)
    out[:n_base, :n_base] = _c128(base_block)
    return _c128(out)


def _augment_bubble_skeleton(
    spec: WeakUploadedCompleteGraphSkeletonSpec,
    base_spec: WeakUploadedCoordinateGraphSpec,
) -> tuple[Array, Array, Array, Array]:
    n = int(spec.full_dim)
    K = _zeros(n)
    M = _zeros(n)
    Gamma = _zeros(n)
    B = _zeros(n)
    for i, idx_b2 in enumerate(spec.secondary_b_indices):
        idx_q = base_spec.q_indices[i]
        idx_b1 = base_spec.b_indices[i]
        idx_phi = base_spec.phi_indices[i]
        idx_tau = base_spec.tau_indices[i]
        K[idx_b2, idx_b2] += 1.45
        K[idx_q, idx_b2] += -0.18
        K[idx_b2, idx_q] += -0.18
        K[idx_b1, idx_b2] += -0.31
        K[idx_b2, idx_b1] += -0.31
        K[idx_phi, idx_b2] += -0.05
        K[idx_b2, idx_phi] += -0.05
        K[idx_tau, idx_b2] += -0.03
        K[idx_b2, idx_tau] += -0.03
        M[idx_b2, idx_b2] += 1.12
        Gamma[idx_b2, idx_b2] += 0.045
        B[idx_b2, idx_b2] += 0.010
    return _c128(K), _c128(M), _c128(Gamma), _c128(B)


def _augment_relay_pair_skeleton(
    spec: WeakUploadedCompleteGraphSkeletonSpec,
    base_spec: WeakUploadedCoordinateGraphSpec,
) -> tuple[Array, Array, Array, Array]:
    n = int(spec.full_dim)
    K = _zeros(n)
    M = _zeros(n)
    Gamma = _zeros(n)
    B = _zeros(n)
    for pair_idx, sl in enumerate(spec.relay_pair_slices):
        i, j = spec.route_pairs[pair_idx]
        idx = np.arange(sl.start, sl.stop, dtype=int)
        span = max(int(j - i), 1)
        local = np.eye(16, dtype=np.complex128) * 0.84
        for a in range(4):
            for b in range(4):
                if a != b:
                    local[a, b] += -0.06
                    local[4 + a, 4 + b] += -0.06
                    local[8 + a, 8 + b] += -(0.04 + 0.01 * (span - 1))
                    local[12 + a, 12 + b] += -(0.04 + 0.01 * (span - 1))
        K[np.ix_(idx, idx)] += local
        M[np.ix_(idx, idx)] += 0.92 * np.eye(16, dtype=np.complex128)
        Gamma[np.ix_(idx, idx)] += (0.032 + 0.003 * (span - 1)) * np.eye(16, dtype=np.complex128)
        B[np.ix_(idx, idx)] += (0.006 + 0.001 * (span - 1)) * np.eye(16, dtype=np.complex128)

        left_local = np.arange(base_spec.y_index_slices[i].start, base_spec.y_index_slices[i].stop, dtype=int)
        right_local = np.arange(base_spec.y_index_slices[j].start, base_spec.y_index_slices[j].stop, dtype=int)
        K[np.ix_(left_local, idx[:4])] += -0.08 * np.eye(4, dtype=np.complex128)
        K[np.ix_(idx[:4], left_local)] += -0.08 * np.eye(4, dtype=np.complex128)
        K[np.ix_(right_local, idx[4:8])] += -0.08 * np.eye(4, dtype=np.complex128)
        K[np.ix_(idx[4:8], right_local)] += -0.08 * np.eye(4, dtype=np.complex128)
        K[np.ix_(left_local, idx[8:12])] += -0.04 * np.eye(4, dtype=np.complex128)
        K[np.ix_(idx[8:12], left_local)] += -0.04 * np.eye(4, dtype=np.complex128)
        K[np.ix_(right_local, idx[12:16])] += -0.04 * np.eye(4, dtype=np.complex128)
        K[np.ix_(idx[12:16], right_local)] += -0.04 * np.eye(4, dtype=np.complex128)
        if span > 1:
            for mid in range(i + 1, j):
                mid_local = np.arange(base_spec.y_index_slices[mid].start, base_spec.y_index_slices[mid].stop, dtype=int)
                K[np.ix_(mid_local, idx[8:12])] += -0.03 * np.eye(4, dtype=np.complex128)
                K[np.ix_(idx[8:12], mid_local)] += -0.03 * np.eye(4, dtype=np.complex128)
                K[np.ix_(mid_local, idx[12:16])] += -0.03 * np.eye(4, dtype=np.complex128)
                K[np.ix_(idx[12:16], mid_local)] += -0.03 * np.eye(4, dtype=np.complex128)
    return _c128(K), _c128(M), _c128(Gamma), _c128(B)


def _complete_graph_projection(
    spec: WeakUploadedCompleteGraphSkeletonSpec,
    reduced_basis_labels: tuple[str, ...],
) -> Array:
    n_red = len(reduced_basis_labels)
    G = np.zeros((spec.full_dim, n_red), dtype=np.complex128)
    n_base = spec.base_spec.full_dim
    # Preserve the current direct finite full-graph reduced projection exactly
    # by keeping the running reduced basis support inside the original subspace.
    from weak_uploaded_hsub_direct_finite_full_graph_hessian_v1 import _reduced_basis_fields  # local import to avoid cycle at import time

    _, G_base = _reduced_basis_fields(spec.base_spec)
    G[:n_base, :] = _c128(G_base)
    edge_dim = int(spec.edge_dim)
    q_col = edge_dim
    b_col = edge_dim + 1
    phi_col = edge_dim + 2
    tau_col = edge_dim + 3
    kappa_col = edge_dim + 4
    relay_col0 = edge_dim + 5
    avg = _c128(np.ones(edge_dim, dtype=float) / np.sqrt(max(edge_dim, 1)))

    b2_amp = _secondary_b_profile()
    for i, idx_b2 in enumerate(spec.secondary_b_indices):
        G[idx_b2, b_col] = b2_amp * avg[i]
        G[idx_b2, q_col] = 0.18 * avg[i]
        G[idx_b2, tau_col] = 0.10 * avg[i]

    p_head = _relay_pair_primary_profile()
    p_tail = _relay_pair_tail_profile()
    for pair_idx, sl in enumerate(spec.relay_pair_slices):
        i, j = spec.route_pairs[pair_idx]
        idx = np.arange(sl.start, sl.stop, dtype=int)
        if relay_col0 + i < n_red:
            G[idx[:4], relay_col0 + i] = 0.36 * p_head
            G[idx[8:12], relay_col0 + i] = 0.22 * p_tail
        if relay_col0 + j < n_red:
            G[idx[4:8], relay_col0 + j] = 0.36 * p_head
            G[idx[12:16], relay_col0 + j] = 0.22 * p_tail
        G[idx[:4], phi_col] += 0.08 * p_head
        G[idx[4:8], phi_col] += 0.08 * p_head
        G[idx[8:12], kappa_col] += 0.05 * p_tail
        G[idx[12:16], kappa_col] += 0.05 * p_tail
    return _normalize_columns(G)


def _project_back(full: Array, G: Array, n_edge: int) -> tuple[Array, Array, Array]:
    red = _c128(G).conj().T @ _c128(full) @ _c128(G)
    return _c128(red[:n_edge, :n_edge]), _c128(red[n_edge:, n_edge:]), _c128(red[:n_edge, n_edge:])


def _build_from_base(base: DirectFiniteFullGraphWeakHSubBlocks) -> CompleteFullGraphWeakHSubSkeletonBlocks:
    base_spec = base.uploaded_graph_spec
    complete_spec = _build_complete_graph_spec(base_spec)
    n_base = int(base_spec.full_dim)
    n_full = int(complete_spec.full_dim)
    n_edge = int(base_spec.edge_dim)

    K_bubble_aug, M_bubble_aug, Gamma_bubble_aug, B_bubble_aug = _augment_bubble_skeleton(complete_spec, base_spec)
    K_rt_aug, M_rt_aug, Gamma_rt_aug, B_rt_aug = _augment_relay_pair_skeleton(complete_spec, base_spec)

    K_CT_full = _embed_base_block(base.K_CT_full, n_full, n_base)
    K_RT_full = _embed_base_block(base.K_RT_full, n_full, n_base) + K_rt_aug
    K_bubble_full = _embed_base_block(base.K_bubble_full, n_full, n_base) + K_bubble_aug
    K_plane_full = _embed_base_block(base.K_plane_full, n_full, n_base)
    K_coup_full = _embed_base_block(base.K_coup_full, n_full, n_base)
    K_mis_full = _embed_base_block(base.K_mis_full, n_full, n_base)
    K_full = _c128(K_CT_full + K_RT_full + K_bubble_full + K_plane_full + K_coup_full + K_mis_full)

    M_full = _embed_base_block(base.M_full, n_full, n_base) + M_bubble_aug + M_rt_aug
    Gamma_full = _embed_base_block(base.Gamma_full, n_full, n_base) + Gamma_bubble_aug + Gamma_rt_aug
    B_full = _embed_base_block(base.B_full, n_full, n_base) + B_bubble_aug + B_rt_aug

    G = _complete_graph_projection(complete_spec, base.reduced_basis_labels)
    M_E, M_Q, _ = _project_back(M_full, G, n_edge)
    Gamma_E, Gamma_Q, _ = _project_back(Gamma_full, G, n_edge)
    B_E, B_Q, _ = _project_back(B_full, G, n_edge)
    K_EE, K_QQ, K_EQ = _project_back(K_full, G, n_edge)

    return CompleteFullGraphWeakHSubSkeletonBlocks(
        complete_graph_spec=complete_spec,
        coordinate_labels_full=complete_spec.coordinate_labels_full,
        reduced_basis_labels=base.reduced_basis_labels,
        K_CT_full=K_CT_full,
        K_RT_full=K_RT_full,
        K_bubble_full=K_bubble_full,
        K_plane_full=K_plane_full,
        K_coup_full=K_coup_full,
        K_mis_full=K_mis_full,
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


def build_complete_full_graph_hessian_skeleton_blocks(**kwargs: object) -> CompleteFullGraphWeakHSubSkeletonBlocks:
    base = build_direct_finite_full_graph_hsub_blocks(**kwargs)
    return _build_from_base(base)


def build_complete_full_graph_hessian_skeleton_block_differentials(**kwargs: object) -> CompleteFullGraphWeakHSubSkeletonBlocks:
    base = build_direct_finite_full_graph_hsub_block_differentials(**kwargs)
    return _build_from_base(base)


__all__ = [
    "WeakUploadedCompleteGraphSkeletonSpec",
    "CompleteFullGraphWeakHSubSkeletonBlocks",
    "build_complete_full_graph_hessian_skeleton_blocks",
    "build_complete_full_graph_hessian_skeleton_block_differentials",
]
