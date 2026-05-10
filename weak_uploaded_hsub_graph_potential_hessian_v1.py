from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_local_potential_hessian_v1 import (
    LocalPotentialDerivedWeakHSubBlocks,
    build_local_potential_derived_hsub_block_differentials,
    build_local_potential_derived_hsub_blocks,
)

Array = np.ndarray


def _c128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _zeros(n: int) -> Array:
    return np.zeros((n, n), dtype=np.complex128)


def _graph_decompose(k_block: Array) -> tuple[Array, Array, Array]:
    k_block = _c128(k_block)
    n = int(k_block.shape[0])
    weights = np.zeros((n, n), dtype=np.complex128)
    for i in range(n):
        for j in range(i + 1, n):
            weights[i, j] = -k_block[i, j]
            weights[j, i] = -k_block[j, i]
    local_stiffness = np.diag(k_block) - np.sum(weights, axis=1)
    recon = np.diag(local_stiffness + np.sum(weights, axis=1))
    for i in range(n):
        for j in range(i + 1, n):
            recon[i, j] = -weights[i, j]
            recon[j, i] = -weights[j, i]
    return _c128(local_stiffness), _c128(weights), _c128(recon)


def _embed(block: Array, sl: slice, n_tot: int) -> Array:
    out = _zeros(n_tot)
    out[sl, sl] = _c128(block)
    return out


def _embed_cross(block: Array, left: slice, right: slice, n_tot: int) -> Array:
    out = _zeros(n_tot)
    out[left, right] = _c128(block)
    out[right, left] = _c128(block).conj().T
    return out


@dataclass(frozen=True)
class GraphPotentialDerivedWeakHSubBlocks:
    coordinate_labels: tuple[str, ...]
    edge_indices: tuple[int, ...]
    env_indices: tuple[int, ...]
    edge_graph_local_stiffness: Array
    edge_graph_weights: Array
    relay_graph_local_stiffness: Array
    relay_graph_weights: Array
    K_CT_graph: Array
    K_RT_graph: Array
    K_bubble_local: Array
    K_plane_local: Array
    K_coup_local: Array
    K_mis_local: Array
    M_local: Array
    Gamma_local: Array
    B_local: Array
    K_local: Array
    M_E: Array
    M_Q: Array
    Gamma_E: Array
    Gamma_Q: Array
    B_E: Array
    B_Q: Array
    K_EE: Array
    K_QQ: Array
    K_EQ: Array


def _group_slices(edge_dim: int) -> tuple[slice, slice, slice, slice, slice]:
    edge = slice(0, edge_dim)
    q_b = slice(edge_dim, edge_dim + 2)
    plane = slice(edge_dim + 2, edge_dim + 5)
    rt = slice(edge_dim + 5, 2 * edge_dim + 5)
    env = slice(edge_dim, 2 * edge_dim + 5)
    return edge, q_b, plane, rt, env


def _build_from_local(local: LocalPotentialDerivedWeakHSubBlocks) -> GraphPotentialDerivedWeakHSubBlocks:
    edge_dim = len(local.edge_indices)
    env_dim = len(local.env_indices)
    n_tot = edge_dim + env_dim
    edge, q_b, plane, rt, env = _group_slices(edge_dim)

    edge_k_local, edge_w, edge_recon = _graph_decompose(local.K_EE)
    relay_k_local, relay_w, relay_recon = _graph_decompose(local.K_RT[rt, rt])

    K_CT_graph = _embed(edge_recon, edge, n_tot)
    K_RT_graph = _embed(relay_recon, rt, n_tot)
    K_bubble_local = _embed(local.K_bubble[q_b, q_b], q_b, n_tot)
    K_plane_local = _embed(local.K_plane[plane, plane], plane, n_tot)

    K_coup_local = _zeros(n_tot)
    K_coup_local += _embed_cross(local.K_EQ, edge, env, n_tot)
    K_coup_local[q_b, plane] = local.K_coup[q_b, plane]
    K_coup_local[plane, q_b] = local.K_coup[plane, q_b]
    K_coup_local[q_b, rt] = local.K_coup[q_b, rt]
    K_coup_local[rt, q_b] = local.K_coup[rt, q_b]
    K_coup_local[plane, rt] = local.K_coup[plane, rt]
    K_coup_local[rt, plane] = local.K_coup[rt, plane]

    K_mis_local = _c128(local.K_local - (K_CT_graph + K_RT_graph + K_bubble_local + K_plane_local + K_coup_local))

    return GraphPotentialDerivedWeakHSubBlocks(
        coordinate_labels=local.coordinate_labels,
        edge_indices=local.edge_indices,
        env_indices=local.env_indices,
        edge_graph_local_stiffness=edge_k_local,
        edge_graph_weights=edge_w,
        relay_graph_local_stiffness=relay_k_local,
        relay_graph_weights=relay_w,
        K_CT_graph=K_CT_graph,
        K_RT_graph=K_RT_graph,
        K_bubble_local=K_bubble_local,
        K_plane_local=K_plane_local,
        K_coup_local=K_coup_local,
        K_mis_local=K_mis_local,
        M_local=_c128(local.M_local),
        Gamma_local=_c128(local.Gamma_local),
        B_local=_c128(local.B_local),
        K_local=_c128(local.K_local),
        M_E=_c128(local.M_E),
        M_Q=_c128(local.M_Q),
        Gamma_E=_c128(local.Gamma_E),
        Gamma_Q=_c128(local.Gamma_Q),
        B_E=_c128(local.B_E),
        B_Q=_c128(local.B_Q),
        K_EE=_c128(local.K_EE),
        K_QQ=_c128(local.K_QQ),
        K_EQ=_c128(local.K_EQ),
    )


def build_graph_potential_derived_hsub_blocks(**kwargs: object) -> GraphPotentialDerivedWeakHSubBlocks:
    local = build_local_potential_derived_hsub_blocks(**kwargs)
    return _build_from_local(local)


def build_graph_potential_derived_hsub_block_differentials(**kwargs: object) -> GraphPotentialDerivedWeakHSubBlocks:
    local = build_local_potential_derived_hsub_block_differentials(**kwargs)
    return _build_from_local(local)


__all__ = [
    "GraphPotentialDerivedWeakHSubBlocks",
    "build_graph_potential_derived_hsub_blocks",
    "build_graph_potential_derived_hsub_block_differentials",
]
