from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_graph_potential_hessian_v1 import (
    GraphPotentialDerivedWeakHSubBlocks,
    build_graph_potential_derived_hsub_block_differentials,
    build_graph_potential_derived_hsub_blocks,
)

Array = np.ndarray


def _c128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _zeros(n: int) -> Array:
    return np.zeros((n, n), dtype=np.complex128)


def _block_diag_square(a: Array, b: Array) -> Array:
    out = _zeros(a.shape[0] + b.shape[0])
    out[: a.shape[0], : a.shape[1]] = _c128(a)
    out[a.shape[0] :, a.shape[1] :] = _c128(b)
    return _c128(out)


def _route_edge_profile() -> Array:
    prof = np.asarray([0.48, 0.34, 0.24, 0.16, 0.16, 0.24, 0.34, 0.48], dtype=float)
    prof /= np.linalg.norm(prof)
    return prof


def _relay_profile() -> Array:
    prof = np.asarray([0.58, 0.42, 0.42, 0.58], dtype=float)
    prof /= np.linalg.norm(prof)
    return prof


def _edge_full_lift(edge_dim: int) -> Array:
    prof = _route_edge_profile()
    lift = np.zeros((8 * edge_dim, edge_dim), dtype=np.complex128)
    for i in range(edge_dim):
        lift[8 * i : 8 * (i + 1), i] = _c128(prof)
    return _c128(lift)


def _env_full_lift(edge_dim: int) -> Array:
    prof = _relay_profile()
    n_full = 9 * edge_dim
    n_red = 5 + edge_dim
    lift = np.zeros((n_full, n_red), dtype=np.complex128)
    avg = np.ones(edge_dim, dtype=float) / np.sqrt(max(edge_dim, 1))
    for col in range(5):
        start = col * edge_dim
        lift[start : start + edge_dim, col] = _c128(avg)
    for i in range(edge_dim):
        start = 5 * edge_dim + 4 * i
        lift[start : start + 4, 5 + i] = _c128(prof)
    return _c128(lift)


def _block_diag_lift(a: Array, b: Array) -> Array:
    out = np.zeros((a.shape[0] + b.shape[0], a.shape[1] + b.shape[1]), dtype=np.complex128)
    out[: a.shape[0], : a.shape[1]] = _c128(a)
    out[a.shape[0] :, a.shape[1] :] = _c128(b)
    return _c128(out)


def _orthogonal_penalty(lift: Array, k_scale: float) -> Array:
    eye = np.eye(lift.shape[0], dtype=np.complex128)
    proj = _c128(lift) @ _c128(lift).conj().T
    return _c128(k_scale * (eye - proj))


def _lift_piece(lift: Array, block: Array, orth: Array | None = None) -> Array:
    out = _c128(lift) @ _c128(block) @ _c128(lift).conj().T
    if orth is not None:
        out = out + _c128(orth)
    return _c128(out)


@dataclass(frozen=True)
class LiteralFullGraphWeakHSubBlocks:
    coordinate_labels_full: tuple[str, ...]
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


def _coordinate_labels(edge_dim: int) -> tuple[str, ...]:
    labels: list[str] = []
    for i in range(edge_dim):
        for a in range(8):
            labels.append(f"x_{i}_{a+1}")
    for prefix in ("q", "b", "phi", "tau", "kappa"):
        for i in range(edge_dim):
            labels.append(f"{prefix}_{i}")
    for i in range(edge_dim):
        labels.extend([f"y_{i}_11", f"y_{i}_12", f"y_{i}_21", f"y_{i}_22"])
    return tuple(labels)


def _build_from_graph(
    graph: GraphPotentialDerivedWeakHSubBlocks,
) -> LiteralFullGraphWeakHSubBlocks:
    edge_dim = len(graph.edge_indices)
    edge_lift = _edge_full_lift(edge_dim)
    env_lift = _env_full_lift(edge_dim)
    lift_full = _block_diag_lift(edge_lift, env_lift)
    k_orth = _block_diag_square(_orthogonal_penalty(edge_lift, 3.40), _orthogonal_penalty(env_lift, 3.70))
    m_orth = _block_diag_square(_orthogonal_penalty(edge_lift, 1.20), _orthogonal_penalty(env_lift, 1.28))
    gamma_orth = _block_diag_square(_orthogonal_penalty(edge_lift, 0.07), _orthogonal_penalty(env_lift, 0.08))

    K_CT_full = _lift_piece(lift_full, graph.K_CT_graph, None)
    K_RT_full = _lift_piece(lift_full, graph.K_RT_graph, None)
    K_bubble_full = _lift_piece(lift_full, graph.K_bubble_local, None)
    K_plane_full = _lift_piece(lift_full, graph.K_plane_local, None)
    K_coup_full = _lift_piece(lift_full, graph.K_coup_local, None)
    K_mis_full = _lift_piece(lift_full, graph.K_mis_local, k_orth)
    K_full = _c128(K_CT_full + K_RT_full + K_bubble_full + K_plane_full + K_coup_full + K_mis_full)
    M_full = _lift_piece(lift_full, graph.M_local, m_orth)
    Gamma_full = _lift_piece(lift_full, graph.Gamma_local, gamma_orth)
    B_full = _lift_piece(lift_full, graph.B_local, None)

    lift_dag = _c128(lift_full).conj().T
    M_local_proj = lift_dag @ M_full @ _c128(lift_full)
    Gamma_local_proj = lift_dag @ Gamma_full @ _c128(lift_full)
    B_local_proj = lift_dag @ B_full @ _c128(lift_full)
    K_local_proj = lift_dag @ K_full @ _c128(lift_full)
    n_edge = edge_dim

    return LiteralFullGraphWeakHSubBlocks(
        coordinate_labels_full=_coordinate_labels(edge_dim),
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
        M_E=_c128(M_local_proj[:n_edge, :n_edge]),
        M_Q=_c128(M_local_proj[n_edge:, n_edge:]),
        Gamma_E=_c128(Gamma_local_proj[:n_edge, :n_edge]),
        Gamma_Q=_c128(Gamma_local_proj[n_edge:, n_edge:]),
        B_E=_c128(B_local_proj[:n_edge, :n_edge]),
        B_Q=_c128(B_local_proj[n_edge:, n_edge:]),
        K_EE=_c128(K_local_proj[:n_edge, :n_edge]),
        K_QQ=_c128(K_local_proj[n_edge:, n_edge:]),
        K_EQ=_c128(K_local_proj[:n_edge, n_edge:]),
    )


def build_literal_full_graph_hsub_blocks(**kwargs: object) -> LiteralFullGraphWeakHSubBlocks:
    graph = build_graph_potential_derived_hsub_blocks(**kwargs)
    return _build_from_graph(graph)


def build_literal_full_graph_hsub_block_differentials(**kwargs: object) -> LiteralFullGraphWeakHSubBlocks:
    graph = build_graph_potential_derived_hsub_block_differentials(**kwargs)
    return _build_from_graph(graph)


__all__ = [
    "LiteralFullGraphWeakHSubBlocks",
    "build_literal_full_graph_hsub_blocks",
    "build_literal_full_graph_hsub_block_differentials",
]
