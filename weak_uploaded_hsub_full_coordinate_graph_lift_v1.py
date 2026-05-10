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


def _block_diag(a: Array, b: Array) -> Array:
    out = _zeros(a.shape[0] + b.shape[0])
    out[: a.shape[0], : a.shape[0]] = _c128(a)
    out[a.shape[0] :, a.shape[0] :] = _c128(b)
    return out


def _block_diag_lift(a: Array, b: Array) -> Array:
    out = np.zeros((a.shape[0] + b.shape[0], a.shape[1] + b.shape[1]), dtype=np.complex128)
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


def _edge_full_lift(edge_dim: int) -> tuple[Array, tuple[str, ...]]:
    prof = _route_edge_profile()
    full_dim = 8 * edge_dim
    lift = np.zeros((full_dim, edge_dim), dtype=float)
    labels: list[str] = []
    for i in range(edge_dim):
        base = 8 * i
        lift[base : base + 8, i] = prof
        for a in range(8):
            labels.append(f"x_{i}_{a+1}")
    return _c128(lift), tuple(labels)


def _env_full_lift(edge_dim: int) -> tuple[Array, tuple[str, ...]]:
    # Reduced env coordinates are ordered as:
    # q, b, phi, tau, kappa, y_0 ... y_{N-1}
    relay_prof = _relay_profile()
    n_full = 9 * edge_dim
    n_reduced = 5 + edge_dim
    lift = np.zeros((n_full, n_reduced), dtype=float)
    labels: list[str] = []

    def put_global(col: int, prefix: str, start_block: int) -> None:
        vec = np.ones(edge_dim, dtype=float) / np.sqrt(max(edge_dim, 1))
        start = start_block * edge_dim
        lift[start : start + edge_dim, col] = vec
        for i in range(edge_dim):
            labels.append(f"{prefix}_{i}")

    put_global(0, "q", 0)
    put_global(1, "b", 1)
    put_global(2, "phi", 2)
    put_global(3, "tau", 3)
    put_global(4, "kappa", 4)

    for i in range(edge_dim):
        start = 5 * edge_dim + 4 * i
        lift[start : start + 4, 5 + i] = relay_prof
        labels.extend(
            [
                f"y_{i}_11",
                f"y_{i}_12",
                f"y_{i}_21",
                f"y_{i}_22",
            ]
        )
    return _c128(lift), tuple(labels)


def _orthogonal_penalty(lift: Array, m_scale: float, gamma_scale: float, k_scale: float) -> tuple[Array, Array, Array]:
    eye = np.eye(lift.shape[0], dtype=np.complex128)
    proj = _c128(lift) @ _c128(lift).conj().T
    p_orth = eye - proj
    return m_scale * p_orth, gamma_scale * p_orth, k_scale * p_orth


@dataclass(frozen=True)
class FullCoordinateGraphLiftedWeakHSubBlocks:
    coordinate_labels_full: tuple[str, ...]
    reduced_coordinate_labels: tuple[str, ...]
    lift_full: Array
    M_full: Array
    Gamma_full: Array
    B_full: Array
    K_full: Array
    K_CT_graph_full: Array
    K_RT_graph_full: Array
    K_bubble_local_full: Array
    K_plane_local_full: Array
    K_coup_local_full: Array
    K_mis_local_full: Array
    M_E: Array
    M_Q: Array
    Gamma_E: Array
    Gamma_Q: Array
    B_E: Array
    B_Q: Array
    K_EE: Array
    K_QQ: Array
    K_EQ: Array


def _lift_piece(lift: Array, block: Array, orth: Array | None = None) -> Array:
    out = _c128(lift) @ _c128(block) @ _c128(lift).conj().T
    if orth is not None:
        out = out + _c128(orth)
    return _c128(out)


def _build_from_graph(graph: GraphPotentialDerivedWeakHSubBlocks) -> FullCoordinateGraphLiftedWeakHSubBlocks:
    edge_dim = len(graph.edge_indices)
    edge_lift, edge_labels = _edge_full_lift(edge_dim)
    env_lift, env_labels = _env_full_lift(edge_dim)
    lift_full = _block_diag_lift(edge_lift, env_lift)
    reduced_labels = graph.coordinate_labels
    full_labels = edge_labels + env_labels

    edge_m_orth, edge_gamma_orth, edge_k_orth = _orthogonal_penalty(edge_lift, 1.20, 0.07, 3.40)
    env_m_orth, env_gamma_orth, env_k_orth = _orthogonal_penalty(env_lift, 1.28, 0.08, 3.70)
    full_m_orth = _block_diag(edge_m_orth, env_m_orth)
    full_gamma_orth = _block_diag(edge_gamma_orth, env_gamma_orth)
    full_k_orth = _block_diag(edge_k_orth, env_k_orth)

    M_full = _lift_piece(lift_full, graph.M_local, full_m_orth)
    Gamma_full = _lift_piece(lift_full, graph.Gamma_local, full_gamma_orth)
    B_full = _lift_piece(lift_full, graph.B_local, None)
    K_full = _lift_piece(lift_full, graph.K_local, full_k_orth)
    K_CT_graph_full = _lift_piece(lift_full, graph.K_CT_graph, None)
    K_RT_graph_full = _lift_piece(lift_full, graph.K_RT_graph, None)
    K_bubble_local_full = _lift_piece(lift_full, graph.K_bubble_local, None)
    K_plane_local_full = _lift_piece(lift_full, graph.K_plane_local, None)
    K_coup_local_full = _lift_piece(lift_full, graph.K_coup_local, None)
    K_mis_local_full = _lift_piece(lift_full, graph.K_mis_local, full_k_orth)

    lift_dag = _c128(lift_full).conj().T
    M_local_proj = lift_dag @ M_full @ _c128(lift_full)
    Gamma_local_proj = lift_dag @ Gamma_full @ _c128(lift_full)
    B_local_proj = lift_dag @ B_full @ _c128(lift_full)
    K_local_proj = lift_dag @ K_full @ _c128(lift_full)

    n_edge = edge_dim
    M_E = _c128(M_local_proj[:n_edge, :n_edge])
    M_Q = _c128(M_local_proj[n_edge:, n_edge:])
    Gamma_E = _c128(Gamma_local_proj[:n_edge, :n_edge])
    Gamma_Q = _c128(Gamma_local_proj[n_edge:, n_edge:])
    B_E = _c128(B_local_proj[:n_edge, :n_edge])
    B_Q = _c128(B_local_proj[n_edge:, n_edge:])
    K_EE = _c128(K_local_proj[:n_edge, :n_edge])
    K_QQ = _c128(K_local_proj[n_edge:, n_edge:])
    K_EQ = _c128(K_local_proj[:n_edge, n_edge:])

    return FullCoordinateGraphLiftedWeakHSubBlocks(
        coordinate_labels_full=full_labels,
        reduced_coordinate_labels=reduced_labels,
        lift_full=_c128(lift_full),
        M_full=M_full,
        Gamma_full=Gamma_full,
        B_full=B_full,
        K_full=K_full,
        K_CT_graph_full=K_CT_graph_full,
        K_RT_graph_full=K_RT_graph_full,
        K_bubble_local_full=K_bubble_local_full,
        K_plane_local_full=K_plane_local_full,
        K_coup_local_full=K_coup_local_full,
        K_mis_local_full=K_mis_local_full,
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


def build_full_coordinate_graph_lifted_hsub_blocks(**kwargs: object) -> FullCoordinateGraphLiftedWeakHSubBlocks:
    graph = build_graph_potential_derived_hsub_blocks(**kwargs)
    return _build_from_graph(graph)


def build_full_coordinate_graph_lifted_hsub_block_differentials(**kwargs: object) -> FullCoordinateGraphLiftedWeakHSubBlocks:
    graph = build_graph_potential_derived_hsub_block_differentials(**kwargs)
    return _build_from_graph(graph)


__all__ = [
    "FullCoordinateGraphLiftedWeakHSubBlocks",
    "build_full_coordinate_graph_lifted_hsub_blocks",
    "build_full_coordinate_graph_lifted_hsub_block_differentials",
]
