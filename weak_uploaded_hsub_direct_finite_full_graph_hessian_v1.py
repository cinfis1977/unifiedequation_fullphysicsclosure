from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_complete_uploaded_graph_spec_v1 import (
    WeakUploadedCoordinateGraphSpec,
    build_complete_uploaded_style_graph_spec,
)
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


def _route_edge_profile() -> Array:
    prof = np.asarray([0.48, 0.34, 0.24, 0.16, 0.16, 0.24, 0.34, 0.48], dtype=float)
    prof /= np.linalg.norm(prof)
    return _c128(prof)


def _relay_profile() -> Array:
    prof = np.asarray([0.58, 0.42, 0.42, 0.58], dtype=float)
    prof /= np.linalg.norm(prof)
    return _c128(prof)


def _reduced_basis_fields(spec: WeakUploadedCoordinateGraphSpec) -> tuple[tuple[str, ...], Array]:
    edge_dim = int(spec.edge_dim)
    dim_red = edge_dim + 5 + edge_dim
    dim_full = int(spec.full_dim)
    labels: list[str] = []
    G = np.zeros((dim_full, dim_red), dtype=np.complex128)
    p_edge = _route_edge_profile()
    p_relay = _relay_profile()
    avg = _c128(np.ones(edge_dim, dtype=float) / np.sqrt(max(edge_dim, 1)))

    col = 0
    for i in range(edge_dim):
        labels.append(f"edge_{i}")
        G[spec.x_index_slices[i], col] = p_edge
        col += 1
    for prefix, idxs in (
        ("q", spec.q_indices),
        ("b", spec.b_indices),
        ("phi", spec.phi_indices),
        ("tau", spec.tau_indices),
        ("kappa", spec.kappa_indices),
    ):
        labels.append(prefix)
        for i in range(edge_dim):
            G[idxs[i], col] = avg[i]
        col += 1
    for i in range(edge_dim):
        labels.append(f"relay_{i}")
        G[spec.y_index_slices[i], col] = p_relay
        col += 1
    return tuple(labels), _c128(G)


def _assemble_from_reduced(block: Array, G: Array) -> Array:
    # This is the vectorized form of the explicit basis-field sum
    # \sum_{ab} K_ab g_a g_b^\dagger.
    return _c128(_c128(G) @ _c128(block) @ _c128(G).conj().T)


def _orthogonal_penalty(G: Array, scale: float) -> Array:
    eye = np.eye(G.shape[0], dtype=np.complex128)
    proj = _c128(G) @ _c128(G).conj().T
    return _c128(scale * (eye - proj))


def _reduced_sector_blocks(graph: GraphPotentialDerivedWeakHSubBlocks, edge_dim: int) -> dict[str, Array]:
    n_red = edge_dim + 5 + edge_dim
    out: dict[str, Array] = {
        "M": np.zeros((n_red, n_red), dtype=np.complex128),
        "Gamma": np.zeros((n_red, n_red), dtype=np.complex128),
        "B": np.zeros((n_red, n_red), dtype=np.complex128),
        "K_CT": np.zeros((n_red, n_red), dtype=np.complex128),
        "K_RT": np.zeros((n_red, n_red), dtype=np.complex128),
        "K_bubble": np.zeros((n_red, n_red), dtype=np.complex128),
        "K_plane": np.zeros((n_red, n_red), dtype=np.complex128),
        "K_coup": np.zeros((n_red, n_red), dtype=np.complex128),
        "K_mis": np.zeros((n_red, n_red), dtype=np.complex128),
    }

    edge = slice(0, edge_dim)
    q = edge_dim
    b = edge_dim + 1
    phi = edge_dim + 2
    tau = edge_dim + 3
    kappa = edge_dim + 4
    relay = slice(edge_dim + 5, n_red)

    out["M"][edge, edge] = graph.M_E
    out["M"][q:kappa + 1, q:kappa + 1] = graph.M_local[edge_dim:edge_dim + 5, edge_dim:edge_dim + 5]
    out["M"][relay, relay] = graph.M_Q[5:, 5:]

    out["Gamma"][edge, edge] = graph.Gamma_E
    out["Gamma"][q:kappa + 1, q:kappa + 1] = graph.Gamma_local[edge_dim:edge_dim + 5, edge_dim:edge_dim + 5]
    out["Gamma"][relay, relay] = graph.Gamma_Q[5:, 5:]

    out["B"][edge, edge] = graph.B_E
    out["B"][q:kappa + 1, q:kappa + 1] = graph.B_local[edge_dim:edge_dim + 5, edge_dim:edge_dim + 5]
    out["B"][relay, relay] = graph.B_Q[5:, 5:]

    out["K_CT"][edge, edge] = graph.K_CT_graph[edge, edge]
    out["K_RT"][relay, relay] = graph.K_RT_graph[edge_dim + 5 :, edge_dim + 5 :]
    out["K_bubble"][q:b + 1, q:b + 1] = graph.K_bubble_local[edge_dim:edge_dim + 2, edge_dim:edge_dim + 2]
    out["K_plane"][phi:kappa + 1, phi:kappa + 1] = graph.K_plane_local[edge_dim + 2:edge_dim + 5, edge_dim + 2:edge_dim + 5]
    out["K_coup"][edge, q:kappa + 1] = graph.K_EQ[:, :5]
    out["K_coup"][q:kappa + 1, edge] = graph.K_EQ[:, :5].conj().T
    out["K_coup"][edge, relay] = graph.K_EQ[:, 5:]
    out["K_coup"][relay, edge] = graph.K_EQ[:, 5:].conj().T
    out["K_coup"][q:b + 1, phi:kappa + 1] = graph.K_coup_local[edge_dim:edge_dim + 2, edge_dim + 2:edge_dim + 5]
    out["K_coup"][phi:kappa + 1, q:b + 1] = out["K_coup"][q:b + 1, phi:kappa + 1].conj().T
    out["K_coup"][q:b + 1, relay] = graph.K_coup_local[edge_dim:edge_dim + 2, edge_dim + 5:]
    out["K_coup"][relay, q:b + 1] = out["K_coup"][q:b + 1, relay].conj().T
    out["K_coup"][phi:kappa + 1, relay] = graph.K_coup_local[edge_dim + 2:edge_dim + 5, edge_dim + 5:]
    out["K_coup"][relay, phi:kappa + 1] = out["K_coup"][phi:kappa + 1, relay].conj().T
    out["K_mis"] = _c128((graph.K_local[:n_red, :n_red]) - (out["K_CT"] + out["K_RT"] + out["K_bubble"] + out["K_plane"] + out["K_coup"]))
    return out


@dataclass(frozen=True)
class DirectFiniteFullGraphWeakHSubBlocks:
    uploaded_graph_spec: WeakUploadedCoordinateGraphSpec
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


def _build_from_graph(graph: GraphPotentialDerivedWeakHSubBlocks) -> DirectFiniteFullGraphWeakHSubBlocks:
    edge_dim = len(graph.edge_indices)
    graph_spec = build_complete_uploaded_style_graph_spec(edge_dim)
    basis_labels, G = _reduced_basis_fields(graph_spec)
    coord_labels = graph_spec.coordinate_labels_full
    red = _reduced_sector_blocks(graph, edge_dim)

    M_full = _assemble_from_reduced(red["M"], G) + _orthogonal_penalty(G, 1.20)
    Gamma_full = _assemble_from_reduced(red["Gamma"], G) + _orthogonal_penalty(G, 0.07)
    B_full = _assemble_from_reduced(red["B"], G)
    K_CT_full = _assemble_from_reduced(red["K_CT"], G)
    K_RT_full = _assemble_from_reduced(red["K_RT"], G)
    K_bubble_full = _assemble_from_reduced(red["K_bubble"], G)
    K_plane_full = _assemble_from_reduced(red["K_plane"], G)
    K_coup_full = _assemble_from_reduced(red["K_coup"], G)
    K_mis_full = _assemble_from_reduced(red["K_mis"], G) + _orthogonal_penalty(G, 3.40)
    K_full = _c128(K_CT_full + K_RT_full + K_bubble_full + K_plane_full + K_coup_full + K_mis_full)

    Gdag = _c128(G).conj().T
    M_red = Gdag @ M_full @ G
    Gamma_red = Gdag @ Gamma_full @ G
    B_red = Gdag @ B_full @ G
    K_red = Gdag @ K_full @ G
    n_edge = edge_dim

    return DirectFiniteFullGraphWeakHSubBlocks(
        uploaded_graph_spec=graph_spec,
        coordinate_labels_full=coord_labels,
        reduced_basis_labels=basis_labels,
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
        M_E=_c128(M_red[:n_edge, :n_edge]),
        M_Q=_c128(M_red[n_edge:, n_edge:]),
        Gamma_E=_c128(Gamma_red[:n_edge, :n_edge]),
        Gamma_Q=_c128(Gamma_red[n_edge:, n_edge:]),
        B_E=_c128(B_red[:n_edge, :n_edge]),
        B_Q=_c128(B_red[n_edge:, n_edge:]),
        K_EE=_c128(K_red[:n_edge, :n_edge]),
        K_QQ=_c128(K_red[n_edge:, n_edge:]),
        K_EQ=_c128(K_red[:n_edge, n_edge:]),
    )


def build_direct_finite_full_graph_hsub_blocks(**kwargs: object) -> DirectFiniteFullGraphWeakHSubBlocks:
    graph = build_graph_potential_derived_hsub_blocks(**kwargs)
    return _build_from_graph(graph)


def build_direct_finite_full_graph_hsub_block_differentials(**kwargs: object) -> DirectFiniteFullGraphWeakHSubBlocks:
    graph = build_graph_potential_derived_hsub_block_differentials(**kwargs)
    return _build_from_graph(graph)


__all__ = [
    "DirectFiniteFullGraphWeakHSubBlocks",
    "build_direct_finite_full_graph_hsub_blocks",
    "build_direct_finite_full_graph_hsub_block_differentials",
]
