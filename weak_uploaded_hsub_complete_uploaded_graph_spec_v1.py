from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class WeakUploadedCoordinateGraphSpec:
    edge_dim: int
    full_dim: int
    cube_sites: tuple[str, ...]
    plane_cells: tuple[str, ...]
    coordinate_labels_full: tuple[str, ...]
    x_index_slices: tuple[slice, ...]
    q_indices: tuple[int, ...]
    b_indices: tuple[int, ...]
    phi_indices: tuple[int, ...]
    tau_indices: tuple[int, ...]
    kappa_indices: tuple[int, ...]
    y_index_slices: tuple[slice, ...]
    ct_route_edges: tuple[tuple[int, int], ...]
    relay_route_edges: tuple[tuple[int, int], ...]
    ct_corner_links: tuple[tuple[tuple[int, int], tuple[int, int]], ...]
    relay_face_links: tuple[tuple[tuple[int, int], tuple[int, int]], ...]


def _route_neighbor_pairs(edge_dim: int) -> tuple[tuple[int, int], ...]:
    return tuple((i, i + 1) for i in range(max(edge_dim - 1, 0)))


def build_complete_uploaded_style_graph_spec(edge_dim: int) -> WeakUploadedCoordinateGraphSpec:
    edge_dim = int(edge_dim)
    if edge_dim <= 0:
        raise ValueError("edge_dim must be positive")

    labels: list[str] = []
    x_slices: list[slice] = []
    for i in range(edge_dim):
        start = len(labels)
        for a in range(8):
            labels.append(f"x_{i}_{a + 1}")
        x_slices.append(slice(start, start + 8))

    q_idx: list[int] = []
    b_idx: list[int] = []
    phi_idx: list[int] = []
    tau_idx: list[int] = []
    kappa_idx: list[int] = []
    for prefix, bucket in (
        ("q", q_idx),
        ("b", b_idx),
        ("phi", phi_idx),
        ("tau", tau_idx),
        ("kappa", kappa_idx),
    ):
        for i in range(edge_dim):
            bucket.append(len(labels))
            labels.append(f"{prefix}_{i}")

    y_slices: list[slice] = []
    for i in range(edge_dim):
        start = len(labels)
        labels.extend([f"y_{i}_11", f"y_{i}_12", f"y_{i}_21", f"y_{i}_22"])
        y_slices.append(slice(start, start + 4))

    ct_route_edges = _route_neighbor_pairs(edge_dim)
    relay_route_edges = _route_neighbor_pairs(edge_dim)

    ct_corner_links: list[tuple[tuple[int, int], tuple[int, int]]] = []
    for i in range(edge_dim):
        for a in range(8):
            ct_corner_links.append(((i, a), (i, (a + 1) % 8)))
    for i, j in ct_route_edges:
        for a in range(8):
            ct_corner_links.append(((i, a), (j, a)))

    relay_face_links: list[tuple[tuple[int, int], tuple[int, int]]] = []
    for i in range(edge_dim):
        relay_face_links.extend(
            [
                ((i, 0), (i, 1)),
                ((i, 0), (i, 2)),
                ((i, 1), (i, 3)),
                ((i, 2), (i, 3)),
            ]
        )
    for i, j in relay_route_edges:
        for m in range(4):
            relay_face_links.append(((i, m), (j, m)))

    cube_sites = tuple(f"cube_{i}" for i in range(edge_dim))
    plane_cells = tuple(f"cell_{i}" for i in range(edge_dim))

    return WeakUploadedCoordinateGraphSpec(
        edge_dim=edge_dim,
        full_dim=len(labels),
        cube_sites=cube_sites,
        plane_cells=plane_cells,
        coordinate_labels_full=tuple(labels),
        x_index_slices=tuple(x_slices),
        q_indices=tuple(q_idx),
        b_indices=tuple(b_idx),
        phi_indices=tuple(phi_idx),
        tau_indices=tuple(tau_idx),
        kappa_indices=tuple(kappa_idx),
        y_index_slices=tuple(y_slices),
        ct_route_edges=ct_route_edges,
        relay_route_edges=relay_route_edges,
        ct_corner_links=tuple(ct_corner_links),
        relay_face_links=tuple(relay_face_links),
    )


__all__ = [
    "WeakUploadedCoordinateGraphSpec",
    "build_complete_uploaded_style_graph_spec",
]
