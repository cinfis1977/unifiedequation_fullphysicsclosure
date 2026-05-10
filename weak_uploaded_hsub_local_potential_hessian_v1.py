from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_local_coordinate_lift_v1 import (
    LocalCoordinateLiftedWeakHSubBlocks,
    build_local_coordinate_lifted_hsub_block_differentials,
    build_local_coordinate_lifted_hsub_blocks,
)

Array = np.ndarray


def _c128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


@dataclass(frozen=True)
class LocalPotentialDerivedWeakHSubBlocks:
    coordinate_labels: tuple[str, ...]
    edge_indices: tuple[int, ...]
    env_indices: tuple[int, ...]
    M_local: Array
    Gamma_local: Array
    B_local: Array
    K_local: Array
    M_CT: Array
    M_bubble: Array
    M_plane: Array
    M_RT: Array
    M_mis: Array
    Gamma_CT: Array
    Gamma_bubble: Array
    Gamma_plane: Array
    Gamma_RT: Array
    Gamma_coup: Array
    Gamma_mis: Array
    B_coup: Array
    B_mis: Array
    K_CT: Array
    K_bubble: Array
    K_plane: Array
    K_RT: Array
    K_coup: Array
    K_mis: Array
    M_E: Array
    M_Q: Array
    Gamma_E: Array
    Gamma_Q: Array
    B_E: Array
    B_Q: Array
    K_EE: Array
    K_QQ: Array
    K_EQ: Array


def _zeros(n: int) -> Array:
    return np.zeros((n, n), dtype=np.complex128)


def _embed_env(block: Array, env_slice: slice, n_tot: int) -> Array:
    out = _zeros(n_tot)
    out[env_slice, env_slice] = _c128(block)
    return out


def _embed_edge(block: Array, edge_slice: slice, n_tot: int) -> Array:
    out = _zeros(n_tot)
    out[edge_slice, edge_slice] = _c128(block)
    return out


def _embed_edge_env(block: Array, edge_slice: slice, env_slice: slice, n_tot: int) -> Array:
    out = _zeros(n_tot)
    out[edge_slice, env_slice] = _c128(block)
    out[env_slice, edge_slice] = _c128(block).conj().T
    return out


def _subblock(a: Array, rows: slice, cols: slice) -> Array:
    return _c128(a[rows, cols])


def _group_slices(edge_dim: int) -> tuple[slice, slice, slice, slice, slice]:
    edge = slice(0, edge_dim)
    q_b = slice(edge_dim, edge_dim + 2)
    plane = slice(edge_dim + 2, edge_dim + 5)
    rt = slice(edge_dim + 5, 2 * edge_dim + 5)
    env = slice(edge_dim, 2 * edge_dim + 5)
    return edge, q_b, plane, rt, env


def _build_local_potential_pieces_from_lifted(
    lifted: LocalCoordinateLiftedWeakHSubBlocks,
) -> LocalPotentialDerivedWeakHSubBlocks:
    edge_dim = len(lifted.edge_indices)
    env_dim = len(lifted.env_indices)
    n_tot = edge_dim + env_dim
    edge, q_b, plane, rt, env = _group_slices(edge_dim)

    M_local = _zeros(n_tot)
    Gamma_local = _zeros(n_tot)
    B_local = _zeros(n_tot)
    K_local = _zeros(n_tot)
    M_local[edge, edge] = _c128(lifted.M_E)
    M_local[env, env] = _c128(lifted.M_Q)
    Gamma_local[edge, edge] = _c128(lifted.Gamma_E)
    Gamma_local[env, env] = _c128(lifted.Gamma_Q)
    B_local[edge, edge] = _c128(lifted.B_E)
    B_local[env, env] = _c128(lifted.B_Q)
    K_local[edge, edge] = _c128(lifted.K_EE)
    K_local[env, env] = _c128(lifted.K_QQ)
    K_local[edge, env] = _c128(lifted.K_EQ)
    K_local[env, edge] = _c128(lifted.K_EQ).conj().T

    M_CT = _embed_edge(lifted.M_E, edge, n_tot)
    M_bubble = _embed_env(_subblock(lifted.M_Q, slice(0, 2), slice(0, 2)), q_b, n_tot)
    M_plane = _embed_env(_subblock(lifted.M_Q, slice(2, 5), slice(2, 5)), plane, n_tot)
    M_RT = _embed_env(_subblock(lifted.M_Q, slice(5, env_dim), slice(5, env_dim)), rt, n_tot)
    M_mis = _c128(M_local - (M_CT + M_bubble + M_plane + M_RT))

    Gamma_CT = _embed_edge(lifted.Gamma_E, edge, n_tot)
    Gamma_bubble = _embed_env(_subblock(lifted.Gamma_Q, slice(0, 2), slice(0, 2)), q_b, n_tot)
    Gamma_plane = _embed_env(_subblock(lifted.Gamma_Q, slice(2, 5), slice(2, 5)), plane, n_tot)
    Gamma_RT = _embed_env(_subblock(lifted.Gamma_Q, slice(5, env_dim), slice(5, env_dim)), rt, n_tot)
    Gamma_coup = _zeros(n_tot)
    Gamma_mis = _c128(Gamma_local - (Gamma_CT + Gamma_bubble + Gamma_plane + Gamma_RT + Gamma_coup))

    B_coup = _embed_edge(lifted.B_E, edge, n_tot)
    B_coup = _c128(B_coup + _embed_env(lifted.B_Q, env, n_tot))
    B_mis = _c128(B_local - B_coup)

    K_CT = _embed_edge(lifted.K_EE, edge, n_tot)
    K_bubble = _embed_env(_subblock(lifted.K_QQ, slice(0, 2), slice(0, 2)), q_b, n_tot)
    K_plane = _embed_env(_subblock(lifted.K_QQ, slice(2, 5), slice(2, 5)), plane, n_tot)
    K_RT = _embed_env(_subblock(lifted.K_QQ, slice(5, env_dim), slice(5, env_dim)), rt, n_tot)
    K_coup = _embed_edge_env(lifted.K_EQ, edge, env, n_tot)
    K_coup[q_b, plane] = _subblock(lifted.K_QQ, slice(0, 2), slice(2, 5))
    K_coup[plane, q_b] = K_coup[q_b, plane].conj().T
    K_coup[q_b, rt] = _subblock(lifted.K_QQ, slice(0, 2), slice(5, env_dim))
    K_coup[rt, q_b] = K_coup[q_b, rt].conj().T
    K_coup[plane, rt] = _subblock(lifted.K_QQ, slice(2, 5), slice(5, env_dim))
    K_coup[rt, plane] = K_coup[plane, rt].conj().T
    K_mis = _c128(K_local - (K_CT + K_bubble + K_plane + K_RT + K_coup))

    return LocalPotentialDerivedWeakHSubBlocks(
        coordinate_labels=lifted.coordinate_labels,
        edge_indices=lifted.edge_indices,
        env_indices=lifted.env_indices,
        M_local=M_local,
        Gamma_local=Gamma_local,
        B_local=B_local,
        K_local=K_local,
        M_CT=M_CT,
        M_bubble=M_bubble,
        M_plane=M_plane,
        M_RT=M_RT,
        M_mis=M_mis,
        Gamma_CT=Gamma_CT,
        Gamma_bubble=Gamma_bubble,
        Gamma_plane=Gamma_plane,
        Gamma_RT=Gamma_RT,
        Gamma_coup=Gamma_coup,
        Gamma_mis=Gamma_mis,
        B_coup=B_coup,
        B_mis=B_mis,
        K_CT=K_CT,
        K_bubble=K_bubble,
        K_plane=K_plane,
        K_RT=K_RT,
        K_coup=K_coup,
        K_mis=K_mis,
        M_E=_c128(lifted.M_E),
        M_Q=_c128(lifted.M_Q),
        Gamma_E=_c128(lifted.Gamma_E),
        Gamma_Q=_c128(lifted.Gamma_Q),
        B_E=_c128(lifted.B_E),
        B_Q=_c128(lifted.B_Q),
        K_EE=_c128(lifted.K_EE),
        K_QQ=_c128(lifted.K_QQ),
        K_EQ=_c128(lifted.K_EQ),
    )


def build_local_potential_derived_hsub_blocks(**kwargs: object) -> LocalPotentialDerivedWeakHSubBlocks:
    lifted = build_local_coordinate_lifted_hsub_blocks(**kwargs)
    return _build_local_potential_pieces_from_lifted(lifted)


def build_local_potential_derived_hsub_block_differentials(**kwargs: object) -> LocalPotentialDerivedWeakHSubBlocks:
    lifted = build_local_coordinate_lifted_hsub_block_differentials(**kwargs)
    return _build_local_potential_pieces_from_lifted(lifted)


__all__ = [
    "LocalPotentialDerivedWeakHSubBlocks",
    "build_local_potential_derived_hsub_blocks",
    "build_local_potential_derived_hsub_block_differentials",
]
