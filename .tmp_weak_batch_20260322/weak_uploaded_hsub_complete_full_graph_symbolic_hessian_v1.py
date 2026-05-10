from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import sympy as sp

from weak_uploaded_hsub_complete_full_graph_hessian_skeleton_v1 import _complete_graph_projection
from weak_uploaded_hsub_complete_full_graph_potential_hessian_v1 import (
    CompleteFullGraphPotentialDerivedWeakHSubBlocks,
    build_complete_full_graph_potential_derived_hsub_block_differentials,
    build_complete_full_graph_potential_derived_hsub_blocks,
)

Array = np.ndarray


def _c128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _zeros(n: int) -> Array:
    return np.zeros((n, n), dtype=np.complex128)


@dataclass(frozen=True)
class SymbolicMixedWirtingerHamiltonian:
    coordinate_labels_full: tuple[str, ...]
    z_symbols: tuple[sp.Symbol, ...]
    zbar_symbols: tuple[sp.Symbol, ...]
    h_ct: sp.Expr
    h_rt: sp.Expr
    h_bubble: sp.Expr
    h_plane: sp.Expr
    h_coup: sp.Expr
    h_mis: sp.Expr
    h_total: sp.Expr


@dataclass(frozen=True)
class CompleteFullGraphLiteralSymbolicHessianBlocks:
    coordinate_labels_full: tuple[str, ...]
    reduced_basis_labels: tuple[str, ...]
    hamiltonian: SymbolicMixedWirtingerHamiltonian
    K_CT_full: Array
    K_RT_full: Array
    K_bubble_full: Array
    K_plane_full: Array
    K_coup_full: Array
    K_mis_full: Array
    K_full: Array
    K_EE: Array
    K_QQ: Array
    K_EQ: Array


def _sector_expr(
    labels: tuple[str, ...],
    z: tuple[sp.Symbol, ...],
    zbar: tuple[sp.Symbol, ...],
    local: Array,
    weights: Array,
    *,
    tol: float = 1.0e-15,
) -> sp.Expr:
    expr: sp.Expr = sp.Integer(0)
    local_arr = _c128(local)
    weight_arr = _c128(weights)
    n = len(labels)
    for i in range(n):
        coeff = complex(local_arr[i])
        if abs(coeff) > tol:
            expr += sp.nsimplify(coeff) * zbar[i] * z[i]
    for i in range(n):
        for j in range(i + 1, n):
            coeff = complex(0.5 * (weight_arr[i, j] + np.conjugate(weight_arr[j, i])))
            if abs(coeff) > tol:
                expr += sp.nsimplify(coeff) * (zbar[i] - zbar[j]) * (z[i] - z[j])
    return sp.expand(expr)


def _mixed_wirtinger_hessian(expr: sp.Expr, z: tuple[sp.Symbol, ...], zbar: tuple[sp.Symbol, ...]) -> Array:
    n = len(z)
    out = _zeros(n)
    for i in range(n):
        for j in range(n):
            out[i, j] = complex(sp.diff(expr, zbar[i], z[j]))
    return _c128(out)


def _project_back(full: Array, G: Array, n_edge: int) -> tuple[Array, Array, Array]:
    red = _c128(G).conj().T @ _c128(full) @ _c128(G)
    return _c128(red[:n_edge, :n_edge]), _c128(red[n_edge:, n_edge:]), _c128(red[:n_edge, n_edge:])


def _build_from_potential(pot: CompleteFullGraphPotentialDerivedWeakHSubBlocks) -> CompleteFullGraphLiteralSymbolicHessianBlocks:
    labels = tuple(pot.coordinate_labels_full)
    z = tuple(sp.symbols(f"z0:{len(labels)}", complex=True))
    zbar = tuple(sp.symbols(f"zb0:{len(labels)}", complex=True))

    h_ct = _sector_expr(labels, z, zbar, pot.ct_local_stiffness, pot.ct_pair_weights)
    h_rt = _sector_expr(labels, z, zbar, pot.rt_local_stiffness, pot.rt_pair_weights)
    h_bubble = _sector_expr(labels, z, zbar, pot.bubble_local_stiffness, pot.bubble_pair_weights)
    h_plane = _sector_expr(labels, z, zbar, pot.plane_local_stiffness, pot.plane_pair_weights)
    h_coup = _sector_expr(labels, z, zbar, pot.coup_local_stiffness, pot.coup_pair_weights)
    h_mis = _sector_expr(labels, z, zbar, pot.mis_local_stiffness, pot.mis_pair_weights)
    h_total = sp.expand(h_ct + h_rt + h_bubble + h_plane + h_coup + h_mis)

    K_CT_full = _mixed_wirtinger_hessian(h_ct, z, zbar)
    K_RT_full = _mixed_wirtinger_hessian(h_rt, z, zbar)
    K_bubble_full = _mixed_wirtinger_hessian(h_bubble, z, zbar)
    K_plane_full = _mixed_wirtinger_hessian(h_plane, z, zbar)
    K_coup_full = _mixed_wirtinger_hessian(h_coup, z, zbar)
    K_mis_full = _mixed_wirtinger_hessian(h_mis, z, zbar)
    K_full = _c128(K_CT_full + K_RT_full + K_bubble_full + K_plane_full + K_coup_full + K_mis_full)

    G = _complete_graph_projection(pot.complete_graph_spec, pot.reduced_basis_labels)
    edge_dim = int(pot.complete_graph_spec.edge_dim)
    K_EE, K_QQ, K_EQ = _project_back(K_full, G, edge_dim)

    return CompleteFullGraphLiteralSymbolicHessianBlocks(
        coordinate_labels_full=labels,
        reduced_basis_labels=tuple(pot.reduced_basis_labels),
        hamiltonian=SymbolicMixedWirtingerHamiltonian(
            coordinate_labels_full=labels,
            z_symbols=z,
            zbar_symbols=zbar,
            h_ct=h_ct,
            h_rt=h_rt,
            h_bubble=h_bubble,
            h_plane=h_plane,
            h_coup=h_coup,
            h_mis=h_mis,
            h_total=h_total,
        ),
        K_CT_full=K_CT_full,
        K_RT_full=K_RT_full,
        K_bubble_full=K_bubble_full,
        K_plane_full=K_plane_full,
        K_coup_full=K_coup_full,
        K_mis_full=K_mis_full,
        K_full=K_full,
        K_EE=K_EE,
        K_QQ=K_QQ,
        K_EQ=K_EQ,
    )


def build_complete_full_graph_literal_symbolic_hessian_blocks(**kwargs: object) -> CompleteFullGraphLiteralSymbolicHessianBlocks:
    pot = build_complete_full_graph_potential_derived_hsub_blocks(**kwargs)
    return _build_from_potential(pot)


def build_complete_full_graph_literal_symbolic_hessian_block_differentials(**kwargs: object) -> CompleteFullGraphLiteralSymbolicHessianBlocks:
    pot = build_complete_full_graph_potential_derived_hsub_block_differentials(**kwargs)
    return _build_from_potential(pot)


__all__ = [
    "SymbolicMixedWirtingerHamiltonian",
    "CompleteFullGraphLiteralSymbolicHessianBlocks",
    "build_complete_full_graph_literal_symbolic_hessian_blocks",
    "build_complete_full_graph_literal_symbolic_hessian_block_differentials",
]
