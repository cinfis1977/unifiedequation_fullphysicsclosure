from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_uploaded_hsub_reduced_kernel_v1 import (
    ReducedWeakHSubBlocks,
    build_reduced_uploaded_hsub_block_differentials,
    build_reduced_uploaded_hsub_blocks,
)

Array = np.ndarray


def _c128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


@dataclass(frozen=True)
class LocalCoordinateLiftedWeakHSubBlocks:
    coordinate_labels: tuple[str, ...]
    edge_indices: tuple[int, ...]
    env_indices: tuple[int, ...]
    M_E: Array
    M_Q: Array
    Gamma_E: Array
    Gamma_Q: Array
    B_E: Array
    B_Q: Array
    K_EE: Array
    K_QQ: Array
    K_EQ: Array


def _relay_mode_matrix(edge_dim: int) -> Array:
    if edge_dim < 2:
        return np.ones((edge_dim, 2), dtype=float)
    sheet = np.ones(edge_dim, dtype=float)
    sheet /= np.linalg.norm(sheet)
    ramp = np.linspace(-1.0, 1.0, edge_dim, dtype=float)
    ramp -= float(np.mean(ramp))
    ramp_norm = float(np.linalg.norm(ramp))
    if ramp_norm <= 1.0e-12:
        ramp = np.zeros(edge_dim, dtype=float)
        ramp[0] = 1.0
        if edge_dim > 1:
            ramp[1] = -1.0
        ramp_norm = float(np.linalg.norm(ramp))
    memory = ramp / max(ramp_norm, 1.0e-12)
    return np.column_stack([sheet, memory])


def _local_env_lift(edge_dim: int) -> tuple[Array, tuple[str, ...]]:
    y_labels = tuple(f"y_{i}" for i in range(edge_dim))
    labels = ("q", "b", "phi", "tau", "kappa", *y_labels)
    env_dim = len(labels)
    lift = np.zeros((env_dim, 6), dtype=float)

    # bubble mode lives on explicit q/b coordinates
    bubble = np.asarray([0.82, 0.57], dtype=float)
    bubble /= np.linalg.norm(bubble)
    lift[0:2, 0] = bubble

    # gate / lock / stiffness coordinates stay literal
    lift[2, 1] = 1.0
    lift[3, 2] = 1.0
    lift[4, 3] = 1.0

    # collective relay sheet / memory directions live on explicit y_i coordinates
    relay_modes = _relay_mode_matrix(edge_dim)
    lift[5:, 4] = relay_modes[:, 0]
    lift[5:, 5] = relay_modes[:, 1]

    qmat, _ = np.linalg.qr(lift)
    return _c128(qmat[:, :6]), labels


def _orthogonal_complement_penalty(edge_dim: int) -> tuple[Array, Array, Array]:
    env_dim = 5 + edge_dim
    eye = np.eye(env_dim, dtype=np.complex128)
    lift, _ = _local_env_lift(edge_dim)
    proj = lift @ lift.conj().T
    p_orth = eye - proj
    m_orth = (1.35 * p_orth).astype(np.complex128)
    gamma_orth = (0.08 * p_orth).astype(np.complex128)
    k_orth = (3.80 * p_orth).astype(np.complex128)
    return m_orth, gamma_orth, k_orth


def _lift_reduced_env_block(block: Array, lift: Array, orth: Array | None = None) -> Array:
    lifted = lift @ _c128(block) @ lift.conj().T
    if orth is not None:
        lifted = lifted + _c128(orth)
    return _c128(lifted)


def _lift_reduced_edge_env_block(block: Array, lift: Array) -> Array:
    return _c128(block) @ lift.conj().T


def _lift_reduced_blocks(
    edge_dim: int,
    reduced: ReducedWeakHSubBlocks,
    *,
    include_orthogonal_support: bool = True,
) -> LocalCoordinateLiftedWeakHSubBlocks:
    lift, env_labels = _local_env_lift(edge_dim)
    if include_orthogonal_support:
        m_orth, gamma_orth, k_orth = _orthogonal_complement_penalty(edge_dim)
    else:
        env_dim = 5 + edge_dim
        z = np.zeros((env_dim, env_dim), dtype=np.complex128)
        m_orth = z.copy()
        gamma_orth = z.copy()
        k_orth = z.copy()
    coord_labels = tuple(f"x_{i}" for i in range(edge_dim)) + env_labels
    edge_indices = tuple(range(edge_dim))
    env_indices = tuple(range(edge_dim, edge_dim + len(env_labels)))
    zeros_orth = np.zeros_like(m_orth)
    return LocalCoordinateLiftedWeakHSubBlocks(
        coordinate_labels=coord_labels,
        edge_indices=edge_indices,
        env_indices=env_indices,
        M_E=_c128(reduced.M_E),
        M_Q=_lift_reduced_env_block(reduced.M_Q, lift, m_orth),
        Gamma_E=_c128(reduced.Gamma_E),
        Gamma_Q=_lift_reduced_env_block(reduced.Gamma_Q, lift, gamma_orth),
        B_E=_c128(reduced.B_E),
        B_Q=_lift_reduced_env_block(reduced.B_Q, lift, zeros_orth),
        K_EE=_c128(reduced.K_EE),
        K_QQ=_lift_reduced_env_block(reduced.K_QQ, lift, k_orth),
        K_EQ=_lift_reduced_edge_env_block(reduced.K_EQ, lift),
    )


def build_local_coordinate_lifted_hsub_blocks(**kwargs: object) -> LocalCoordinateLiftedWeakHSubBlocks:
    weights = np.asarray(kwargs["weights"], dtype=float)
    reduced = build_reduced_uploaded_hsub_blocks(**kwargs)
    return _lift_reduced_blocks(int(weights.size), reduced, include_orthogonal_support=True)


def build_local_coordinate_lifted_hsub_block_differentials(**kwargs: object) -> LocalCoordinateLiftedWeakHSubBlocks:
    weights = np.asarray(kwargs["weights"], dtype=float)
    reduced = build_reduced_uploaded_hsub_block_differentials(**kwargs)
    return _lift_reduced_blocks(int(weights.size), reduced, include_orthogonal_support=False)


__all__ = [
    "LocalCoordinateLiftedWeakHSubBlocks",
    "build_local_coordinate_lifted_hsub_blocks",
    "build_local_coordinate_lifted_hsub_block_differentials",
]
