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


def _zeros(n: int) -> Array:
    return np.zeros((n, n), dtype=np.complex128)


@dataclass(frozen=True)
class DirectSymbolicFullGraphSpec:
    edge_dim: int
    full_dim: int
    coordinate_labels_full: tuple[str, ...]
    x_index_slices: tuple[slice, ...]
    q_indices: tuple[int, ...]
    b_indices: tuple[int, ...]
    phi_indices: tuple[int, ...]
    tau_indices: tuple[int, ...]
    kappa_indices: tuple[int, ...]
    y_index_slices: tuple[slice, ...]
    secondary_b_indices: tuple[int, ...]
    relay_pair_slices: tuple[slice, ...]
    route_pairs: tuple[tuple[int, int], ...]


@dataclass(frozen=True)
class DirectSymbolicFullGraphWeakHSubBlocks:
    full_graph_spec: DirectSymbolicFullGraphSpec
    coordinate_labels_full: tuple[str, ...]
    local_coordinate_labels: tuple[str, ...]
    M_full: Array
    Gamma_full: Array
    B_full: Array
    K_full: Array
    M_E: Array
    M_Q: Array
    Gamma_E: Array
    Gamma_Q: Array
    B_E: Array
    B_Q: Array
    K_EE: Array
    K_QQ: Array
    K_EQ: Array


def _route_edge_profile() -> Array:
    prof = np.asarray([0.48, 0.34, 0.24, 0.16, 0.16, 0.24, 0.34, 0.48], dtype=float)
    prof /= np.linalg.norm(prof)
    return _c128(prof)


def _relay_profile() -> Array:
    prof = np.asarray([0.58, 0.42, 0.42, 0.58], dtype=float)
    prof /= np.linalg.norm(prof)
    return _c128(prof)


def _route_neighbor_pairs(edge_dim: int) -> tuple[tuple[int, int], ...]:
    return tuple((i, i + 1) for i in range(max(edge_dim - 1, 0)))


def _build_full_graph_spec(edge_dim: int) -> DirectSymbolicFullGraphSpec:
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

    secondary_b_indices: list[int] = []
    for i in range(edge_dim):
        secondary_b_indices.append(len(labels))
        labels.append(f"b_{i}_2")

    route_pairs = _route_neighbor_pairs(edge_dim)
    relay_pair_slices: list[slice] = []
    for i, j in route_pairs:
        start = len(labels)
        for m in range(1, 5):
            for n in range(1, 5):
                labels.append(f"y_{i}_{j}_{m}{n}")
        relay_pair_slices.append(slice(start, start + 16))

    return DirectSymbolicFullGraphSpec(
        edge_dim=edge_dim,
        full_dim=len(labels),
        coordinate_labels_full=tuple(labels),
        x_index_slices=tuple(x_slices),
        q_indices=tuple(q_idx),
        b_indices=tuple(b_idx),
        phi_indices=tuple(phi_idx),
        tau_indices=tuple(tau_idx),
        kappa_indices=tuple(kappa_idx),
        y_index_slices=tuple(y_slices),
        secondary_b_indices=tuple(secondary_b_indices),
        relay_pair_slices=tuple(relay_pair_slices),
        route_pairs=route_pairs,
    )


def _local_total_matrices(local: LocalCoordinateLiftedWeakHSubBlocks) -> tuple[Array, Array, Array, Array]:
    edge_dim = len(local.edge_indices)
    env_dim = len(local.env_indices)
    n = edge_dim + env_dim
    edge = slice(0, edge_dim)
    env = slice(edge_dim, n)
    M = _zeros(n)
    Gamma = _zeros(n)
    B = _zeros(n)
    K = _zeros(n)
    M[edge, edge] = _c128(local.M_E)
    M[env, env] = _c128(local.M_Q)
    Gamma[edge, edge] = _c128(local.Gamma_E)
    Gamma[env, env] = _c128(local.Gamma_Q)
    B[edge, edge] = _c128(local.B_E)
    B[env, env] = _c128(local.B_Q)
    K[edge, edge] = _c128(local.K_EE)
    K[env, env] = _c128(local.K_QQ)
    K[edge, env] = _c128(local.K_EQ)
    K[env, edge] = _c128(local.K_EQ).conj().T
    return _c128(M), _c128(Gamma), _c128(B), _c128(K)


def _full_lift(spec: DirectSymbolicFullGraphSpec) -> Array:
    edge_dim = spec.edge_dim
    local_dim = edge_dim + 5 + edge_dim
    lift = np.zeros((spec.full_dim, local_dim), dtype=np.complex128)
    p_edge = _route_edge_profile()
    p_relay = _relay_profile()
    avg = _c128(np.ones(edge_dim, dtype=float) / np.sqrt(max(edge_dim, 1)))

    col = 0
    for i in range(edge_dim):
        lift[spec.x_index_slices[i], col] = p_edge
        col += 1

    for idxs in (spec.q_indices, spec.b_indices, spec.phi_indices, spec.tau_indices, spec.kappa_indices):
        for i in range(edge_dim):
            lift[idxs[i], col] = avg[i]
        col += 1

    for i in range(edge_dim):
        lift[spec.y_index_slices[i], col] = p_relay
        col += 1

    return _c128(lift)


def _orthogonal_penalty(lift: Array, scale: float) -> Array:
    eye = np.eye(lift.shape[0], dtype=np.complex128)
    proj = _c128(lift) @ _c128(lift).conj().T
    return _c128(scale * (eye - proj))


def _embed_from_local(local_block: Array, lift: Array, orth_scale: float | None = None) -> Array:
    out = _c128(lift) @ _c128(local_block) @ _c128(lift).conj().T
    if orth_scale is not None:
        out = out + _orthogonal_penalty(lift, orth_scale)
    return _c128(out)


def _extra_symbolic_terms(
    spec: DirectSymbolicFullGraphSpec,
    *,
    weights: Array,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    geom_scale: float,
    aux_scale: float,
    sheet_scale: float,
    channel_type: str,
) -> tuple[Array, Array, Array, Array]:
    n = spec.full_dim
    K = _zeros(n)
    M = _zeros(n)
    Gamma = _zeros(n)
    B = _zeros(n)

    weights = np.asarray(weights, dtype=float)
    delays = np.asarray(delays, dtype=float)
    locks = np.asarray(locks, dtype=float)
    gates = np.asarray(gates, dtype=float)
    holos = np.asarray(holos, dtype=float)
    lock_def = np.clip(1.0 - locks, 0.0, None)
    delay2 = delays**2
    gate2 = gates**2
    holo2 = holos**2
    mean_delay2 = float(np.mean(delay2))
    mean_lock = float(np.mean(lock_def))
    mean_gate2 = float(np.mean(gate2))
    mean_holo2 = float(np.mean(holo2))

    for i, idx_b2 in enumerate(spec.secondary_b_indices):
        idx_q = spec.q_indices[i]
        idx_b = spec.b_indices[i]
        idx_phi = spec.phi_indices[i]
        idx_tau = spec.tau_indices[i]
        k_diag = 1.10 + 0.18 * aux_scale + 0.08 * mean_delay2 + 0.05 * mean_lock
        K[idx_b2, idx_b2] += k_diag
        qb = -(0.10 + 0.04 * aux_scale + 0.02 * abs(delays[i]))
        bb = -(0.16 + 0.06 * aux_scale + 0.03 * lock_def[i])
        pb = -(0.04 + 0.02 * mean_gate2)
        tb = -(0.03 + 0.02 * mean_lock)
        for left, val in ((idx_q, qb), (idx_b, bb), (idx_phi, pb), (idx_tau, tb)):
            K[left, idx_b2] += val
            K[idx_b2, left] += val
        M[idx_b2, idx_b2] += 1.05 + 0.07 * aux_scale + 0.04 * mean_delay2
        g_scale = 0.038 + 0.012 * aux_scale + 0.006 * mean_lock
        if str(channel_type) == "disappearance":
            g_scale *= 1.0 + 0.25 * geom_scale
        Gamma[idx_b2, idx_b2] += g_scale
        B[idx_b2, idx_b2] += 0.008 + 0.003 * aux_scale + 0.002 * mean_holo2

    for pair_idx, sl in enumerate(spec.relay_pair_slices):
        i, j = spec.route_pairs[pair_idx]
        idx = np.arange(sl.start, sl.stop, dtype=int)
        coh = np.sqrt(max(weights[i] * weights[j], 0.0))
        lock_avg = 0.5 * (locks[i] + locks[j])
        delay_avg = 0.5 * (abs(delays[i]) + abs(delays[j]))
        gate_avg = 0.5 * (abs(gates[i]) + abs(gates[j]))
        holo_avg = 0.5 * (abs(holos[i]) + abs(holos[j]))
        diag = 0.62 + 0.12 * geom_scale * coh + 0.08 * sheet_scale + 0.05 * (1.0 - lock_avg + delay_avg)
        for a in idx:
            K[a, a] += diag
        for a in range(16):
            for b in range(a + 1, 16):
                weight = -(0.010 + 0.008 * coh + 0.004 * gate_avg + 0.003 * holo_avg)
                if (a // 4) == (b // 4):
                    weight *= 1.35
                K[idx[a], idx[b]] += weight
                K[idx[b], idx[a]] += weight
        M[np.ix_(idx, idx)] += (0.78 + 0.05 * sheet_scale) * np.eye(16, dtype=np.complex128)
        Gamma[np.ix_(idx, idx)] += (0.022 + 0.008 * sheet_scale + 0.004 * delay_avg) * np.eye(16, dtype=np.complex128)
        phase_bias = 0.0025 + 0.002 * holo_avg + 0.001 * gate_avg
        B[np.ix_(idx, idx)] += phase_bias * np.eye(16, dtype=np.complex128)

    return _c128(K), _c128(M), _c128(Gamma), _c128(B)


def _signed_abs_derivative(values: Array, d_values: Array) -> Array:
    values = np.asarray(values, dtype=float)
    d_values = np.asarray(d_values, dtype=float)
    out = np.zeros_like(values, dtype=float)
    mask = np.abs(values) > 1.0e-12
    out[mask] = np.sign(values[mask]) * d_values[mask]
    return out


def _extra_symbolic_terms_differential(
    spec: DirectSymbolicFullGraphSpec,
    *,
    weights: Array,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    d_delays: Array,
    d_locks: Array,
    d_gates: Array,
    d_holos: Array,
    geom_scale: float,
    channel_type: str,
) -> tuple[Array, Array, Array, Array]:
    n = spec.full_dim
    K = _zeros(n)
    M = _zeros(n)
    Gamma = _zeros(n)
    B = _zeros(n)

    weights = np.asarray(weights, dtype=float)
    delays = np.asarray(delays, dtype=float)
    locks = np.asarray(locks, dtype=float)
    gates = np.asarray(gates, dtype=float)
    holos = np.asarray(holos, dtype=float)
    d_delays = np.asarray(d_delays, dtype=float)
    d_locks = np.asarray(d_locks, dtype=float)
    d_gates = np.asarray(d_gates, dtype=float)
    d_holos = np.asarray(d_holos, dtype=float)
    d_lock_def = np.where(locks < 1.0, -d_locks, 0.0)
    d_abs_delays = _signed_abs_derivative(delays, d_delays)
    d_abs_gates = _signed_abs_derivative(gates, d_gates)
    d_abs_holos = _signed_abs_derivative(holos, d_holos)
    mean_d_delay2 = float(np.mean(2.0 * delays * d_delays))
    mean_d_lock = float(np.mean(d_lock_def))
    mean_d_gate2 = float(np.mean(2.0 * gates * d_gates))
    mean_d_holo2 = float(np.mean(2.0 * holos * d_holos))

    for i, idx_b2 in enumerate(spec.secondary_b_indices):
        idx_q = spec.q_indices[i]
        idx_b = spec.b_indices[i]
        idx_phi = spec.phi_indices[i]
        idx_tau = spec.tau_indices[i]
        K[idx_b2, idx_b2] += 0.08 * mean_d_delay2 + 0.05 * mean_d_lock
        qb = -(0.02 * d_abs_delays[i])
        bb = -(0.03 * d_lock_def[i])
        pb = -(0.02 * mean_d_gate2)
        tb = -(0.02 * mean_d_lock)
        for left, val in ((idx_q, qb), (idx_b, bb), (idx_phi, pb), (idx_tau, tb)):
            K[left, idx_b2] += val
            K[idx_b2, left] += val
        M[idx_b2, idx_b2] += 0.04 * mean_d_delay2
        g_scale = 0.006 * mean_d_lock
        if str(channel_type) == "disappearance":
            g_scale *= 1.0 + 0.25 * geom_scale
        Gamma[idx_b2, idx_b2] += g_scale
        B[idx_b2, idx_b2] += 0.002 * mean_d_holo2

    for pair_idx, sl in enumerate(spec.relay_pair_slices):
        i, j = spec.route_pairs[pair_idx]
        idx = np.arange(sl.start, sl.stop, dtype=int)
        delay_avg = 0.5 * (d_abs_delays[i] + d_abs_delays[j])
        lock_avg = -0.5 * (d_locks[i] + d_locks[j])
        gate_avg = 0.5 * (d_abs_gates[i] + d_abs_gates[j])
        holo_avg = 0.5 * (d_abs_holos[i] + d_abs_holos[j])
        diag = 0.05 * (delay_avg + lock_avg)
        for a in idx:
            K[a, a] += diag
        for a in range(16):
            for b in range(a + 1, 16):
                weight = -(0.004 * gate_avg + 0.003 * holo_avg)
                if (a // 4) == (b // 4):
                    weight *= 1.35
                K[idx[a], idx[b]] += weight
                K[idx[b], idx[a]] += weight
        Gamma[np.ix_(idx, idx)] += (0.004 * delay_avg) * np.eye(16, dtype=np.complex128)
        phase_bias = 0.002 * holo_avg + 0.001 * gate_avg
        B[np.ix_(idx, idx)] += phase_bias * np.eye(16, dtype=np.complex128)

    return _c128(K), _c128(M), _c128(Gamma), _c128(B)


def _project_back(full: Array, lift: Array, n_edge: int) -> tuple[Array, Array, Array]:
    red = _c128(lift).conj().T @ _c128(full) @ _c128(lift)
    return _c128(red[:n_edge, :n_edge]), _c128(red[n_edge:, n_edge:]), _c128(red[:n_edge, n_edge:])


def _build_direct_symbolic(
    local: LocalCoordinateLiftedWeakHSubBlocks,
    *,
    weights: Array,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    geom_scale: float,
    aux_scale: float,
    sheet_scale: float,
    channel_type: str,
    d_delays: Array | None = None,
    d_locks: Array | None = None,
    d_gates: Array | None = None,
    d_holos: Array | None = None,
) -> DirectSymbolicFullGraphWeakHSubBlocks:
    edge_dim = len(local.edge_indices)
    spec = _build_full_graph_spec(edge_dim)
    lift = _full_lift(spec)
    M_local, Gamma_local, B_local, K_local = _local_total_matrices(local)

    M_full = _embed_from_local(M_local, lift, 1.20)
    Gamma_full = _embed_from_local(Gamma_local, lift, 0.07)
    B_full = _embed_from_local(B_local, lift, None)
    K_full = _embed_from_local(K_local, lift, 3.40)

    if d_delays is None or d_locks is None or d_gates is None or d_holos is None:
        K_extra, M_extra, Gamma_extra, B_extra = _extra_symbolic_terms(
            spec,
            weights=weights,
            delays=delays,
            locks=locks,
            gates=gates,
            holos=holos,
            geom_scale=geom_scale,
            aux_scale=aux_scale,
            sheet_scale=sheet_scale,
            channel_type=channel_type,
        )
    else:
        K_extra, M_extra, Gamma_extra, B_extra = _extra_symbolic_terms_differential(
            spec,
            weights=weights,
            delays=delays,
            locks=locks,
            gates=gates,
            holos=holos,
            d_delays=d_delays,
            d_locks=d_locks,
            d_gates=d_gates,
            d_holos=d_holos,
            geom_scale=geom_scale,
            channel_type=channel_type,
        )

    M_full = _c128(M_full + M_extra)
    Gamma_full = _c128(Gamma_full + Gamma_extra)
    B_full = _c128(B_full + B_extra)
    K_full = _c128(K_full + K_extra)

    M_E, M_Q, _ = _project_back(M_full, lift, edge_dim)
    Gamma_E, Gamma_Q, _ = _project_back(Gamma_full, lift, edge_dim)
    B_E, B_Q, _ = _project_back(B_full, lift, edge_dim)
    K_EE, K_QQ, K_EQ = _project_back(K_full, lift, edge_dim)

    return DirectSymbolicFullGraphWeakHSubBlocks(
        full_graph_spec=spec,
        coordinate_labels_full=spec.coordinate_labels_full,
        local_coordinate_labels=local.coordinate_labels,
        M_full=M_full,
        Gamma_full=Gamma_full,
        B_full=B_full,
        K_full=K_full,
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


def build_direct_symbolic_full_graph_hsub_blocks(**kwargs: object) -> DirectSymbolicFullGraphWeakHSubBlocks:
    local = build_local_coordinate_lifted_hsub_blocks(**kwargs)
    return _build_direct_symbolic(
        local,
        weights=np.asarray(kwargs["weights"], dtype=float),
        delays=np.asarray(kwargs["delays"], dtype=float),
        locks=np.asarray(kwargs["locks"], dtype=float),
        gates=np.asarray(kwargs["gates"], dtype=float),
        holos=np.asarray(kwargs["holos"], dtype=float),
        geom_scale=float(kwargs["geom_scale"]),
        aux_scale=float(kwargs["aux_scale"]),
        sheet_scale=float(kwargs["sheet_scale"]),
        channel_type=str(kwargs["channel_type"]),
    )


def build_direct_symbolic_full_graph_hsub_block_differentials(**kwargs: object) -> DirectSymbolicFullGraphWeakHSubBlocks:
    local = build_local_coordinate_lifted_hsub_block_differentials(**kwargs)
    return _build_direct_symbolic(
        local,
        weights=np.asarray(kwargs["weights"], dtype=float),
        delays=np.asarray(kwargs["delays"], dtype=float),
        locks=np.asarray(kwargs["locks"], dtype=float),
        gates=np.asarray(kwargs["gates"], dtype=float),
        holos=np.asarray(kwargs["holos"], dtype=float),
        geom_scale=float(kwargs["geom_scale"]),
        aux_scale=float(kwargs["aux_scale"]),
        sheet_scale=float(kwargs["sheet_scale"]),
        channel_type=str(kwargs["channel_type"]),
        d_delays=np.asarray(kwargs["d_delays"], dtype=float),
        d_locks=np.asarray(kwargs["d_locks"], dtype=float),
        d_gates=np.asarray(kwargs["d_gates"], dtype=float),
        d_holos=np.asarray(kwargs["d_holos"], dtype=float),
    )


__all__ = [
    "DirectSymbolicFullGraphSpec",
    "DirectSymbolicFullGraphWeakHSubBlocks",
    "build_direct_symbolic_full_graph_hsub_blocks",
    "build_direct_symbolic_full_graph_hsub_block_differentials",
]
