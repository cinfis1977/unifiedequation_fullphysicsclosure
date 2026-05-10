from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

Array = np.ndarray


def _c128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _f64(a: Array) -> Array:
    return np.asarray(a, dtype=np.float64)


@dataclass(frozen=True)
class ReducedWeakHSubBlocks:
    M_E: Array
    M_Q: Array
    Gamma_E: Array
    Gamma_Q: Array
    B_E: Array
    B_Q: Array
    K_EE: Array
    K_QQ: Array
    K_EQ: Array


def build_reduced_uploaded_hsub_blocks(
    *,
    mu_w: float,
    channel_type: str,
    phase_amp: float,
    weights: Array,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    orient: Array,
    geom_scale: float,
    aux_scale: float,
    sheet_scale: float,
    width: float,
    k_common_scale: float,
) -> ReducedWeakHSubBlocks:
    weights = _f64(weights)
    delays = _f64(delays)
    locks = _f64(locks)
    gates = _f64(gates)
    holos = _f64(holos)
    orient = _f64(orient)

    edge_dim = int(weights.size)
    env_dim = 6

    lock_def = np.clip(1.0 - locks, 0.0, None)
    delay2 = delays**2
    gate2 = gates**2
    holo2 = holos**2

    # H_CT
    M_E = np.diag(1.0 + 0.10 * width + 0.08 * (1.0 - weights)).astype(np.complex128)

    # H_bubble + H_plane
    M_Q = np.diag(
        [
            1.18 + 0.08 * width + 0.08 * float(np.mean(delay2)),
            1.08 + 0.05 * float(np.mean(np.abs(gates))),
            1.24 + 0.06 * float(np.mean(lock_def)),
            1.30 + 0.05 * float(np.mean(lock_def**2 + delay2)),
            1.42 + 0.08 * width + 0.07 * float(np.mean(delay2 + gate2)) + 0.10 * sheet_scale,
            1.54 + 0.06 * width + 0.08 * float(np.mean(lock_def**2 + delay2)) + 0.12 * sheet_scale,
        ]
    ).astype(np.complex128)

    # H_mis + unresolved auxiliary damping
    gamma_e = mu_w * (0.12 + 0.18 * np.abs(delays) + 0.10 * lock_def + 0.06 * gate2)
    gamma_q = mu_w * np.array(
        [
            0.16 + 0.14 * float(np.mean(np.abs(delays))) + 0.03 * float(np.mean(np.abs(holos))),
            0.14 + 0.12 * float(np.mean(np.abs(gates))) + 0.02 * float(np.mean(np.abs(holos))),
            0.18 + 0.14 * float(np.mean(lock_def)),
            0.17 + 0.10 * float(np.mean(lock_def**2)) + 0.05 * float(np.mean(delay2)),
            0.20 + 0.08 * float(np.mean(np.abs(gates) + np.abs(holos))) + 0.03 * float(np.mean(lock_def)),
            0.22 + 0.09 * float(np.mean(lock_def + np.abs(delays))) + 0.03 * float(np.mean(np.abs(gates))),
        ],
        dtype=float,
    )
    if str(channel_type) == "disappearance":
        gamma_e *= 1.0 + 0.65 * geom_scale + 0.18 * aux_scale
        gamma_q *= 1.0 + 0.45 * geom_scale + 0.12 * aux_scale
    Gamma_E = np.diag(gamma_e).astype(np.complex128)
    Gamma_Q = np.diag(gamma_q).astype(np.complex128)

    # H_coup phase-odd sector
    B_E = np.zeros((edge_dim, edge_dim), dtype=np.complex128)
    for i in range(edge_dim):
        for j in range(i + 1, edge_dim):
            b_ij = mu_w * math.sqrt(max(weights[i] * weights[j], 0.0)) * (
                0.28 * 0.5 * (holos[i] - holos[j]) + 0.18 * 0.5 * (gates[i] - gates[j])
            )
            b_ij *= geom_scale
            B_E[i, j] = b_ij
            B_E[j, i] = -b_ij

    B_Q = np.zeros((env_dim, env_dim), dtype=np.complex128)
    b_q = mu_w * np.array(
        [
            aux_scale * (0.08 * float(np.mean(holos)) + 0.03 * float(np.mean(gates))),
            aux_scale * (0.07 * float(np.mean(gates)) + 0.02 * float(np.mean(holos))),
            aux_scale * (0.06 * float(np.mean(orient * holos))),
            aux_scale * (0.05 * float(np.mean(lock_def)) + 0.03 * float(np.mean(np.abs(delays)))),
            sheet_scale * (0.09 * float(np.mean(holos)) + 0.05 * float(np.mean(gates)) + 0.03 * float(np.mean(orient * holos))),
            sheet_scale * (0.07 * float(np.mean(lock_def)) + 0.05 * float(np.mean(np.abs(delays))) + 0.03 * float(np.mean(gates**2))),
        ],
        dtype=float,
    )
    b_q *= max(geom_scale + 0.20 * sheet_scale, 0.15 * aux_scale)
    B_Q[0, 1] = b_q[0]
    B_Q[1, 0] = -b_q[0]
    B_Q[0, 2] = b_q[1]
    B_Q[2, 0] = -b_q[1]
    B_Q[1, 2] = b_q[2]
    B_Q[2, 1] = -b_q[2]
    B_Q[0, 3] = b_q[3]
    B_Q[3, 0] = -b_q[3]
    B_Q[1, 3] = 0.70 * b_q[3]
    B_Q[3, 1] = -0.70 * b_q[3]
    B_Q[2, 3] = 0.55 * b_q[3]
    B_Q[3, 2] = -0.55 * b_q[3]
    B_Q[0, 4] = 0.45 * b_q[4]
    B_Q[4, 0] = -0.45 * b_q[4]
    B_Q[1, 4] = 0.40 * b_q[4]
    B_Q[4, 1] = -0.40 * b_q[4]
    B_Q[2, 4] = 0.25 * b_q[4]
    B_Q[4, 2] = -0.25 * b_q[4]
    B_Q[0, 5] = 0.25 * b_q[5]
    B_Q[5, 0] = -0.25 * b_q[5]
    B_Q[2, 5] = 0.45 * b_q[5]
    B_Q[5, 2] = -0.45 * b_q[5]
    B_Q[3, 5] = 0.35 * b_q[5]
    B_Q[5, 3] = -0.35 * b_q[5]
    B_Q[4, 5] = 0.35 * (b_q[4] + b_q[5])
    B_Q[5, 4] = -0.35 * (b_q[4] + b_q[5])

    # H_CT + H_mis
    k_edge0 = mu_w * (0.85 + 0.25 * max(float(phase_amp), 0.0))
    K_EE = np.zeros((edge_dim, edge_dim), dtype=np.complex128)
    for i in range(edge_dim):
        K_EE[i, i] = k_edge0 * (
            1.0 + 0.55 * lock_def[i] + 0.32 * delay2[i] + 0.18 * gate2[i] + 0.10 * holo2[i]
        )
    for i in range(edge_dim):
        for j in range(i + 1, edge_dim):
            coh = mu_w * (0.10 + 0.16 * math.sqrt(max(locks[i] * locks[j], 0.0)))
            coh *= math.sqrt(max(weights[i] * weights[j], 0.0))
            coh *= math.cos(0.5 * (gates[i] - gates[j]))
            coh *= geom_scale
            K_EE[i, j] = -coh
            K_EE[j, i] = -coh

    # H_bubble + H_plane + H_RT + H_mis
    K_QQ = np.diag(
        [
            mu_w * (1.08 + 0.24 * float(np.mean(delay2)) + 0.18 * aux_scale),
            mu_w * (0.94 + 0.28 * float(np.mean(gate2)) + 0.16 * aux_scale),
            mu_w * (1.18 + 0.26 * float(np.mean(lock_def**2)) + 0.14 * aux_scale),
            mu_w * (1.22 + 0.20 * float(np.mean(lock_def**2 + delay2)) + 0.20 * aux_scale),
            mu_w * (1.04 + 0.22 * float(np.mean(gate2 + holo2)) + 0.26 * sheet_scale),
            mu_w * (1.16 + 0.22 * float(np.mean(lock_def**2 + delay2)) + 0.24 * sheet_scale),
        ]
    ).astype(np.complex128)
    C_bphi = mu_w * aux_scale * (0.10 + 0.08 * float(np.mean(np.abs(delays) * (1.0 + np.abs(gates)))))
    C_btau = mu_w * aux_scale * (0.09 + 0.10 * float(np.mean(lock_def * (1.0 + np.abs(delays)))))
    C_bkappa = mu_w * aux_scale * (0.08 + 0.09 * float(np.mean(lock_def**2 + delay2)))
    C_phitau = mu_w * aux_scale * (0.07 + 0.08 * float(np.mean(np.abs(gates) * (1.0 + lock_def))))
    C_phikappa = mu_w * aux_scale * (0.06 + 0.07 * float(np.mean(gate2 + np.abs(delays))))
    C_taukappa = mu_w * aux_scale * (0.07 + 0.08 * float(np.mean(lock_def**2 + np.abs(delays))))
    C_bsheet = mu_w * sheet_scale * (0.12 + 0.10 * float(np.mean(np.abs(delays) + gate2)))
    C_phisheet = mu_w * sheet_scale * (0.11 + 0.10 * float(np.mean(np.abs(gates) + np.abs(holos))))
    C_tausheet = mu_w * sheet_scale * (0.10 + 0.11 * float(np.mean(lock_def * (1.0 + np.abs(gates)))))
    C_ksheet = mu_w * sheet_scale * (0.10 + 0.09 * float(np.mean(lock_def**2 + delay2)))
    C_bmemory = mu_w * sheet_scale * (0.09 + 0.11 * float(np.mean(np.abs(delays) + lock_def)))
    C_phimemory = mu_w * sheet_scale * (0.08 + 0.09 * float(np.mean(gate2 + np.abs(holos))))
    C_taumemory = mu_w * sheet_scale * (0.11 + 0.10 * float(np.mean(lock_def**2 + np.abs(gates))))
    C_kmemory = mu_w * sheet_scale * (0.10 + 0.10 * float(np.mean(lock_def**2 + delay2)))
    C_sheetmemory = mu_w * sheet_scale * (0.09 + 0.10 * float(np.mean(lock_def**2 + gate2 + delay2)))
    K_QQ[0, 1] = K_QQ[1, 0] = C_bphi
    K_QQ[0, 2] = K_QQ[2, 0] = C_btau
    K_QQ[0, 3] = K_QQ[3, 0] = C_bkappa
    K_QQ[1, 2] = K_QQ[2, 1] = C_phitau
    K_QQ[1, 3] = K_QQ[3, 1] = C_phikappa
    K_QQ[2, 3] = K_QQ[3, 2] = C_taukappa
    K_QQ[0, 4] = K_QQ[4, 0] = C_bsheet
    K_QQ[1, 4] = K_QQ[4, 1] = C_phisheet
    K_QQ[2, 4] = K_QQ[4, 2] = C_tausheet
    K_QQ[3, 4] = K_QQ[4, 3] = C_ksheet
    K_QQ[0, 5] = K_QQ[5, 0] = C_bmemory
    K_QQ[1, 5] = K_QQ[5, 1] = C_phimemory
    K_QQ[2, 5] = K_QQ[5, 2] = C_taumemory
    K_QQ[3, 5] = K_QQ[5, 3] = C_kmemory
    K_QQ[4, 5] = K_QQ[5, 4] = C_sheetmemory

    # H_coup
    K_EQ = np.zeros((edge_dim, env_dim), dtype=np.complex128)
    for i in range(edge_dim):
        K_EQ[i, 0] = geom_scale * mu_w * (0.18 + 0.08 * weights[i]) * (1.0 + 0.45 * abs(delays[i]))
        K_EQ[i, 1] = geom_scale * mu_w * (0.13 + 0.06 * weights[i]) * (1.0 + 0.35 * abs(gates[i]))
        K_EQ[i, 2] = geom_scale * mu_w * (0.16 + 0.07 * weights[i]) * (1.0 + 0.55 * lock_def[i])
        K_EQ[i, 3] = aux_scale * mu_w * (0.12 + 0.05 * weights[i]) * (1.0 + 0.40 * lock_def[i] + 0.25 * abs(delays[i]))
        K_EQ[i, 4] = 0.28 * sheet_scale * mu_w * (0.11 + 0.04 * weights[i]) * (
            1.0 + 0.25 * abs(gates[i]) + 0.18 * abs(holos[i])
        )
        K_EQ[i, 5] = 0.24 * sheet_scale * mu_w * (0.10 + 0.04 * weights[i]) * (
            1.0 + 0.35 * lock_def[i] + 0.16 * abs(delays[i]) + 0.08 * gate2[i]
        )

    K_EE *= k_common_scale
    K_QQ *= k_common_scale
    K_EQ *= k_common_scale

    return ReducedWeakHSubBlocks(
        M_E=_c128(M_E),
        M_Q=_c128(M_Q),
        Gamma_E=_c128(Gamma_E),
        Gamma_Q=_c128(Gamma_Q),
        B_E=_c128(B_E),
        B_Q=_c128(B_Q),
        K_EE=_c128(K_EE),
        K_QQ=_c128(K_QQ),
        K_EQ=_c128(K_EQ),
    )


def build_reduced_uploaded_hsub_block_differentials(
    *,
    mu_w: float,
    channel_type: str,
    phase_amp: float,
    weights: Array,
    delays: Array,
    locks: Array,
    gates: Array,
    holos: Array,
    orient: Array,
    d_delays: Array,
    d_locks: Array,
    d_gates: Array,
    d_holos: Array,
    geom_scale: float,
    aux_scale: float,
    sheet_scale: float,
    width: float,
    k_common_scale: float,
) -> ReducedWeakHSubBlocks:
    weights = _f64(weights)
    delays = _f64(delays)
    locks = _f64(locks)
    gates = _f64(gates)
    holos = _f64(holos)
    orient = _f64(orient)
    d_delays = _f64(d_delays)
    d_locks = _f64(d_locks)
    d_gates = _f64(d_gates)
    d_holos = _f64(d_holos)

    edge_dim = int(weights.size)
    env_dim = 6

    lock_def = np.clip(1.0 - locks, 0.0, None)
    d_lock_def = np.where(locks < 1.0, -d_locks, 0.0)
    delay2 = delays**2
    d_delay2 = 2.0 * delays * d_delays
    gate2 = gates**2
    d_gate2 = 2.0 * gates * d_gates
    holo2 = holos**2
    d_holo2 = 2.0 * holos * d_holos
    abs_delays = np.abs(delays)
    d_abs_delays = np.where(np.abs(delays) > 1.0e-12, np.sign(delays) * d_delays, 0.0)
    abs_gates = np.abs(gates)
    d_abs_gates = np.where(np.abs(gates) > 1.0e-12, np.sign(gates) * d_gates, 0.0)
    abs_holos = np.abs(holos)
    d_abs_holos = np.where(np.abs(holos) > 1.0e-12, np.sign(holos) * d_holos, 0.0)
    mean = lambda arr: float(np.mean(_f64(arr)))

    dM_E = np.zeros((edge_dim, edge_dim), dtype=np.complex128)
    dM_Q = np.diag(
        [
            0.08 * mean(d_delay2),
            0.05 * mean(d_abs_gates),
            0.06 * mean(d_lock_def),
            0.05 * mean(2.0 * lock_def * d_lock_def + d_delay2),
            0.07 * mean(d_delay2 + d_gate2),
            0.08 * mean(2.0 * lock_def * d_lock_def + d_delay2),
        ]
    ).astype(np.complex128)

    d_gamma_e = mu_w * (0.18 * d_abs_delays + 0.10 * d_lock_def + 0.06 * d_gate2)
    d_gamma_q = mu_w * np.array(
        [
            0.14 * mean(d_abs_delays) + 0.03 * mean(d_abs_holos),
            0.12 * mean(d_abs_gates) + 0.02 * mean(d_abs_holos),
            0.14 * mean(d_lock_def),
            0.10 * mean(2.0 * lock_def * d_lock_def) + 0.05 * mean(d_delay2),
            0.08 * mean(d_abs_gates + d_abs_holos) + 0.03 * mean(d_lock_def),
            0.09 * mean(d_lock_def + d_abs_delays) + 0.03 * mean(d_abs_gates),
        ],
        dtype=float,
    )
    if str(channel_type) == "disappearance":
        d_gamma_e *= 1.0 + 0.65 * geom_scale + 0.18 * aux_scale
        d_gamma_q *= 1.0 + 0.45 * geom_scale + 0.12 * aux_scale
    dGamma_E = np.diag(d_gamma_e).astype(np.complex128)
    dGamma_Q = np.diag(d_gamma_q).astype(np.complex128)

    dB_E = np.zeros((edge_dim, edge_dim), dtype=np.complex128)
    for i in range(edge_dim):
        for j in range(i + 1, edge_dim):
            coeff = mu_w * math.sqrt(max(weights[i] * weights[j], 0.0)) * geom_scale
            db_ij = coeff * (
                0.14 * (d_holos[i] - d_holos[j])
                + 0.09 * (d_gates[i] - d_gates[j])
            )
            dB_E[i, j] = db_ij
            dB_E[j, i] = -db_ij

    bq_scale = max(geom_scale + 0.20 * sheet_scale, 0.15 * aux_scale)
    db_q = mu_w * np.array(
        [
            aux_scale * (0.08 * mean(d_holos) + 0.03 * mean(d_gates)),
            aux_scale * (0.07 * mean(d_gates) + 0.02 * mean(d_holos)),
            aux_scale * (0.06 * mean(orient * d_holos)),
            aux_scale * (0.05 * mean(d_lock_def) + 0.03 * mean(d_abs_delays)),
            sheet_scale * (0.09 * mean(d_holos) + 0.05 * mean(d_gates) + 0.03 * mean(orient * d_holos)),
            sheet_scale * (0.07 * mean(d_lock_def) + 0.05 * mean(d_abs_delays) + 0.03 * mean(d_gate2)),
        ],
        dtype=float,
    ) * bq_scale
    dB_Q = np.zeros((env_dim, env_dim), dtype=np.complex128)
    dB_Q[0, 1] = db_q[0]
    dB_Q[1, 0] = -db_q[0]
    dB_Q[0, 2] = db_q[1]
    dB_Q[2, 0] = -db_q[1]
    dB_Q[1, 2] = db_q[2]
    dB_Q[2, 1] = -db_q[2]
    dB_Q[0, 3] = db_q[3]
    dB_Q[3, 0] = -db_q[3]
    dB_Q[1, 3] = 0.70 * db_q[3]
    dB_Q[3, 1] = -0.70 * db_q[3]
    dB_Q[2, 3] = 0.55 * db_q[3]
    dB_Q[3, 2] = -0.55 * db_q[3]
    dB_Q[0, 4] = 0.45 * db_q[4]
    dB_Q[4, 0] = -0.45 * db_q[4]
    dB_Q[1, 4] = 0.40 * db_q[4]
    dB_Q[4, 1] = -0.40 * db_q[4]
    dB_Q[2, 4] = 0.25 * db_q[4]
    dB_Q[4, 2] = -0.25 * db_q[4]
    dB_Q[0, 5] = 0.25 * db_q[5]
    dB_Q[5, 0] = -0.25 * db_q[5]
    dB_Q[2, 5] = 0.45 * db_q[5]
    dB_Q[5, 2] = -0.45 * db_q[5]
    dB_Q[3, 5] = 0.35 * db_q[5]
    dB_Q[5, 3] = -0.35 * db_q[5]
    dB_Q[4, 5] = 0.35 * (db_q[4] + db_q[5])
    dB_Q[5, 4] = -0.35 * (db_q[4] + db_q[5])

    k_edge0 = mu_w * (0.85 + 0.25 * max(float(phase_amp), 0.0))
    dK_EE = np.zeros((edge_dim, edge_dim), dtype=np.complex128)
    np.fill_diagonal(dK_EE, k_edge0 * (0.55 * d_lock_def + 0.32 * d_delay2 + 0.18 * d_gate2 + 0.10 * d_holo2))
    for i in range(edge_dim):
        for j in range(i + 1, edge_dim):
            sqrt_w = math.sqrt(max(weights[i] * weights[j], 0.0))
            prod_lock = max(locks[i] * locks[j], 0.0)
            dprod_lock = d_locks[i] * locks[j] + locks[i] * d_locks[j]
            sqrt_prod = math.sqrt(prod_lock) if prod_lock > 1.0e-12 else 0.0
            dsqrt_prod = 0.5 * dprod_lock / math.sqrt(prod_lock) if prod_lock > 1.0e-12 else 0.0
            delta_gate = 0.5 * (gates[i] - gates[j])
            pref = mu_w * sqrt_w * geom_scale
            dcoh = pref * (
                0.16 * dsqrt_prod * math.cos(delta_gate)
                + (0.10 + 0.16 * sqrt_prod) * (-0.5 * math.sin(delta_gate) * (d_gates[i] - d_gates[j]))
            )
            dK_EE[i, j] = -dcoh
            dK_EE[j, i] = -dcoh

    dK_QQ = np.diag(
        [
            mu_w * (0.24 * mean(d_delay2)),
            mu_w * (0.28 * mean(d_gate2)),
            mu_w * (0.26 * mean(2.0 * lock_def * d_lock_def)),
            mu_w * (0.20 * mean(2.0 * lock_def * d_lock_def + d_delay2)),
            mu_w * (0.22 * mean(d_gate2 + d_holo2)),
            mu_w * (0.22 * mean(2.0 * lock_def * d_lock_def + d_delay2)),
        ]
    ).astype(np.complex128)
    dC_bphi = mu_w * aux_scale * 0.08 * mean(d_abs_delays * (1.0 + abs_gates) + abs_delays * d_abs_gates)
    dC_btau = mu_w * aux_scale * 0.10 * mean(d_lock_def * (1.0 + abs_delays) + lock_def * d_abs_delays)
    dC_bkappa = mu_w * aux_scale * 0.09 * mean(2.0 * lock_def * d_lock_def + d_delay2)
    dC_phitau = mu_w * aux_scale * 0.08 * mean(d_abs_gates * (1.0 + lock_def) + abs_gates * d_lock_def)
    dC_phikappa = mu_w * aux_scale * 0.07 * mean(d_gate2 + d_abs_delays)
    dC_taukappa = mu_w * aux_scale * 0.08 * mean(2.0 * lock_def * d_lock_def + d_abs_delays)
    dC_bsheet = mu_w * sheet_scale * 0.10 * mean(d_abs_delays + d_gate2)
    dC_phisheet = mu_w * sheet_scale * 0.10 * mean(d_abs_gates + d_abs_holos)
    dC_tausheet = mu_w * sheet_scale * 0.11 * mean(d_lock_def * (1.0 + abs_gates) + lock_def * d_abs_gates)
    dC_ksheet = mu_w * sheet_scale * 0.09 * mean(2.0 * lock_def * d_lock_def + d_delay2)
    dC_bmemory = mu_w * sheet_scale * 0.11 * mean(d_abs_delays + d_lock_def)
    dC_phimemory = mu_w * sheet_scale * 0.09 * mean(d_gate2 + d_abs_holos)
    dC_taumemory = mu_w * sheet_scale * 0.10 * mean(2.0 * lock_def * d_lock_def + d_abs_gates)
    dC_kmemory = mu_w * sheet_scale * 0.10 * mean(2.0 * lock_def * d_lock_def + d_delay2)
    dC_sheetmemory = mu_w * sheet_scale * 0.10 * mean(2.0 * lock_def * d_lock_def + d_gate2 + d_delay2)
    dK_QQ[0, 1] = dK_QQ[1, 0] = dC_bphi
    dK_QQ[0, 2] = dK_QQ[2, 0] = dC_btau
    dK_QQ[0, 3] = dK_QQ[3, 0] = dC_bkappa
    dK_QQ[1, 2] = dK_QQ[2, 1] = dC_phitau
    dK_QQ[1, 3] = dK_QQ[3, 1] = dC_phikappa
    dK_QQ[2, 3] = dK_QQ[3, 2] = dC_taukappa
    dK_QQ[0, 4] = dK_QQ[4, 0] = dC_bsheet
    dK_QQ[1, 4] = dK_QQ[4, 1] = dC_phisheet
    dK_QQ[2, 4] = dK_QQ[4, 2] = dC_tausheet
    dK_QQ[3, 4] = dK_QQ[4, 3] = dC_ksheet
    dK_QQ[0, 5] = dK_QQ[5, 0] = dC_bmemory
    dK_QQ[1, 5] = dK_QQ[5, 1] = dC_phimemory
    dK_QQ[2, 5] = dK_QQ[5, 2] = dC_taumemory
    dK_QQ[3, 5] = dK_QQ[5, 3] = dC_kmemory
    dK_QQ[4, 5] = dK_QQ[5, 4] = dC_sheetmemory

    dK_EQ = np.zeros((edge_dim, env_dim), dtype=np.complex128)
    for i in range(edge_dim):
        dK_EQ[i, 0] = geom_scale * mu_w * (0.18 + 0.08 * weights[i]) * (0.45 * d_abs_delays[i])
        dK_EQ[i, 1] = geom_scale * mu_w * (0.13 + 0.06 * weights[i]) * (0.35 * d_abs_gates[i])
        dK_EQ[i, 2] = geom_scale * mu_w * (0.16 + 0.07 * weights[i]) * (0.55 * d_lock_def[i])
        dK_EQ[i, 3] = aux_scale * mu_w * (0.12 + 0.05 * weights[i]) * (0.40 * d_lock_def[i] + 0.25 * d_abs_delays[i])
        dK_EQ[i, 4] = 0.28 * sheet_scale * mu_w * (0.11 + 0.04 * weights[i]) * (0.25 * d_abs_gates[i] + 0.18 * d_abs_holos[i])
        dK_EQ[i, 5] = 0.24 * sheet_scale * mu_w * (0.10 + 0.04 * weights[i]) * (
            0.35 * d_lock_def[i] + 0.16 * d_abs_delays[i] + 0.08 * d_gate2[i]
        )

    dK_EE *= k_common_scale
    dK_QQ *= k_common_scale
    dK_EQ *= k_common_scale

    return ReducedWeakHSubBlocks(
        M_E=_c128(dM_E),
        M_Q=_c128(dM_Q),
        Gamma_E=_c128(dGamma_E),
        Gamma_Q=_c128(dGamma_Q),
        B_E=_c128(dB_E),
        B_Q=_c128(dB_Q),
        K_EE=_c128(dK_EE),
        K_QQ=_c128(dK_QQ),
        K_EQ=_c128(dK_EQ),
    )


__all__ = [
    "ReducedWeakHSubBlocks",
    "build_reduced_uploaded_hsub_blocks",
    "build_reduced_uploaded_hsub_block_differentials",
]
