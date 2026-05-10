r"""STRONG exact transport engine v1.

This module starts the literal strong-side chain requested by the paper math:

    X_ij(k) -> J_ij(k) -> P_N -> rho_{k+1} -> P_s -> O_str/L_str/D_str proxy

It is intentionally introduced as a separate engine rather than as another patch
inside the compressed eikonal core. The goal is to make the paper objects exist
as explicit code-level objects so they can later replace the compressed path.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from integration_artifacts.mastereq.strong_c1_eikonal_amplitude import (
    EikonalC1Params,
    EikonalC1State,
    StrongExactBridgeSnapshot,
)


def _normalize_state(vec: np.ndarray) -> np.ndarray:
    v = np.asarray(vec, dtype=np.complex128)
    norm = float(np.linalg.norm(v))
    if norm <= 1.0e-18:
        out = np.zeros_like(v, dtype=np.complex128)
        out[0] = 1.0 + 0.0j
        return out
    return np.asarray(v / norm, dtype=np.complex128)


def _safe_projector(vec: np.ndarray) -> np.ndarray:
    v = _normalize_state(vec)
    return np.asarray(np.outer(v, np.conj(v)), dtype=np.complex128)


def _impact_envelope(b: np.ndarray, *, center: float, width: float) -> np.ndarray:
    """Return a locally normalized impact-parameter envelope."""

    bb = np.asarray(b, dtype=float)
    sigma = max(float(width), 1.0e-6)
    env = np.exp(-0.5 * ((bb - float(center)) / sigma) ** 2)
    norm = float(np.trapezoid(np.maximum(env, 0.0) * np.maximum(bb, 1.0e-6), bb))
    if norm <= 1.0e-18:
        out = np.zeros_like(bb, dtype=float)
        idx = int(np.argmin(np.abs(bb - float(center))))
        out[idx] = 1.0 / max(np.maximum(bb[idx], 1.0e-6), 1.0e-6)
        return out
    return np.asarray(env / norm, dtype=float)


def _hat_basis_profile(b: np.ndarray, idx: int) -> np.ndarray:
    """Piecewise-linear nodal basis on the retained impact grid."""

    bb = np.asarray(b, dtype=float)
    n = int(bb.size)
    if n == 0:
        return np.zeros(0, dtype=float)
    if n == 1:
        return np.ones_like(bb, dtype=float)

    i = max(0, min(int(idx), n - 1))
    phi = np.zeros_like(bb, dtype=float)
    xk = float(bb[i])
    phi[i] = 1.0

    if i > 0:
        xl = float(bb[i - 1])
        dl = max(xk - xl, 1.0e-12)
        for j in range(i - 1, i + 1):
            x = float(bb[j])
            phi[j] = max(min((x - xl) / dl, 1.0), 0.0)
    if i + 1 < n:
        xr = float(bb[i + 1])
        dr = max(xr - xk, 1.0e-12)
        for j in range(i, i + 2):
            x = float(bb[j])
            phi[j] = max(phi[j], max(min((xr - x) / dr, 1.0), 0.0))

    return np.asarray(phi, dtype=float)


@dataclass(frozen=True)
class StrongTransportProjectors:
    P_edge: np.ndarray
    P_bulk: np.ndarray


@dataclass(frozen=True)
class StrongLocalSubstrateState:
    node_index: int
    weight: float
    psi_i_face: np.ndarray
    psi_j_face: np.ndarray
    U_ij: np.ndarray
    ell_ij: float
    T_edge_ij: float
    T_bulk_ij: float
    mu_edge_ij: float
    mu_bulk_ij: float
    zeta_ij: float
    phi_ij: float
    lock_phase_ij: float


@dataclass(frozen=True)
class StrongLocalStep:
    node_index: int
    weight: float
    v_edge: float
    v_bulk: float
    delta_t: float
    lambda_lock: float
    psi_lock: float
    mismatch: float
    j_filter: float
    gamma: float
    omega: float
    response_factor: complex
    psi_edge: np.ndarray
    psi_bulk: np.ndarray
    psi_recv: np.ndarray
    J_ij: np.ndarray
    Xi_ij: np.ndarray


@dataclass(frozen=True)
class StrongTransportEpisode:
    local_states: list[StrongLocalSubstrateState]
    local_steps: list[StrongLocalStep]
    projectors: StrongTransportProjectors
    schedule_operator: np.ndarray
    rho_history: list[np.ndarray]
    coherence_matrix: np.ndarray
    P_s: np.ndarray
    dominant_mode: np.ndarray
    c1_complex: complex
    c1_abs: float
    delta_geo: float
    delta_t_eff: float
    gamma_eff: float
    omega_eff: float


@dataclass(frozen=True)
class StrongTransportOperatorSnapshot:
    gamma_str: float
    op_weight: float
    pop_edge: float
    pop_bulk: float
    coherence_abs: float
    projector_overlap: float


@dataclass(frozen=True)
class StrongTheoremLocalFieldSnapshot:
    b: np.ndarray
    A_local: np.ndarray
    chi_geo: np.ndarray
    rho_field: np.ndarray
    O_field: np.ndarray
    L_field: np.ndarray
    H_field: np.ndarray
    D_field: np.ndarray


@dataclass(frozen=True)
class StrongTransportBackgroundSnapshot:
    source_complex: np.ndarray
    damping_profile: np.ndarray
    lock_profile: np.ndarray


def strong_face_projectors_v1() -> StrongTransportProjectors:
    p_edge = np.diag([1.0, 1.0, 0.0, 0.0]).astype(np.complex128)
    p_bulk = np.diag([0.0, 0.0, 1.0, 1.0]).astype(np.complex128)
    return StrongTransportProjectors(P_edge=p_edge, P_bulk=p_bulk)


def _normalized_transport_kernel_v1(state: EikonalC1State, pars: EikonalC1Params) -> np.ndarray:
    b = np.asarray(state.b, dtype=float)
    micro = state._split_microphysics(pars, float(state.t))
    radius = state._R_of_t(pars, float(state.t))
    base = np.exp(-(b * b) / (2.0 * radius * radius))
    kernel = base * np.asarray(micro["psi_lock"], dtype=float) * np.maximum(np.asarray(micro["j_filter"], dtype=float), 1.0e-12)
    weights = np.asarray(np.maximum(kernel * np.maximum(b, 1.0e-6), 0.0), dtype=float)
    norm = float(np.sum(weights))
    if norm <= 1.0e-18:
        return np.asarray(np.full_like(weights, 1.0 / max(weights.size, 1)), dtype=float)
    return np.asarray(weights / norm, dtype=float)


def _local_face_transport_tensor(face_phase: float, bulk_phase: float, mix_theta: float, lock_phase: float) -> np.ndarray:
    c = math.cos(mix_theta)
    s = math.sin(mix_theta)
    ef = complex(math.cos(face_phase), math.sin(face_phase))
    eb = complex(math.cos(bulk_phase), math.sin(bulk_phase))
    el = complex(math.cos(lock_phase), math.sin(lock_phase))
    U = np.asarray(
        [
            [c, 0.0, -np.conj(eb) * s, 0.0],
            [0.0, c, 0.0, -np.conj(el) * s],
            [ef * s, 0.0, c, 0.0],
            [0.0, eb * s, 0.0, c],
        ],
        dtype=np.complex128,
    )
    return np.asarray(U, dtype=np.complex128)


def build_local_substrate_states_from_state(
    state: EikonalC1State,
    pars: EikonalC1Params,
    *,
    max_nodes: int = 24,
) -> list[StrongLocalSubstrateState]:
    """Lift the current strong profile into explicit local X_ij(k) states."""

    b = np.asarray(state.b, dtype=float)
    chi = np.asarray(state.chi_R, dtype=float) + 1j * np.asarray(state.chi_I, dtype=float)
    micro = state._split_microphysics(pars, float(state.t))
    weights = _normalized_transport_kernel_v1(state, pars)
    order = np.argsort(weights)[::-1]
    keep = np.sort(order[: max(2, min(int(max_nodes), int(order.size)))])
    kept_weights = np.asarray(weights[keep], dtype=float)
    kept_norm = float(np.sum(kept_weights))
    if kept_norm <= 1.0e-18:
        kept_weights = np.asarray(np.full_like(kept_weights, 1.0 / max(kept_weights.size, 1)), dtype=float)
    else:
        # The exact-transport engine runs only the retained schedule slice, so its
        # local weights must be renormalized on that retained support.
        kept_weights = np.asarray(kept_weights / kept_norm, dtype=float)

    u = max(float(state.t) - float(pars.t0), 0.0)
    b_max = max(float(pars.b_max), 1.0e-6)
    geo_phase = state._geo_phase_at(pars, float(state.t))

    local_states: list[StrongLocalSubstrateState] = []
    for local_idx, idx in enumerate(keep):
        w = float(kept_weights[local_idx])
        bi = float(b[idx])
        frac = bi / b_max
        phase_drive = float(np.asarray(micro["phase_drive"], dtype=float)[idx])
        psi_lock = float(np.asarray(micro["psi_lock"], dtype=float)[idx])
        j_filter = float(np.asarray(micro["j_filter"], dtype=float)[idx])
        delta_t = float(np.asarray(micro["delta_t_eff"], dtype=float)[idx])
        gamma_eff = float(np.asarray(micro["gamma_eff"], dtype=float)[idx])
        omega_eff = float(np.asarray(micro["omega_eff"], dtype=float)[idx])
        response_mag = float(np.asarray(micro["response_mag"], dtype=float)[idx])

        mu_edge = 1.0 + 0.08 * frac * frac
        zeta = max(0.0, float(pars.zeta0) + float(pars.zeta_slope) * u + 0.15 * (1.0 - psi_lock))
        mu_bulk = 1.0 + 0.12 * frac * frac + zeta
        v_edge = max(1.0e-6, float(pars.v_edge0) * (1.0 + float(pars.v_edge_slope) * u) / (1.0 + 0.15 * frac * frac))
        v_bulk = max(1.0e-6, (float(pars.ell0) * (1.0 + 0.0 * u)) / max(delta_t + 1.0 / v_edge, 1.0e-6))
        T_edge = mu_edge * v_edge * v_edge
        T_bulk = mu_bulk * (v_bulk * math.exp(zeta)) ** 2

        lock_phase = geo_phase + 0.25 * phase_drive
        face_phase = float(np.angle(chi[idx] + (1.0 + 0.0j)))
        bulk_phase = face_phase + phase_drive + 0.5 * (1.0 - psi_lock)
        mix_theta = min(0.48, 0.20 + 0.25 * (1.0 - psi_lock) + 0.10 * (1.0 - j_filter))

        psi_i_face = _normalize_state(
            np.asarray(
                [
                    1.0 + 0.0j,
                    complex(math.cos(face_phase), math.sin(face_phase)),
                    response_mag + 0.0j,
                    response_mag * complex(math.cos(0.5 * bulk_phase), math.sin(0.5 * bulk_phase)),
                ],
                dtype=np.complex128,
            )
        )
        U_ij = _local_face_transport_tensor(face_phase, bulk_phase, mix_theta, lock_phase)
        psi_j_face = _normalize_state(U_ij @ psi_i_face)

        local_states.append(
            StrongLocalSubstrateState(
                node_index=int(idx),
                weight=w,
                psi_i_face=psi_i_face,
                psi_j_face=psi_j_face,
                U_ij=U_ij,
                ell_ij=max(float(delta_t * v_edge * v_bulk / max(v_edge - v_bulk, 1.0e-6)), 1.0e-6),
                T_edge_ij=float(T_edge),
                T_bulk_ij=float(T_bulk),
                mu_edge_ij=float(mu_edge),
                mu_bulk_ij=float(mu_bulk),
                zeta_ij=float(zeta),
                phi_ij=float(omega_eff * delta_t + phase_drive),
                lock_phase_ij=float(lock_phase),
            )
        )

    return local_states


def local_step_from_state(
    x_ij: StrongLocalSubstrateState,
    projectors: StrongTransportProjectors,
    *,
    lambda_lock: float,
    kappa_junc: float,
    omega_split0: float,
    omega_phi: float,
    omega_T: float,
) -> StrongLocalStep:
    """Build the literal local strong update object J_ij and its observables."""

    v_edge = math.sqrt(max(x_ij.T_edge_ij / max(x_ij.mu_edge_ij, 1.0e-12), 1.0e-12))
    v_bulk = math.sqrt(max(x_ij.T_bulk_ij / max(x_ij.mu_bulk_ij, 1.0e-12), 1.0e-12)) * math.exp(-x_ij.zeta_ij)
    delta_t = max(x_ij.ell_ij * (1.0 / max(v_bulk, 1.0e-12) - 1.0 / max(v_edge, 1.0e-12)), 0.0)

    bulk_phase = float(np.angle(np.mean(x_ij.psi_j_face[2:])))
    lock_phase = float(x_ij.lock_phase_ij)
    lambda_local = 1.0 - math.cos(bulk_phase - lock_phase)
    psi_lock = math.exp(-lambda_local / max(lambda_lock, 1.0e-12))

    transfer_diag = np.abs(np.diag(x_ij.U_ij))
    mismatch = float(np.mean((1.0 - np.clip(transfer_diag, 0.0, 1.0)) ** 2))
    j_filter = math.exp(-kappa_junc * mismatch)

    psi_edge = np.asarray(projectors.P_edge @ x_ij.U_ij @ x_ij.psi_i_face, dtype=np.complex128)
    psi_bulk = np.asarray(projectors.P_bulk @ x_ij.U_ij @ x_ij.psi_i_face, dtype=np.complex128)

    gamma = max(x_ij.mu_bulk_ij * (0.45 + 0.55 * x_ij.zeta_ij) * v_bulk, 0.0)
    tension_ratio = (x_ij.T_edge_ij - x_ij.T_bulk_ij) / max(x_ij.T_edge_ij + x_ij.T_bulk_ij, 1.0e-12)
    omega = omega_split0 + omega_phi * math.sin(x_ij.phi_ij) + omega_T * tension_ratio
    response_factor = math.exp(-gamma * delta_t) * complex(math.cos(omega * delta_t), math.sin(omega * delta_t))

    psi_recv = np.asarray(
        j_filter * (psi_edge + response_factor * complex(math.cos(x_ij.phi_ij), math.sin(x_ij.phi_ij)) * psi_bulk),
        dtype=np.complex128,
    )

    recv_op = j_filter * np.asarray(
        (projectors.P_edge + response_factor * complex(math.cos(x_ij.phi_ij), math.sin(x_ij.phi_ij)) * projectors.P_bulk) @ x_ij.U_ij,
        dtype=np.complex128,
    )
    bulk_loss = max(0.0, 1.0 - math.exp(-gamma * delta_t)) * max(0.0, 1.0 - psi_lock)
    Xi = bulk_loss * np.asarray(projectors.P_bulk, dtype=np.complex128)

    return StrongLocalStep(
        node_index=x_ij.node_index,
        weight=x_ij.weight,
        v_edge=float(v_edge),
        v_bulk=float(v_bulk),
        delta_t=float(delta_t),
        lambda_lock=float(lambda_local),
        psi_lock=float(psi_lock),
        mismatch=float(mismatch),
        j_filter=float(j_filter),
        gamma=float(gamma),
        omega=float(omega),
        response_factor=complex(response_factor),
        psi_edge=psi_edge,
        psi_bulk=psi_bulk,
        psi_recv=psi_recv,
        J_ij=recv_op,
        Xi_ij=Xi,
    )


def run_transport_episode(
    local_states: list[StrongLocalSubstrateState],
    projectors: StrongTransportProjectors,
    *,
    lambda_lock: float,
    kappa_junc: float,
    omega_split0: float,
    omega_phi: float,
    omega_T: float,
) -> StrongTransportEpisode:
    """Execute the ordered schedule P_N = J_eN ... J_e1 and density evolution."""

    if not local_states:
        raise ValueError("local_states must not be empty")

    local_steps: list[StrongLocalStep] = []
    rho = _safe_projector(local_states[0].psi_i_face)
    rho_history: list[np.ndarray] = [np.asarray(rho, dtype=np.complex128)]
    schedule_op = np.eye(4, dtype=np.complex128)
    coherence = np.zeros((4, 4), dtype=np.complex128)
    recv_states: list[np.ndarray] = []

    n = len(local_states)
    for step_idx, x in enumerate(local_states):
        step = local_step_from_state(
            x,
            projectors,
            lambda_lock=lambda_lock,
            kappa_junc=kappa_junc,
            omega_split0=omega_split0,
            omega_phi=omega_phi,
            omega_T=omega_T,
        )
        local_steps.append(step)
        recv_states.append(np.asarray(step.psi_recv, dtype=np.complex128))

        schedule_op = np.asarray(step.J_ij @ schedule_op, dtype=np.complex128)
        rho = np.asarray(step.J_ij @ rho @ step.J_ij.conj().T + step.Xi_ij @ rho @ step.Xi_ij.conj().T, dtype=np.complex128)
        rho = np.asarray(0.5 * (rho + rho.conj().T), dtype=np.complex128)
        tr = float(np.real(np.trace(rho)))
        if tr > 1.0e-18:
            rho = np.asarray(rho / tr, dtype=np.complex128)
        rho_history.append(rho.copy())

        recv_proj = _safe_projector(step.psi_recv)
        coherence = np.asarray(coherence + step.weight * recv_proj, dtype=np.complex128)

    evals, evecs = np.linalg.eigh(0.5 * (coherence + coherence.conj().T))
    idx = int(np.argmax(evals.real))
    P_s = _safe_projector(evecs[:, idx])
    dominant_mode = _normalize_state(evecs[:, idx])

    c1_terms: list[complex] = []
    eff_weight_sum = 0.0
    delta_t_eff = 0.0
    gamma_eff = 0.0
    omega_eff = 0.0
    for x_ij, step in zip(local_states, local_steps, strict=True):
        recv_proj = _safe_projector(step.psi_recv)
        projector_weight = max(float(np.real(np.trace(P_s @ recv_proj))), 0.0)
        local_phase = complex(math.cos(x_ij.phi_ij), math.sin(x_ij.phi_ij))
        local_w = float(step.weight * max(projector_weight, 1.0e-12))
        c1_terms.append(local_w * step.response_factor * local_phase)
        eff_weight_sum += local_w
        delta_t_eff += local_w * step.delta_t
        gamma_eff += local_w * step.gamma
        omega_eff += local_w * step.omega

    if eff_weight_sum > 1.0e-18:
        delta_t_eff /= eff_weight_sum
        gamma_eff /= eff_weight_sum
        omega_eff /= eff_weight_sum

    c1_complex = complex(sum(c1_terms))

    return StrongTransportEpisode(
        local_states=local_states,
        local_steps=local_steps,
        projectors=projectors,
        schedule_operator=schedule_op,
        rho_history=rho_history,
        coherence_matrix=coherence,
        P_s=P_s,
        dominant_mode=dominant_mode,
        c1_complex=c1_complex,
        c1_abs=float(abs(c1_complex)),
        delta_geo=float(np.angle(c1_complex)) if abs(c1_complex) > 1.0e-18 else 0.0,
        delta_t_eff=float(delta_t_eff),
        gamma_eff=float(gamma_eff),
        omega_eff=float(omega_eff),
    )


def bridge_snapshot_from_episode(
    episode: StrongTransportEpisode,
    *,
    sqrts_GeV: float,
    sqrts_ref_GeV: float,
    s0_GeV2: float,
    A_locked: float,
    phi_int: float = 0.0,
) -> StrongExactBridgeSnapshot:
    """Construct the strong bridge snapshot directly from the explicit episode."""

    s = max(float(sqrts_GeV) ** 2, 1.0e-300)
    s_ref = max(float(sqrts_ref_GeV) ** 2, 1.0e-300)
    s0 = max(float(s0_GeV2), 1.0e-300)
    t = math.log(max(s / s0, 1.0e-300))
    t_ref = math.log(max(s_ref / s0, 1.0e-300))
    N_s = 1.0 if abs(t_ref) < 1.0e-12 else float(t / t_ref)

    phase = float(episode.omega_eff * episode.delta_t_eff + episode.delta_geo + float(phi_int))
    amp_mag = float(A_locked) * float(N_s) * float(episode.c1_abs) * math.exp(-max(episode.gamma_eff * episode.delta_t_eff, -60.0))
    A_str = complex(amp_mag * math.cos(phase), amp_mag * math.sin(phase))

    p_overlap = complex(np.trace(episode.P_s @ episode.coherence_matrix))
    chi_geo_norm = float(abs(A_str) * abs(p_overlap))
    return StrongExactBridgeSnapshot(
        sqrts_GeV=float(sqrts_GeV),
        N_s=float(N_s),
        c1_complex=complex(episode.c1_complex),
        c1_abs=float(episode.c1_abs),
        delta_geo=float(episode.delta_geo),
        delta_t_eff=float(episode.delta_t_eff),
        gamma_eff=float(episode.gamma_eff),
        omega_eff=float(episode.omega_eff),
        A_str=A_str,
        chi_geo_norm=float(chi_geo_norm),
    )


def operator_closure_from_episode(
    episode: StrongTransportEpisode,
    bridge: StrongExactBridgeSnapshot,
    *,
    n_steps: int = 64,
) -> tuple[StrongTransportOperatorSnapshot, np.ndarray, np.ndarray, complex]:
    """Build O_str / L_str / D_str directly from the explicit transport episode."""

    P_edge = np.asarray(episode.projectors.P_edge, dtype=np.complex128)
    P_bulk = np.asarray(episode.projectors.P_bulk, dtype=np.complex128)
    sigma_split = np.asarray(P_edge - P_bulk, dtype=np.complex128)

    O_str = np.zeros((4, 4), dtype=np.complex128)
    L_str = np.zeros((4, 4), dtype=np.complex128)
    for x_ij, step in zip(episode.local_states, episode.local_steps, strict=True):
        U = np.asarray(x_ij.U_ij, dtype=np.complex128)
        O_str = np.asarray(O_str + float(step.weight) * (U.conj().T @ sigma_split @ U), dtype=np.complex128)
        L_str = np.asarray(
            L_str + math.sqrt(max(float(step.weight * step.gamma * step.delta_t), 0.0)) * (U.conj().T @ P_bulk @ U),
            dtype=np.complex128,
        )

    O_str = np.asarray(0.5 * (O_str + O_str.conj().T), dtype=np.complex128)
    H_str = np.asarray(0.5 * (bridge.A_str * O_str + np.conj(bridge.A_str) * O_str.conj().T), dtype=np.complex128)
    H_str = np.asarray(0.5 * (H_str + H_str.conj().T), dtype=np.complex128)

    rho = np.asarray(episode.rho_history[-1], dtype=np.complex128)
    ds = max(float(bridge.delta_t_eff), 1.0e-9) / max(int(n_steps), 1)
    LdagL = np.asarray(L_str.conj().T @ L_str, dtype=np.complex128)
    for _ in range(max(int(n_steps), 1)):
        drho = -1j * (H_str @ rho - rho @ H_str) + L_str @ rho @ L_str.conj().T - 0.5 * (LdagL @ rho + rho @ LdagL)
        rho = np.asarray(rho + ds * drho, dtype=np.complex128)
        rho = np.asarray(0.5 * (rho + rho.conj().T), dtype=np.complex128)
        vals, vecs = np.linalg.eigh(rho)
        vals = np.clip(vals.real, 0.0, None)
        if float(np.sum(vals)) > 1.0e-18:
            rho = np.asarray(vecs @ np.diag(vals / np.sum(vals)) @ vecs.conj().T, dtype=np.complex128)
        else:
            rho = np.asarray(episode.P_s, dtype=np.complex128)

    overlap = complex(np.trace(episode.P_s @ O_str @ rho))
    p_overlap = complex(np.trace(episode.P_s @ rho))
    diss = float(np.real(np.trace(episode.P_s @ LdagL @ rho)))
    damping = math.exp(-0.5 * max(diss * max(float(bridge.delta_t_eff), 0.0), 0.0))
    operator_factor = damping * (overlap + 0.30j * np.imag(p_overlap * np.conj(bridge.A_str if abs(bridge.A_str) > 1.0e-18 else 1.0 + 0.0j)))

    snap = StrongTransportOperatorSnapshot(
        gamma_str=max(float(bridge.gamma_eff), 0.0),
        op_weight=float(np.real(overlap)),
        pop_edge=float(np.real(np.trace(P_edge @ rho))),
        pop_bulk=float(np.real(np.trace(P_bulk @ rho))),
        coherence_abs=float(abs(np.trace(P_edge @ rho @ P_bulk))),
        projector_overlap=float(abs(np.trace(episode.P_s @ rho))),
    )
    return snap, O_str, L_str, operator_factor


def chi_geo_profile_from_episode(
    state: EikonalC1State,
    episode: StrongTransportEpisode,
    bridge: StrongExactBridgeSnapshot,
    operator_factor: complex,
) -> np.ndarray:
    """Map the explicit episode back to an impact-space chi_geo(b) profile."""

    b = np.asarray(state.b, dtype=float)
    if b.size == 0:
        return np.zeros_like(b, dtype=np.complex128)

    P_edge = np.asarray(episode.projectors.P_edge, dtype=np.complex128)
    P_bulk = np.asarray(episode.projectors.P_bulk, dtype=np.complex128)
    sigma_split = np.asarray(P_edge - P_bulk, dtype=np.complex128)
    db0 = float(np.median(np.diff(b))) if b.size >= 2 else 1.0

    kernel = np.zeros_like(b, dtype=np.complex128)
    for step_idx, (x_ij, step) in enumerate(zip(episode.local_states, episode.local_steps, strict=True)):
        idx = int(x_ij.node_index)
        if idx < 0 or idx >= kernel.size:
            continue

        center = float(b[idx])
        left_db = float(center - b[idx - 1]) if idx > 0 else db0
        right_db = float(b[idx + 1] - center) if idx + 1 < b.size else db0
        local_spacing = max(0.5 * (left_db + right_db), db0)
        width = max(3.0 * db0, min(0.45, local_spacing * (1.0 + 0.5 * max(step.delta_t, 0.0))))
        env = _impact_envelope(b, center=center, width=width)

        recv_proj = _safe_projector(step.psi_recv)
        rho_local = np.asarray(episode.rho_history[min(step_idx + 1, len(episode.rho_history) - 1)], dtype=np.complex128)
        local_op = np.asarray(x_ij.U_ij.conj().T @ sigma_split @ x_ij.U_ij, dtype=np.complex128)
        projector_weight = max(float(np.real(np.trace(episode.P_s @ recv_proj))), 0.0)
        operator_weight = complex(np.trace(episode.P_s @ local_op @ rho_local))
        local_support = float(step.weight * max(projector_weight, 1.0e-12)) * abs(operator_weight) * abs(step.response_factor)
        local_coeff = complex(local_support, 0.0)
        kernel = np.asarray(kernel + local_coeff * env, dtype=np.complex128)

    impact_norm = float(np.trapezoid(np.maximum(b, 1.0e-6) * np.abs(kernel), b))
    if impact_norm <= 1.0e-18:
        return np.zeros_like(b, dtype=np.complex128)

    profile = np.asarray(kernel / impact_norm, dtype=np.complex128)
    return np.asarray(bridge.A_str * operator_factor * profile, dtype=np.complex128)


def theorem_local_field_profiles_from_episode(
    state: EikonalC1State,
    episode: StrongTransportEpisode,
    *,
    sqrts_GeV: float,
    sqrts_ref_GeV: float,
    s0_GeV2: float,
    A_locked: float,
    phi_int: float = 0.0,
) -> StrongTheoremLocalFieldSnapshot:
    r"""Theorem-facing fully local complex field closure on the current discrete b-grid."""

    b = np.asarray(state.b, dtype=float)
    nb = int(b.size)
    if nb == 0:
        zc = np.zeros_like(b, dtype=np.complex128)
        zm = np.zeros((0, 4, 4), dtype=np.complex128)
        return StrongTheoremLocalFieldSnapshot(b=b, A_local=zc, chi_geo=zc, rho_field=zm, O_field=zm, L_field=zm, H_field=zm, D_field=zm)

    s = max(float(sqrts_GeV) ** 2, 1.0e-300)
    s_ref = max(float(sqrts_ref_GeV) ** 2, 1.0e-300)
    s0 = max(float(s0_GeV2), 1.0e-300)
    t = math.log(max(s / s0, 1.0e-300))
    t_ref = math.log(max(s_ref / s0, 1.0e-300))
    N_s = 1.0 if abs(t_ref) < 1.0e-12 else float(t / t_ref)

    P_edge = np.asarray(episode.projectors.P_edge, dtype=np.complex128)
    P_bulk = np.asarray(episode.projectors.P_bulk, dtype=np.complex128)
    sigma_split = np.asarray(P_edge - P_bulk, dtype=np.complex128)

    A_local = np.zeros(nb, dtype=np.complex128)
    chi_geo = np.zeros(nb, dtype=np.complex128)
    rho_field = np.zeros((nb, 4, 4), dtype=np.complex128)
    O_field = np.zeros((nb, 4, 4), dtype=np.complex128)
    L_field = np.zeros((nb, 4, 4), dtype=np.complex128)
    rho_weight = np.zeros(nb, dtype=float)

    for step_idx, (x_ij, step) in enumerate(zip(episode.local_states, episode.local_steps, strict=True)):
        idx = int(x_ij.node_index)
        if idx < 0 or idx >= nb:
            continue

        phi_k = _hat_basis_profile(b, idx)
        mu_k = float(np.trapezoid(np.maximum(b, 1.0e-6) * np.maximum(phi_k, 0.0), b))
        if mu_k <= 1.0e-18:
            continue
        basis = np.asarray(phi_k / mu_k, dtype=float)

        recv_proj = _safe_projector(step.psi_recv)
        rho_local = np.asarray(episode.rho_history[min(step_idx + 1, len(episode.rho_history) - 1)], dtype=np.complex128)
        U = np.asarray(x_ij.U_ij, dtype=np.complex128)
        O_k = np.asarray(U.conj().T @ sigma_split @ U, dtype=np.complex128)
        L_k = math.sqrt(max(float(step.gamma * step.delta_t), 0.0)) * np.asarray(U.conj().T @ P_bulk @ U, dtype=np.complex128)

        projector_weight = max(float(np.real(np.trace(episode.P_s @ recv_proj))), 0.0)
        eta_k = float(step.weight * max(projector_weight, 1.0e-12))
        operator_weight = complex(np.trace(episode.P_s @ O_k @ rho_local))
        local_phase = complex(math.cos(float(x_ij.phi_ij) + float(phi_int)), math.sin(float(x_ij.phi_ij) + float(phi_int)))
        transport_k = complex(step.response_factor) * local_phase
        A_k = complex(float(A_locked) * float(N_s) * eta_k, 0.0) * transport_k
        chi_k = A_k * operator_weight

        A_local = np.asarray(A_local + A_k * basis, dtype=np.complex128)
        chi_geo = np.asarray(chi_geo + chi_k * basis, dtype=np.complex128)
        for bi, w_b in enumerate(basis):
            if abs(w_b) <= 1.0e-18:
                continue
            rho_field[bi] = np.asarray(rho_field[bi] + eta_k * w_b * rho_local, dtype=np.complex128)
            rho_weight[bi] += float(eta_k * w_b)
            O_field[bi] = np.asarray(O_field[bi] + eta_k * w_b * O_k, dtype=np.complex128)
            L_field[bi] = np.asarray(L_field[bi] + math.sqrt(max(eta_k, 0.0)) * w_b * L_k, dtype=np.complex128)

    H_field = np.zeros_like(O_field, dtype=np.complex128)
    D_field = np.zeros_like(O_field, dtype=np.complex128)
    for bi in range(nb):
        if rho_weight[bi] > 1.0e-18:
            rho_field[bi] = np.asarray(rho_field[bi] / rho_weight[bi], dtype=np.complex128)
        rho_field[bi] = np.asarray(0.5 * (rho_field[bi] + rho_field[bi].conj().T), dtype=np.complex128)
        H_field[bi] = np.asarray(0.5 * (A_local[bi] * O_field[bi] + np.conj(A_local[bi]) * O_field[bi].conj().T), dtype=np.complex128)
        H_field[bi] = np.asarray(0.5 * (H_field[bi] + H_field[bi].conj().T), dtype=np.complex128)
        LdagL = np.asarray(L_field[bi].conj().T @ L_field[bi], dtype=np.complex128)
        D_field[bi] = np.asarray(
            L_field[bi] @ rho_field[bi] @ L_field[bi].conj().T - 0.5 * (LdagL @ rho_field[bi] + rho_field[bi] @ LdagL),
            dtype=np.complex128,
        )

    return StrongTheoremLocalFieldSnapshot(
        b=np.asarray(b, dtype=float),
        A_local=np.asarray(A_local, dtype=np.complex128),
        chi_geo=np.asarray(chi_geo, dtype=np.complex128),
        rho_field=np.asarray(rho_field, dtype=np.complex128),
        O_field=np.asarray(O_field, dtype=np.complex128),
        L_field=np.asarray(L_field, dtype=np.complex128),
        H_field=np.asarray(H_field, dtype=np.complex128),
        D_field=np.asarray(D_field, dtype=np.complex128),
    )


def chi_geo_profile_from_episode_theorem_localcomplex_math(
    state: EikonalC1State,
    episode: StrongTransportEpisode,
    *,
    sqrts_GeV: float,
    sqrts_ref_GeV: float,
    s0_GeV2: float,
    A_locked: float,
    phi_int: float = 0.0,
) -> np.ndarray:
    """Return theorem-facing chi_geo(b) with fully local complex transport."""

    fields = theorem_local_field_profiles_from_episode(
        state,
        episode,
        sqrts_GeV=sqrts_GeV,
        sqrts_ref_GeV=sqrts_ref_GeV,
        s0_GeV2=s0_GeV2,
        A_locked=A_locked,
        phi_int=phi_int,
    )
    return np.asarray(fields.chi_geo, dtype=np.complex128)


def transport_background_profiles_from_episode(
    state: EikonalC1State,
    episode: StrongTransportEpisode,
) -> StrongTransportBackgroundSnapshot:
    """Build a less-compressed strong background field from the explicit episode."""

    b = np.asarray(state.b, dtype=float)
    nb = int(b.size)
    if nb == 0:
        zc = np.zeros_like(b, dtype=np.complex128)
        zr = np.zeros_like(b, dtype=float)
        return StrongTransportBackgroundSnapshot(source_complex=zc, damping_profile=zr, lock_profile=zr)

    P_edge = np.asarray(episode.projectors.P_edge, dtype=np.complex128)
    P_bulk = np.asarray(episode.projectors.P_bulk, dtype=np.complex128)
    sigma_split = np.asarray(P_edge - P_bulk, dtype=np.complex128)

    source_complex = np.zeros(nb, dtype=np.complex128)
    damping = np.zeros(nb, dtype=float)
    lock = np.zeros(nb, dtype=float)

    for step_idx, (x_ij, step) in enumerate(zip(episode.local_states, episode.local_steps, strict=True)):
        idx = int(x_ij.node_index)
        if idx < 0 or idx >= nb:
            continue

        phi_k = _hat_basis_profile(b, idx)
        mu_k = float(np.trapezoid(np.maximum(b, 1.0e-6) * np.maximum(phi_k, 0.0), b))
        if mu_k <= 1.0e-18:
            continue
        basis = np.asarray(phi_k / mu_k, dtype=float)

        recv_proj = _safe_projector(step.psi_recv)
        rho_local = np.asarray(episode.rho_history[min(step_idx + 1, len(episode.rho_history) - 1)], dtype=np.complex128)
        U = np.asarray(x_ij.U_ij, dtype=np.complex128)
        O_k = np.asarray(U.conj().T @ sigma_split @ U, dtype=np.complex128)

        projector_weight = max(float(np.real(np.trace(episode.P_s @ recv_proj))), 0.0)
        eta_k = float(step.weight * max(projector_weight, 1.0e-12))
        operator_weight = complex(np.trace(episode.P_s @ O_k @ rho_local))
        transport_k = complex(step.response_factor) * complex(math.cos(float(x_ij.phi_ij)), math.sin(float(x_ij.phi_ij)))

        source_complex = np.asarray(source_complex + eta_k * transport_k * operator_weight * basis, dtype=np.complex128)
        damping = np.asarray(damping + eta_k * max(float(step.gamma), 0.0) * np.maximum(basis, 0.0), dtype=float)
        lock = np.asarray(lock + eta_k * max(float(step.psi_lock), 0.0) * np.maximum(basis, 0.0), dtype=float)

    src_norm = float(np.trapezoid(np.abs(source_complex) * np.maximum(b, 1.0e-6), b))
    if src_norm > 1.0e-18:
        source_complex = np.asarray(source_complex / src_norm, dtype=np.complex128)

    damp_norm = float(np.trapezoid(damping * np.maximum(b, 1.0e-6), b))
    if damp_norm > 1.0e-18:
        damping = np.asarray(damping / damp_norm, dtype=float)

    lock_norm = float(np.trapezoid(lock * np.maximum(b, 1.0e-6), b))
    if lock_norm > 1.0e-18:
        lock = np.asarray(lock / lock_norm, dtype=float)

    return StrongTransportBackgroundSnapshot(
        source_complex=np.asarray(source_complex, dtype=np.complex128),
        damping_profile=np.asarray(damping, dtype=float),
        lock_profile=np.asarray(lock, dtype=float),
    )


def advance_state_with_transport_background(
    state: EikonalC1State,
    pars: EikonalC1Params,
    t_target: float,
    *,
    max_nodes: int = 24,
) -> None:
    """Advance the strong background using explicit transport episodes instead of the legacy ODE source motor."""

    t0 = float(state.t)
    t1 = float(t_target)
    if t1 == t0:
        return

    dt_max = max(float(pars.dt_max), 1.0e-6)
    n = int(math.ceil(abs(t1 - t0) / dt_max))
    dt = (t1 - t0) / float(n)

    lamI = max(float(pars.lambda_I), 1.0e-9)
    lamR = max(float(pars.lambda_R), 1.0e-9)

    for k in range(n):
        t_mid = t0 + (k + 0.5) * dt
        state.t = float(t_mid)
        episode = build_transport_episode_from_state(state, pars, max_nodes=max_nodes)
        bg = transport_background_profiles_from_episode(state, episode)
        micro = state._split_microphysics(pars, t_mid)
        legacy_src = np.asarray(state._source_profile(pars, t_mid), dtype=float)
        gamma_base = np.asarray(micro["gamma_eff"], dtype=float)
        response_base = np.asarray(micro["response_mag"], dtype=float)

        b = np.asarray(state.b, dtype=float)
        bw = np.maximum(b, 1.0e-6)

        shape = np.asarray(np.abs(bg.source_complex), dtype=float)
        damp = np.asarray(bg.damping_profile, dtype=float)
        lock = np.asarray(bg.lock_profile, dtype=float)
        phase = np.asarray(np.angle(bg.source_complex), dtype=float)

        def _wmean(arr: np.ndarray, floor: float = 1.0e-12) -> float:
            num = float(np.trapezoid(np.asarray(arr, dtype=float) * bw, b))
            den = float(np.trapezoid(bw, b))
            return max(num / max(den, 1.0e-12), floor)

        shape_mod = np.asarray(shape / _wmean(shape), dtype=float)
        damp_mod = np.asarray(damp / _wmean(damp), dtype=float)
        lock_mod = np.asarray(lock / _wmean(lock), dtype=float)

        src = np.asarray(
            legacy_src * np.clip(0.75 + 0.25 * shape_mod, 0.40, 1.80),
            dtype=float,
        )
        lamI_eff = np.clip(lamI * (1.0 + 0.20 * (damp_mod - 1.0)) + 0.20 * gamma_base * (0.75 + 0.25 * lock_mod), 0.25 * lamI, None)
        lamR_eff = np.clip(lamR * (1.0 + 0.15 * (damp_mod - 1.0)) + 0.10 * gamma_base * (0.75 + 0.25 * lock_mod), 0.25 * lamR, None)

        srcI = np.asarray(src * np.clip(0.75 + 0.25 * lock_mod, 0.25, 2.00), dtype=float)
        phase_term = 0.08 * np.tanh(phase)
        real_gain = float(pars.kappa_R) * (1.0 + 0.10 * (shape_mod - 1.0)) + phase_term + 0.25 * response_base
        srcR = np.asarray(src * real_gain, dtype=float)

        eI = np.exp(-lamI_eff * dt)
        eR = np.exp(-lamR_eff * dt)

        state.chi_I = state.chi_I * eI + (1.0 - eI) * (srcI / np.maximum(lamI_eff, 1.0e-12))
        state.chi_R = state.chi_R * eR + (1.0 - eR) * (srcR / np.maximum(lamR_eff, 1.0e-12))
        state.chi_I = np.clip(state.chi_I, float(pars.chiI_floor), float(pars.chiI_cap))

    state.t = t1


def exact_transport_bridge_from_state(
    state: EikonalC1State,
    pars: EikonalC1Params,
    *,
    sqrts_GeV: float,
    sqrts_ref_GeV: float,
    A_locked: float,
    phi_int: float = 0.0,
    max_nodes: int = 24,
    n_steps: int = 64,
) -> tuple[StrongTransportEpisode, StrongExactBridgeSnapshot, StrongTransportOperatorSnapshot, np.ndarray]:
    """Full explicit transport chain from state to chi_geo(b)."""

    episode = build_transport_episode_from_state(state, pars, max_nodes=max_nodes)
    bridge = bridge_snapshot_from_episode(
        episode,
        sqrts_GeV=sqrts_GeV,
        sqrts_ref_GeV=sqrts_ref_GeV,
        s0_GeV2=pars.s0_GeV2,
        A_locked=A_locked,
        phi_int=phi_int,
    )
    op_snap, _O_str, _L_str, op_factor = operator_closure_from_episode(episode, bridge, n_steps=n_steps)
    chi_geo = chi_geo_profile_from_episode(state, episode, bridge, op_factor)
    return episode, bridge, op_snap, chi_geo


def exact_transport_bridge_from_state_theorem_localcomplex_math(
    state: EikonalC1State,
    pars: EikonalC1Params,
    *,
    sqrts_GeV: float,
    sqrts_ref_GeV: float,
    A_locked: float,
    phi_int: float = 0.0,
    max_nodes: int = 24,
    n_steps: int = 64,
) -> tuple[StrongTransportEpisode, StrongExactBridgeSnapshot, StrongTransportOperatorSnapshot, StrongTheoremLocalFieldSnapshot, np.ndarray]:
    """Exact transport chain with theorem-facing fully local complex impact map."""

    episode = build_transport_episode_from_state(state, pars, max_nodes=max_nodes)
    bridge = bridge_snapshot_from_episode(
        episode,
        sqrts_GeV=sqrts_GeV,
        sqrts_ref_GeV=sqrts_ref_GeV,
        s0_GeV2=pars.s0_GeV2,
        A_locked=A_locked,
        phi_int=phi_int,
    )
    op_snap, _O_str, _L_str, _op_factor = operator_closure_from_episode(episode, bridge, n_steps=n_steps)
    fields = theorem_local_field_profiles_from_episode(
        state,
        episode,
        sqrts_GeV=sqrts_GeV,
        sqrts_ref_GeV=sqrts_ref_GeV,
        s0_GeV2=pars.s0_GeV2,
        A_locked=A_locked,
        phi_int=phi_int,
    )
    return episode, bridge, op_snap, fields, np.asarray(fields.chi_geo, dtype=np.complex128)


def build_transport_episode_from_state(
    state: EikonalC1State,
    pars: EikonalC1Params,
    *,
    max_nodes: int = 24,
) -> StrongTransportEpisode:
    """Convenience wrapper: current strong profile -> explicit transport episode."""

    local_states = build_local_substrate_states_from_state(state, pars, max_nodes=max_nodes)
    return run_transport_episode(
        local_states,
        strong_face_projectors_v1(),
        lambda_lock=float(pars.lambda_lock),
        kappa_junc=float(pars.kappa_junc),
        omega_split0=float(pars.omega_split0),
        omega_phi=float(pars.omega_phi),
        omega_T=float(pars.omega_T),
    )


__all__ = [
    "StrongTransportProjectors",
    "StrongLocalSubstrateState",
    "StrongLocalStep",
    "StrongTransportEpisode",
    "StrongTransportOperatorSnapshot",
    "StrongTheoremLocalFieldSnapshot",
    "StrongTransportBackgroundSnapshot",
    "strong_face_projectors_v1",
    "build_local_substrate_states_from_state",
    "local_step_from_state",
    "run_transport_episode",
    "bridge_snapshot_from_episode",
    "operator_closure_from_episode",
    "chi_geo_profile_from_episode",
    "theorem_local_field_profiles_from_episode",
    "chi_geo_profile_from_episode_theorem_localcomplex_math",
    "transport_background_profiles_from_episode",
    "advance_state_with_transport_background",
    "exact_transport_bridge_from_state",
    "exact_transport_bridge_from_state_theorem_localcomplex_math",
    "build_transport_episode_from_state",
]
