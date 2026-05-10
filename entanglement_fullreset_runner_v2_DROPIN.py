from __future__ import annotations

"""
Dynamic-time full-reset Bell forward model for the entanglement sector.

Honesty notes:
- This file is a self-contained 9x9 GKSL-like Bell runner with explicit physical time.
- It models local no-click as a true |0> sector.
- It includes arm arrival times and a coincidence-window map.
- It is NOT a validated physical closure.
- It does NOT perform fitting.
- It is NOT code-level hooked into the uploaded unified_gksl.py, which remains 2x2-specific.
"""

import argparse
import copy
import hashlib
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Tuple

import numpy as np

PROVIDER_LABEL = "ENTANGLEMENT_FULLRESET_DYNAMIC_TIME_V2"
EPS = 1e-12
SQRT2 = math.sqrt(2.0)


# ---------------------------------------------------------------------------
# Linear algebra helpers
# ---------------------------------------------------------------------------
def ket(idx: int, dim: int) -> np.ndarray:
    v = np.zeros((dim, 1), dtype=complex)
    v[idx, 0] = 1.0
    return v


def projector(v: np.ndarray) -> np.ndarray:
    return v @ v.conj().T


def kron(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.kron(a, b)


def hermitize(rho: np.ndarray) -> np.ndarray:
    return 0.5 * (rho + rho.conj().T)


def normalize_trace(rho: np.ndarray) -> np.ndarray:
    tr = np.trace(rho)
    if abs(tr) < EPS:
        return np.eye(rho.shape[0], dtype=complex) / rho.shape[0]
    return rho / tr


def positivity_project(rho: np.ndarray) -> np.ndarray:
    rho_h = hermitize(rho)
    vals, vecs = np.linalg.eigh(rho_h)
    vals = np.clip(vals.real, 0.0, None)
    if float(np.sum(vals)) < EPS:
        out = np.eye(rho.shape[0], dtype=complex) / rho.shape[0]
    else:
        out = (vecs * vals) @ vecs.conj().T
        out = normalize_trace(out)
    return hermitize(out)


def commutator(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a @ b - b @ a


def anticommutator(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a @ b + b @ a


def matrix_fro_norm(a: np.ndarray) -> float:
    return float(np.linalg.norm(a))


def state_metrics(rho: np.ndarray) -> Dict[str, Any]:
    rho_h = hermitize(rho)
    vals = np.linalg.eigvalsh(rho_h)
    tr = np.trace(rho)
    return {
        "trace_real": float(np.real(tr)),
        "trace_imag": float(np.imag(tr)),
        "trace_error": float(abs(tr - 1.0)),
        "min_eigenvalue": float(np.min(vals.real)),
        "max_eigenvalue": float(np.max(vals.real)),
        "hermiticity_error": float(np.max(np.abs(rho - rho.conj().T))),
        "purity": float(np.real(np.trace(rho_h @ rho_h))),
        "eigenvalues": [float(v.real) for v in vals],
    }


# ---------------------------------------------------------------------------
# Local 3-level basis: |0>, |up>, |down>
# ---------------------------------------------------------------------------
D_LOCAL = 3
I3 = np.eye(D_LOCAL, dtype=complex)
K0 = ket(0, D_LOCAL)
KUP = ket(1, D_LOCAL)
KDN = ket(2, D_LOCAL)

P0 = projector(K0)
PUP = projector(KUP)
PDN = projector(KDN)
POCC = PUP + PDN

SX_OCC = KUP @ KDN.conj().T + KDN @ KUP.conj().T
SY_OCC = -1j * KUP @ KDN.conj().T + 1j * KDN @ KUP.conj().T
SZ_OCC = PUP - PDN

A0_UP = K0 @ KUP.conj().T
A0_DN = K0 @ KDN.conj().T

PAIR_BASIS = {
    "00": kron(K0, K0),
    "ud": kron(KUP, KDN),
    "du": kron(KDN, KUP),
    "uu": kron(KUP, KUP),
    "dd": kron(KDN, KDN),
}

SETTING_LABELS = {
    "00": ("a", "b"),
    "01": ("a", "bp"),
    "10": ("ap", "b"),
    "11": ("ap", "bp"),
}

COUNT_KEY_ALIASES = {
    "00": ("00", "ab", "N_ab"),
    "01": ("01", "ab_prime", "abp", "ab'", "N_ab_prime", "N_abp", "N_ab'"),
    "10": ("10", "ap_b", "apb", "a'b", "N_ap_b", "N_apb", "N_a'b"),
    "11": ("11", "ap_bp", "apbp", "a'b'", "N_ap_bp", "N_apbp", "N_a'b'"),
}

DEFAULT_PARAMS: Dict[str, Any] = {
    "version": "entanglement_fullreset_v2_dynamic_time",
    "creation_note": "Template defaults for smoke runs only. Not a locked real-data Bell parameter file.",
    "no_target_run_fit": True,
    "solver": {
        "n_steps": 256,
        "project_every": 8,
        "positivity_tol": 1e-10,
        "min_time_span_s": 1e-15,
        "post_readout_pad_s": 0.0,
    },
    "source_state": {
        "alpha_k": float(np.pi / 4.0),
        "phi_k": 0.0,
        "p_mix": 0.0,
        "p_vac": 0.0,
        "mix_even_weight": 0.5,
    },
    "hamiltonian": {
        "omega_a": 0.0,
        "omega_b": 0.0,
        "j_xy": 1.0,
        "j_z": 0.0,
        "g_lock_plane": 0.0,
        "chi_plus": 0.0,
        "chi_cross": 0.0,
    },
    "dissipators": {
        "loss": {
            "gamma_a_up": 0.0,
            "gamma_a_down": 0.0,
            "gamma_b_up": 0.0,
            "gamma_b_down": 0.0,
        },
        "common": {"gamma_common": 0.0},
        "pair": {"gamma_pair": 0.0},
    },
    "timing": {
        "source_t0_s": 0.0,
        "arm_a_length_m": 1.0,
        "arm_b_length_m": 1.0,
        "v_a_mps": 2.0e8,
        "v_b_mps": 2.0e8,
        "arm_a_delay_s": 0.0,
        "arm_b_delay_s": 0.0,
        "tau_detach_s": 1.0e-12,
        "gate_half_width_s": 5.0e-10,
        "jitter_sigma_s": 0.0,
        "gate_shape": "hard",
        "per_setting": {"00": {}, "01": {}, "10": {}, "11": {}},
    },
    "measurement": {
        "a": {"theta": 0.0, "phi": 0.0, "eta": 1.0},
        "ap": {"theta": float(np.pi / 2.0), "phi": 0.0, "eta": 1.0},
        "b": {"theta": float(np.pi / 4.0), "phi": 0.0, "eta": 1.0},
        "bp": {"theta": float(-np.pi / 4.0), "phi": 0.0, "eta": 1.0},
    },
    "geometry": {
        "q_plus": 0.0,
        "q_cross": 0.0,
        "delta_theta": {"a": 0.0, "ap": 0.0, "b": 0.0, "bp": 0.0},
        "delta_phi": {"a": 0.0, "ap": 0.0, "b": 0.0, "bp": 0.0},
    },
}

HASH_FIELDS = {"locked_param_hash", "sha256"}


def deep_merge(base: Mapping[str, Any], update: Optional[Mapping[str, Any]]) -> Dict[str, Any]:
    out = copy.deepcopy(dict(base))
    if not update:
        return out
    for k, v in update.items():
        if isinstance(v, Mapping) and isinstance(out.get(k), Mapping):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def canonicalize_for_hash(obj: Any) -> Any:
    if isinstance(obj, Mapping):
        return {k: canonicalize_for_hash(obj[k]) for k in sorted(obj)}
    if isinstance(obj, (list, tuple)):
        return [canonicalize_for_hash(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return canonicalize_for_hash(obj.tolist())
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    return obj


def strip_hash_fields(obj: Any) -> Any:
    if isinstance(obj, Mapping):
        return {k: strip_hash_fields(v) for k, v in obj.items() if k not in HASH_FIELDS}
    if isinstance(obj, (list, tuple)):
        return [strip_hash_fields(v) for v in obj]
    return obj


def compute_locked_param_hash(params: Mapping[str, Any]) -> str:
    payload = canonicalize_for_hash(strip_hash_fields(params))
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def resolve_locked_param_hash(params: Mapping[str, Any]) -> Tuple[str, Optional[str], str]:
    declared = None
    for key in ("locked_param_hash", "sha256"):
        v = params.get(key)
        if v is not None:
            declared = str(v)
            break
    computed = compute_locked_param_hash(params)
    return declared or computed, declared, computed


def read_setting_count(counts: Mapping[str, Any], setting_pair: str, default: float = 1.0) -> float:
    for key in COUNT_KEY_ALIASES[setting_pair]:
        if key in counts and counts[key] is not None:
            return float(counts[key])
    return float(default)


# ---------------------------------------------------------------------------
# Source state
# ---------------------------------------------------------------------------
def build_initial_state(params: Mapping[str, Any]) -> np.ndarray:
    scfg = params["source_state"]
    alpha = float(scfg.get("alpha_k", np.pi / 4.0))
    phi = float(scfg.get("phi_k", 0.0))
    p_mix = float(scfg.get("p_mix", 0.0))
    p_vac = float(scfg.get("p_vac", 0.0))
    mix_even_weight = float(scfg.get("mix_even_weight", 0.5))

    p_mix = min(max(p_mix, 0.0), 1.0)
    p_vac = min(max(p_vac, 0.0), 1.0)
    p_pure = max(0.0, 1.0 - p_mix - p_vac)

    psi_k = np.cos(alpha) * PAIR_BASIS["ud"] - np.exp(1j * phi) * np.sin(alpha) * PAIR_BASIS["du"]
    psi_k = psi_k / max(np.linalg.norm(psi_k), EPS)
    rho_pure = projector(psi_k)

    rho_even = mix_even_weight * projector(PAIR_BASIS["uu"]) + (1.0 - mix_even_weight) * projector(PAIR_BASIS["dd"])
    rho_vac = projector(PAIR_BASIS["00"])

    rho0 = p_pure * rho_pure + p_mix * rho_even + p_vac * rho_vac
    return positivity_project(rho0)


# ---------------------------------------------------------------------------
# Geometry and timing controls
# ---------------------------------------------------------------------------
@dataclass
class GeometryControls:
    q_plus: float
    q_cross: float
    delta_theta: Dict[str, float]
    delta_phi: Dict[str, float]


@dataclass
class TimingControls:
    t_emit_s: float
    t_arrive_a_s: float
    t_arrive_b_s: float
    t_early_s: float
    t_late_s: float
    delta_t_s: float
    t_read_s: float
    tau_detach_s: float
    gate_half_width_s: float
    jitter_sigma_s: float
    gate_shape: str
    split_a: float
    split_b: float
    w_shared_duration_s: float


@dataclass
class HamiltonianPieces:
    H_locA: np.ndarray
    H_locB: np.ndarray
    H_kiss: np.ndarray
    H_plane: np.ndarray
    H_shearA: np.ndarray
    H_shearB: np.ndarray


@dataclass
class SolveResult:
    rho_out: np.ndarray
    metrics: Dict[str, Any]
    positivity_repaired: bool
    repair_count: int
    steps: int
    active_rates: Dict[str, float]
    hamiltonian_audit: Dict[str, Any]
    dissipator_audit: Dict[str, Any]
    timing_audit: Dict[str, Any]



def build_geometry_controls(run_ctx: Mapping[str, Any], params: Mapping[str, Any]) -> GeometryControls:
    gcfg = copy.deepcopy(params.get("geometry", {}))
    ctx_geom = run_ctx.get("geometry", {}) or {}
    for key in ("q_plus", "q_cross"):
        if key in ctx_geom:
            gcfg[key] = ctx_geom[key]
    for key in ("delta_theta", "delta_phi"):
        if key in ctx_geom and isinstance(ctx_geom[key], Mapping):
            base = dict(gcfg.get(key, {}))
            base.update(ctx_geom[key])
            gcfg[key] = base
    return GeometryControls(
        q_plus=float(gcfg.get("q_plus", 0.0)),
        q_cross=float(gcfg.get("q_cross", 0.0)),
        delta_theta={k: float(v) for k, v in dict(gcfg.get("delta_theta", {})).items()},
        delta_phi={k: float(v) for k, v in dict(gcfg.get("delta_phi", {})).items()},
    )


def _setting_merge_timing(setting_pair: str, run_ctx: Mapping[str, Any], params: Mapping[str, Any]) -> Dict[str, Any]:
    out = copy.deepcopy(params.get("timing", {}))
    param_ps = out.get("per_setting", {}) or {}
    if isinstance(param_ps.get(setting_pair), Mapping):
        out = deep_merge(out, param_ps[setting_pair])
    ctx_timing = run_ctx.get("timing", {}) or {}
    if isinstance(ctx_timing, Mapping):
        out = deep_merge(out, ctx_timing)
        ctx_ps = ctx_timing.get("per_setting", {}) or {}
        if isinstance(ctx_ps.get(setting_pair), Mapping):
            out = deep_merge(out, ctx_ps[setting_pair])
    ctx_setting_timing = run_ctx.get("setting_timing", {}) or {}
    if isinstance(ctx_setting_timing.get(setting_pair), Mapping):
        out = deep_merge(out, ctx_setting_timing[setting_pair])
    return out


def build_timing_controls(setting_pair: str, run_ctx: Mapping[str, Any], params: Mapping[str, Any]) -> TimingControls:
    tcfg = _setting_merge_timing(setting_pair, run_ctx, params)
    t_emit = float(tcfg.get("t_emit_s", tcfg.get("source_t0_s", 0.0)))

    if "t_arrive_a_s" in tcfg:
        t_arrive_a = float(tcfg["t_arrive_a_s"])
    else:
        arm_a_length = float(tcfg.get("arm_a_length_m", 0.0))
        v_a = max(float(tcfg.get("v_a_mps", 1.0)), EPS)
        arm_a_delay = float(tcfg.get("arm_a_delay_s", 0.0))
        t_arrive_a = t_emit + arm_a_length / v_a + arm_a_delay

    if "t_arrive_b_s" in tcfg:
        t_arrive_b = float(tcfg["t_arrive_b_s"])
    else:
        arm_b_length = float(tcfg.get("arm_b_length_m", 0.0))
        v_b = max(float(tcfg.get("v_b_mps", 1.0)), EPS)
        arm_b_delay = float(tcfg.get("arm_b_delay_s", 0.0))
        t_arrive_b = t_emit + arm_b_length / v_b + arm_b_delay

    t_early = min(t_arrive_a, t_arrive_b)
    t_late = max(t_arrive_a, t_arrive_b)
    delta_t = t_arrive_a - t_arrive_b
    tau_detach = max(float(tcfg.get("tau_detach_s", 0.0)), 0.0)
    gate_shape = str(tcfg.get("gate_shape", "hard"))

    if "gate_half_width_s" in tcfg:
        gate_half = float(tcfg.get("gate_half_width_s", 0.0))
    else:
        gate_half = 0.5 * float(tcfg.get("gate_width_s", 0.0))
    gate_half = max(gate_half, 0.0)
    jitter_sigma = max(float(tcfg.get("jitter_sigma_s", 0.0)), 0.0)

    if t_arrive_a < t_arrive_b:
        split_a, split_b = 1.0, 0.0
    elif t_arrive_b < t_arrive_a:
        split_a, split_b = 0.0, 1.0
    else:
        split_a = split_b = 0.5

    post_pad = max(float(params.get("solver", {}).get("post_readout_pad_s", 0.0)), 0.0)
    t_read = t_late + post_pad

    return TimingControls(
        t_emit_s=t_emit,
        t_arrive_a_s=t_arrive_a,
        t_arrive_b_s=t_arrive_b,
        t_early_s=t_early,
        t_late_s=t_late,
        delta_t_s=delta_t,
        t_read_s=t_read,
        tau_detach_s=tau_detach,
        gate_half_width_s=gate_half,
        jitter_sigma_s=jitter_sigma,
        gate_shape=gate_shape,
        split_a=split_a,
        split_b=split_b,
        w_shared_duration_s=max(0.0, t_late - t_early),
    )


# ---------------------------------------------------------------------------
# Hamiltonian and dissipators
# ---------------------------------------------------------------------------
def build_hamiltonian_pieces(controls: GeometryControls, params: Mapping[str, Any]) -> HamiltonianPieces:
    hcfg = params["hamiltonian"]
    omega_a = float(hcfg.get("omega_a", 0.0))
    omega_b = float(hcfg.get("omega_b", 0.0))
    j_xy = float(hcfg.get("j_xy", 0.0))
    j_z = float(hcfg.get("j_z", 0.0))
    g_lp = float(hcfg.get("g_lock_plane", 0.0))
    chi_plus = float(hcfg.get("chi_plus", 0.0))
    chi_cross = float(hcfg.get("chi_cross", 0.0))

    szA = kron(SZ_OCC, I3)
    szB = kron(I3, SZ_OCC)
    sxA = kron(SX_OCC, I3)
    sxB = kron(I3, SX_OCC)
    syA = kron(SY_OCC, I3)
    syB = kron(I3, SY_OCC)

    qshear = chi_plus * controls.q_plus + chi_cross * controls.q_cross
    h_locA = 0.5 * omega_a * szA
    h_locB = 0.5 * omega_b * szB
    h_kiss = j_xy * (sxA @ sxB + syA @ syB) + j_z * (szA @ szB)
    h_plane = 0.5 * g_lp * (szA - szB)
    h_shearA = 0.5 * qshear * szA
    h_shearB = 0.5 * qshear * szB

    return HamiltonianPieces(
        H_locA=hermitize(h_locA),
        H_locB=hermitize(h_locB),
        H_kiss=hermitize(h_kiss),
        H_plane=hermitize(h_plane),
        H_shearA=hermitize(h_shearA),
        H_shearB=hermitize(h_shearB),
    )


def arm_weight(t_s: float, t_arrive_s: float) -> float:
    return 1.0 if t_s < t_arrive_s else 0.0


def shared_weight(t_s: float, timing: TimingControls) -> float:
    if t_s <= timing.t_early_s:
        return 1.0
    if t_s >= timing.t_late_s:
        return 0.0
    if timing.tau_detach_s <= 0.0:
        return 0.0
    return float(math.exp(-(t_s - timing.t_early_s) / max(timing.tau_detach_s, EPS)))


def build_hamiltonian_at_time(t_s: float, controls: GeometryControls, timing: TimingControls, params: Mapping[str, Any]) -> np.ndarray:
    pieces = build_hamiltonian_pieces(controls, params)
    w_a = arm_weight(t_s, timing.t_arrive_a_s)
    w_b = arm_weight(t_s, timing.t_arrive_b_s)
    w_sh = shared_weight(t_s, timing)
    H = (
        w_a * pieces.H_locA
        + w_b * pieces.H_locB
        + w_sh * pieces.H_kiss
        + w_sh * pieces.H_plane
        + w_a * pieces.H_shearA
        + w_b * pieces.H_shearB
    )
    return hermitize(H)


def dissipator_ops() -> Dict[str, np.ndarray]:
    return {
        "loss_a_up": kron(A0_UP, I3),
        "loss_a_down": kron(A0_DN, I3),
        "loss_b_up": kron(I3, A0_UP),
        "loss_b_down": kron(I3, A0_DN),
        "common": kron(SZ_OCC, I3) + kron(I3, SZ_OCC),
        "pair": PAIR_BASIS["00"] @ ((PAIR_BASIS["ud"] - PAIR_BASIS["du"]) / np.sqrt(2.0)).conj().T,
    }


def active_rate_snapshot(t_s: float, timing: TimingControls, params: Mapping[str, Any]) -> Dict[str, float]:
    dcfg = params["dissipators"]
    loss = dcfg["loss"]
    common = dcfg["common"]
    pair = dcfg["pair"]
    w_a = arm_weight(t_s, timing.t_arrive_a_s)
    w_b = arm_weight(t_s, timing.t_arrive_b_s)
    w_sh = shared_weight(t_s, timing)
    return {
        "loss_a_up": w_a * float(loss.get("gamma_a_up", 0.0)),
        "loss_a_down": w_a * float(loss.get("gamma_a_down", 0.0)),
        "loss_b_up": w_b * float(loss.get("gamma_b_up", 0.0)),
        "loss_b_down": w_b * float(loss.get("gamma_b_down", 0.0)),
        "common": w_sh * float(common.get("gamma_common", 0.0)),
        "pair": w_sh * float(pair.get("gamma_pair", 0.0)),
    }


def lindblad_term_at_time(t_s: float, rho: np.ndarray, timing: TimingControls, params: Mapping[str, Any]) -> Tuple[np.ndarray, Dict[str, float]]:
    ops = dissipator_ops()
    rates = active_rate_snapshot(t_s, timing, params)
    total = np.zeros_like(rho, dtype=complex)
    for name, gamma in rates.items():
        if gamma <= 0.0:
            continue
        L = ops[name]
        ld = L.conj().T
        total += gamma * (L @ rho @ ld - 0.5 * anticommutator(ld @ L, rho))
    return total, rates


def master_rhs_t(t_s: float, rho: np.ndarray, controls: GeometryControls, timing: TimingControls, params: Mapping[str, Any]) -> Tuple[np.ndarray, Dict[str, float]]:
    H = build_hamiltonian_at_time(t_s, controls, timing, params)
    D, rates = lindblad_term_at_time(t_s, rho, timing, params)
    return -1j * commutator(H, rho) + D, rates


def integrate_density_matrix(setting_pair: str, run_ctx: Mapping[str, Any], params: Mapping[str, Any]) -> SolveResult:
    solver = params["solver"]
    n_steps = int(solver.get("n_steps", 256))
    project_every = int(solver.get("project_every", 0))
    positivity_tol = float(solver.get("positivity_tol", 1e-10))
    min_time_span_s = max(float(solver.get("min_time_span_s", 1e-15)), 0.0)

    controls = build_geometry_controls({**run_ctx, "setting_pair": setting_pair}, params)
    timing = build_timing_controls(setting_pair, run_ctx, params)
    rho = build_initial_state(params)
    positivity_repaired = False
    repair_count = 0

    t_start = timing.t_emit_s
    raw_span = max(0.0, timing.t_read_s - t_start)
    t_span = max(raw_span, min_time_span_s)
    dt = t_span / max(n_steps, 1)

    h_pieces = build_hamiltonian_pieces(controls, params)
    max_rates: Dict[str, float] = {k: 0.0 for k in active_rate_snapshot(t_start, timing, params)}

    for step in range(n_steps):
        t0 = t_start + step * dt
        rhs1, rates1 = master_rhs_t(t0, rho, controls, timing, params)
        rhs2, rates2 = master_rhs_t(t0 + 0.5 * dt, rho + 0.5 * dt * rhs1, controls, timing, params)
        rhs3, rates3 = master_rhs_t(t0 + 0.5 * dt, rho + 0.5 * dt * rhs2, controls, timing, params)
        rhs4, rates4 = master_rhs_t(t0 + dt, rho + dt * rhs3, controls, timing, params)
        rho = rho + (dt / 6.0) * (rhs1 + 2.0 * rhs2 + 2.0 * rhs3 + rhs4)
        rho = hermitize(rho)

        for snapshot in (rates1, rates2, rates3, rates4):
            for name, value in snapshot.items():
                max_rates[name] = max(max_rates[name], float(value))

        vals = np.linalg.eigvalsh(hermitize(rho))
        needs_repair = False
        if project_every > 0 and ((step + 1) % project_every == 0):
            needs_repair = True
        if float(np.min(vals.real)) < -positivity_tol:
            needs_repair = True
        if needs_repair:
            rho = positivity_project(rho)
            positivity_repaired = True
            repair_count += 1

    rho = positivity_project(rho)
    if repair_count > 0:
        positivity_repaired = True

    metrics = state_metrics(rho)
    metrics.update({
        "setting_pair": setting_pair,
        "q_plus": float(controls.q_plus),
        "q_cross": float(controls.q_cross),
    })

    hamiltonian_audit = {
        "H_locA_fro_norm": matrix_fro_norm(h_pieces.H_locA),
        "H_locB_fro_norm": matrix_fro_norm(h_pieces.H_locB),
        "H_kiss_fro_norm": matrix_fro_norm(h_pieces.H_kiss),
        "H_plane_fro_norm": matrix_fro_norm(h_pieces.H_plane),
        "H_shearA_fro_norm": matrix_fro_norm(h_pieces.H_shearA),
        "H_shearB_fro_norm": matrix_fro_norm(h_pieces.H_shearB),
    }
    dissipator_audit = {
        "max_active_rates": max_rates,
        "time_weighted_channels": [name for name, value in max_rates.items() if value > 0.0],
    }
    timing_audit = {
        "t_emit_s": timing.t_emit_s,
        "t_arrive_a_s": timing.t_arrive_a_s,
        "t_arrive_b_s": timing.t_arrive_b_s,
        "t_early_s": timing.t_early_s,
        "t_late_s": timing.t_late_s,
        "delta_t_s": timing.delta_t_s,
        "t_read_s": timing.t_read_s,
        "tau_detach_s": timing.tau_detach_s,
        "gate_half_width_s": timing.gate_half_width_s,
        "jitter_sigma_s": timing.jitter_sigma_s,
        "gate_shape": timing.gate_shape,
        "split_a": timing.split_a,
        "split_b": timing.split_b,
        "shared_duration_s": timing.w_shared_duration_s,
        "integration_time_span_s": t_span,
        "integration_dt_s": dt,
    }

    return SolveResult(
        rho_out=rho,
        metrics=metrics,
        positivity_repaired=positivity_repaired,
        repair_count=repair_count,
        steps=n_steps,
        active_rates=max_rates,
        hamiltonian_audit=hamiltonian_audit,
        dissipator_audit=dissipator_audit,
        timing_audit=timing_audit,
    )


# ---------------------------------------------------------------------------
# Measurement map and timing-aware observation layer
# ---------------------------------------------------------------------------
def occupied_bloch_projector(theta: float, phi: float, sign: int) -> np.ndarray:
    nx = np.sin(theta) * np.cos(phi)
    ny = np.sin(theta) * np.sin(phi)
    nz = np.cos(theta)
    sigma_n = nx * SX_OCC + ny * SY_OCC + nz * SZ_OCC
    proj_occ = 0.5 * (POCC + float(sign) * sigma_n)
    return hermitize(proj_occ)


def measurement_effects(label: str, run_ctx: Mapping[str, Any], params: Mapping[str, Any]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    cfg = params["measurement"][label]
    controls = build_geometry_controls(run_ctx, params)
    theta = float(cfg.get("theta", 0.0)) + float(controls.delta_theta.get(label, 0.0))
    phi = float(cfg.get("phi", 0.0)) + float(controls.delta_phi.get(label, 0.0))
    eta = float(cfg.get("eta", 1.0))

    proj_plus = occupied_bloch_projector(theta, phi, +1)
    proj_minus = occupied_bloch_projector(theta, phi, -1)
    eff_plus = eta * proj_plus
    eff_minus = eta * proj_minus
    eff_zero = P0 + (1.0 - eta) * POCC
    return eff_plus, eff_minus, eff_zero


def probability(effect_a: np.ndarray, effect_b: np.ndarray, rho: np.ndarray) -> float:
    p = np.real_if_close(np.trace(kron(effect_a, effect_b) @ rho))
    return float(max(0.0, min(1.0, float(np.real(p)))))


def base_probabilities_for_setting(setting_pair: str, rho: np.ndarray, run_ctx: Mapping[str, Any], params: Mapping[str, Any]) -> Dict[str, float]:
    a_label, b_label = SETTING_LABELS[setting_pair]
    a_plus, a_minus, a_zero = measurement_effects(a_label, run_ctx, params)
    b_plus, b_minus, b_zero = measurement_effects(b_label, run_ctx, params)
    out = {
        "P_pp": probability(a_plus, b_plus, rho),
        "P_pm": probability(a_plus, b_minus, rho),
        "P_mp": probability(a_minus, b_plus, rho),
        "P_mm": probability(a_minus, b_minus, rho),
        "P_p0": probability(a_plus, b_zero, rho),
        "P_m0": probability(a_minus, b_zero, rho),
        "P_0p": probability(a_zero, b_plus, rho),
        "P_0m": probability(a_zero, b_minus, rho),
        "P_00": probability(a_zero, b_zero, rho),
    }
    out["P_sum_all"] = sum(out.values())
    out["P_coinc_all"] = out["P_pp"] + out["P_pm"] + out["P_mp"] + out["P_mm"]
    if out["P_coinc_all"] > EPS:
        out["E_cond_base"] = (
            out["P_pp"] + out["P_mm"] - out["P_pm"] - out["P_mp"]
        ) / out["P_coinc_all"]
    else:
        out["E_cond_base"] = float("nan")
    return out


def acceptance_probability(delta_t_s: float, gate_half_width_s: float, jitter_sigma_s: float, gate_shape: str) -> float:
    half = max(float(gate_half_width_s), 0.0)
    sigma = max(float(jitter_sigma_s), 0.0)
    shape = str(gate_shape).lower().strip()
    dt = float(delta_t_s)

    if sigma <= 0.0 or shape == "hard":
        return 1.0 if abs(dt) <= half else 0.0

    # Gaussian-jitter-smeared hard gate:
    # P(|dt + eps| <= half), eps ~ N(0, sigma^2)
    z_hi = (half - dt) / (sigma * SQRT2)
    z_lo = (-half - dt) / (sigma * SQRT2)
    prob = 0.5 * (math.erf(z_hi) - math.erf(z_lo))
    return float(max(0.0, min(1.0, prob)))


def timing_observed_probabilities(setting_pair: str, base: Mapping[str, float], timing: TimingControls) -> Dict[str, float]:
    G = acceptance_probability(timing.delta_t_s, timing.gate_half_width_s, timing.jitter_sigma_s, timing.gate_shape)
    miss = 1.0 - G
    s_a = timing.split_a
    s_b = timing.split_b

    out = {
        "P_pp": G * float(base["P_pp"]),
        "P_pm": G * float(base["P_pm"]),
        "P_mp": G * float(base["P_mp"]),
        "P_mm": G * float(base["P_mm"]),
        "P_p0": float(base["P_p0"]) + s_a * miss * (float(base["P_pp"]) + float(base["P_pm"])),
        "P_m0": float(base["P_m0"]) + s_a * miss * (float(base["P_mp"]) + float(base["P_mm"])),
        "P_0p": float(base["P_0p"]) + s_b * miss * (float(base["P_pp"]) + float(base["P_mp"])),
        "P_0m": float(base["P_0m"]) + s_b * miss * (float(base["P_pm"]) + float(base["P_mm"])),
        "P_00": float(base["P_00"]),
        "gate_acceptance": G,
        "gate_reject": miss,
    }
    out["P_sum_all"] = (
        out["P_pp"] + out["P_pm"] + out["P_mp"] + out["P_mm"]
        + out["P_p0"] + out["P_m0"] + out["P_0p"] + out["P_0m"] + out["P_00"]
    )
    out["P_coinc_acc"] = out["P_pp"] + out["P_pm"] + out["P_mp"] + out["P_mm"]
    if out["P_coinc_acc"] > EPS:
        out["E_cond_obs"] = (
            out["P_pp"] + out["P_mm"] - out["P_pm"] - out["P_mp"]
        ) / out["P_coinc_acc"]
    else:
        out["E_cond_obs"] = float("nan")
    return out


def measurement_audit(setting_pair: str, run_ctx: Mapping[str, Any], params: Mapping[str, Any]) -> Dict[str, Any]:
    controls = build_geometry_controls(run_ctx, params)
    a_label, b_label = SETTING_LABELS[setting_pair]

    def audit_one(label: str) -> Dict[str, Any]:
        cfg = params["measurement"][label]
        return {
            "setting": label,
            "theta_nom": float(cfg.get("theta", 0.0)),
            "phi_nom": float(cfg.get("phi", 0.0)),
            "theta_eff": float(cfg.get("theta", 0.0)) + float(controls.delta_theta.get(label, 0.0)),
            "phi_eff": float(cfg.get("phi", 0.0)) + float(controls.delta_phi.get(label, 0.0)),
            "eta": float(cfg.get("eta", 1.0)),
        }

    return {"alice": audit_one(a_label), "bob": audit_one(b_label)}


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def compute_entanglement_bell_probabilities(run_ctx: Mapping[str, Any], params: Optional[Mapping[str, Any]] = None) -> Dict[str, Any]:
    merged = deep_merge(DEFAULT_PARAMS, params or {})
    param_hash, declared_hash, computed_hash = resolve_locked_param_hash(merged)

    setting_outputs: Dict[str, Dict[str, float]] = {}
    state_audit: Dict[str, Any] = {
        "provider_label": PROVIDER_LABEL,
        "run_id": run_ctx.get("run_id"),
        "window": run_ctx.get("window"),
        "per_setting": {},
    }

    any_repair = False
    repair_count_total = 0
    steps_total = 0
    max_rates_by_setting: Dict[str, Dict[str, float]] = {}
    gate_acceptance_by_setting: Dict[str, float] = {}

    for setting_pair in ["00", "01", "10", "11"]:
        timing = build_timing_controls(setting_pair, run_ctx, merged)
        result = integrate_density_matrix(setting_pair, run_ctx, merged)
        base = base_probabilities_for_setting(setting_pair, result.rho_out, run_ctx, merged)
        probs = timing_observed_probabilities(setting_pair, base, timing)
        setting_outputs[setting_pair] = probs
        gate_acceptance_by_setting[setting_pair] = float(probs["gate_acceptance"])

        entry = dict(result.metrics)
        entry["hamiltonian"] = result.hamiltonian_audit
        entry["dissipators"] = result.dissipator_audit
        entry["measurement"] = measurement_audit(setting_pair, run_ctx, merged)
        entry["timing"] = result.timing_audit
        entry["base_probabilities"] = {k: float(base[k]) for k in ["P_pp", "P_pm", "P_mp", "P_mm", "P_p0", "P_m0", "P_0p", "P_0m", "P_00", "P_sum_all", "P_coinc_all"]}
        entry["observed_probabilities"] = {k: float(probs[k]) for k in ["P_pp", "P_pm", "P_mp", "P_mm", "P_p0", "P_m0", "P_0p", "P_0m", "P_00", "P_sum_all", "P_coinc_acc", "gate_acceptance", "gate_reject"]}
        state_audit["per_setting"][setting_pair] = entry
        max_rates_by_setting[setting_pair] = result.active_rates
        any_repair = any_repair or result.positivity_repaired
        repair_count_total += result.repair_count
        steps_total += result.steps

    counts = run_ctx.get("settings_counts", {}) or {}
    nab = read_setting_count(counts, "00", 1.0)
    nabp = read_setting_count(counts, "01", 1.0)
    napb = read_setting_count(counts, "10", 1.0)
    napbp = read_setting_count(counts, "11", 1.0)

    j_prob = (
        setting_outputs["00"]["P_pp"]
        - setting_outputs["01"]["P_p0"]
        - setting_outputs["10"]["P_0p"]
        - setting_outputs["11"]["P_pp"]
    )
    j_count = (
        nab * setting_outputs["00"]["P_pp"]
        - nabp * setting_outputs["01"]["P_p0"]
        - napb * setting_outputs["10"]["P_0p"]
        - napbp * setting_outputs["11"]["P_pp"]
    )

    e00 = setting_outputs["00"]["E_cond_obs"]
    e01 = setting_outputs["01"]["E_cond_obs"]
    e10 = setting_outputs["10"]["E_cond_obs"]
    e11 = setting_outputs["11"]["E_cond_obs"]
    s_model = float("nan") if any(np.isnan(v) for v in [e00, e01, e10, e11]) else float(e00 + e01 + e10 - e11)

    min_eigs = [state_audit["per_setting"][k]["min_eigenvalue"] for k in ["00", "01", "10", "11"]]
    trace_errors = [state_audit["per_setting"][k]["trace_error"] for k in ["00", "01", "10", "11"]]
    herm_errors = [state_audit["per_setting"][k]["hermiticity_error"] for k in ["00", "01", "10", "11"]]

    telemetry = {
        "provider_label": PROVIDER_LABEL,
        "locked_param_hash": param_hash,
        "declared_locked_param_hash": declared_hash,
        "computed_locked_param_hash": computed_hash,
        "hash_verified": bool(declared_hash is None or declared_hash == computed_hash),
        "solver_step_count": int(steps_total),
        "positivity_repair_needed": bool(any_repair),
        "positivity_repair_count": int(repair_count_total),
        "final_trace_error": float(max(trace_errors)),
        "final_min_eigenvalue": float(min(min_eigs)),
        "final_hermiticity_error": float(max(herm_errors)),
        "max_active_dissipator_rates": max_rates_by_setting,
        "gate_acceptance_by_setting": gate_acceptance_by_setting,
        "no_target_run_fit": bool(merged.get("no_target_run_fit", False)),
        "no_observed_probability_injection": True,
        "state_dimension": 9,
        "dynamic_time_model": True,
        "run_id": run_ctx.get("run_id"),
        "window": run_ctx.get("window"),
    }

    return {
        "P_pp": {k: setting_outputs[k]["P_pp"] for k in ["00", "01", "10", "11"]},
        "P_pm": {k: setting_outputs[k]["P_pm"] for k in ["00", "01", "10", "11"]},
        "P_mp": {k: setting_outputs[k]["P_mp"] for k in ["00", "01", "10", "11"]},
        "P_mm": {k: setting_outputs[k]["P_mm"] for k in ["00", "01", "10", "11"]},
        "P_p0": {k: setting_outputs[k]["P_p0"] for k in ["00", "01", "10", "11"]},
        "P_m0": {k: setting_outputs[k]["P_m0"] for k in ["00", "01", "10", "11"]},
        "P_0p": {k: setting_outputs[k]["P_0p"] for k in ["00", "01", "10", "11"]},
        "P_0m": {k: setting_outputs[k]["P_0m"] for k in ["00", "01", "10", "11"]},
        "P_00": {k: setting_outputs[k]["P_00"] for k in ["00", "01", "10", "11"]},
        "P_coinc_acc": {k: setting_outputs[k]["P_coinc_acc"] for k in ["00", "01", "10", "11"]},
        "gate_acceptance": {k: setting_outputs[k]["gate_acceptance"] for k in ["00", "01", "10", "11"]},
        "E_model_cond": {k: setting_outputs[k]["E_cond_obs"] for k in ["00", "01", "10", "11"]},
        "J_model_prob": float(j_prob),
        "J_model_count": float(j_count),
        "S_model_cond": s_model,
        "__state_audit__": state_audit,
        "__telemetry__": telemetry,
        "__provider_label__": PROVIDER_LABEL,
    }


compute_bell_probabilities = compute_entanglement_bell_probabilities


def load_json(path: Optional[str]) -> Dict[str, Any]:
    if not path:
        return {}
    return json.loads(Path(path).read_text(encoding="utf-8"))


def cli() -> None:
    ap = argparse.ArgumentParser(description="Dynamic-time full-reset entanglement Bell forward model (9x9 qutrit-pair state)")
    ap.add_argument("--run_ctx_json", help="Path to run_ctx JSON file")
    ap.add_argument("--params_json", help="Path to params JSON file")
    ap.add_argument("--out_json", help="Write model output JSON here")
    ap.add_argument("--print_summary", action="store_true", help="Print compact summary to stdout")
    args = ap.parse_args()

    run_ctx = load_json(args.run_ctx_json)
    params = load_json(args.params_json)
    result = compute_entanglement_bell_probabilities(run_ctx, params)

    if args.out_json:
        out_path = Path(args.out_json)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(canonicalize_for_hash(result), indent=2), encoding="utf-8")

    if args.print_summary or not args.out_json:
        summary = {
            "provider": result["__provider_label__"],
            "J_model_prob": result["J_model_prob"],
            "J_model_count": result["J_model_count"],
            "S_model_cond": result["S_model_cond"],
            "locked_param_hash": result["__telemetry__"]["locked_param_hash"],
            "state_dimension": result["__telemetry__"]["state_dimension"],
            "dynamic_time_model": result["__telemetry__"]["dynamic_time_model"],
            "gate_acceptance": result["gate_acceptance"],
            "positivity_repair_needed": result["__telemetry__"]["positivity_repair_needed"],
        }
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    cli()
