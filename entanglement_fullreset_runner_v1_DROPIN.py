from __future__ import annotations

"""
Full-reset Bell forward model for the entanglement sector.

Important honesty note:
- This file is a self-contained 9x9 GKSL Bell runner.
- It is written to be more model-faithful than the current two-qubit scaffold.
- It is NOT a validated physical closure yet.
- It does NOT fit to observed Bell data.
- It is designed so that no-click can arise dynamically through explicit |0> sectors.
"""

import argparse
import copy
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Tuple

import numpy as np

PROVIDER_LABEL = "ENTANGLEMENT_FULLRESET_MICROPHYSICS_V1_PRELOCK"
EPS = 1e-12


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
    "version": "entanglement_fullreset_v1_prelock",
    "creation_note": "Template defaults for smoke runs only. Not a locked real-data Bell parameter file.",
    "no_target_run_fit": True,
    "solver": {
        "n_steps": 256,
        "lambda_max": 1.0,
        "project_every": 8,
        "positivity_tol": 1e-10,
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
    psi_k = psi_k / np.linalg.norm(psi_k)
    rho_pure = projector(psi_k)

    rho_even = mix_even_weight * projector(PAIR_BASIS["uu"]) + (1.0 - mix_even_weight) * projector(PAIR_BASIS["dd"])
    rho_vac = projector(PAIR_BASIS["00"])

    rho0 = p_pure * rho_pure + p_mix * rho_even + p_vac * rho_vac
    return positivity_project(rho0)


# ---------------------------------------------------------------------------
# Hamiltonian and dissipators
# ---------------------------------------------------------------------------
@dataclass
class GeometryControls:
    q_plus: float
    q_cross: float
    delta_theta: Dict[str, float]
    delta_phi: Dict[str, float]


@dataclass
class HamiltonianPieces:
    H_loc: np.ndarray
    H_kiss: np.ndarray
    H_plane: np.ndarray
    H_shear: np.ndarray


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

    h_loc = 0.5 * omega_a * szA + 0.5 * omega_b * szB
    h_kiss = j_xy * (sxA @ sxB + syA @ syB) + j_z * (szA @ szB)
    h_plane = 0.5 * g_lp * (szA - szB)
    h_shear = 0.5 * (chi_plus * controls.q_plus + chi_cross * controls.q_cross) * (szA + szB)

    return HamiltonianPieces(
        H_loc=hermitize(h_loc),
        H_kiss=hermitize(h_kiss),
        H_plane=hermitize(h_plane),
        H_shear=hermitize(h_shear),
    )


def build_hamiltonian(controls: GeometryControls, params: Mapping[str, Any]) -> np.ndarray:
    pieces = build_hamiltonian_pieces(controls, params)
    return hermitize(pieces.H_loc + pieces.H_kiss + pieces.H_plane + pieces.H_shear)


def active_dissipators(params: Mapping[str, Any]) -> list[tuple[str, float, np.ndarray]]:
    dcfg = params["dissipators"]
    loss = dcfg["loss"]
    common = dcfg["common"]
    pair = dcfg["pair"]

    ops = {
        "loss_a_up": kron(A0_UP, I3),
        "loss_a_down": kron(A0_DN, I3),
        "loss_b_up": kron(I3, A0_UP),
        "loss_b_down": kron(I3, A0_DN),
        "common": kron(SZ_OCC, I3) + kron(I3, SZ_OCC),
        "pair": PAIR_BASIS["00"] @ ((PAIR_BASIS["ud"] - PAIR_BASIS["du"]) / np.sqrt(2.0)).conj().T,
    }
    rates = {
        "loss_a_up": float(loss.get("gamma_a_up", 0.0)),
        "loss_a_down": float(loss.get("gamma_a_down", 0.0)),
        "loss_b_up": float(loss.get("gamma_b_up", 0.0)),
        "loss_b_down": float(loss.get("gamma_b_down", 0.0)),
        "common": float(common.get("gamma_common", 0.0)),
        "pair": float(pair.get("gamma_pair", 0.0)),
    }
    out = []
    for name, gamma in rates.items():
        if gamma > 0.0:
            out.append((name, gamma, ops[name]))
    return out


def lindblad_term(rho: np.ndarray, dissipators: list[tuple[str, float, np.ndarray]]) -> np.ndarray:
    total = np.zeros_like(rho, dtype=complex)
    for _, gamma, L in dissipators:
        ld = L.conj().T
        total += gamma * (L @ rho @ ld - 0.5 * anticommutator(ld @ L, rho))
    return total


def master_rhs(rho: np.ndarray, controls: GeometryControls, params: Mapping[str, Any]) -> np.ndarray:
    H = build_hamiltonian(controls, params)
    diss = active_dissipators(params)
    return -1j * commutator(H, rho) + lindblad_term(rho, diss)


def integrate_density_matrix(setting_pair: str, run_ctx: Mapping[str, Any], params: Mapping[str, Any]) -> SolveResult:
    solver = params["solver"]
    n_steps = int(solver.get("n_steps", 256))
    lam_max = float(solver.get("lambda_max", 1.0))
    project_every = int(solver.get("project_every", 0))
    positivity_tol = float(solver.get("positivity_tol", 1e-10))
    dlam = lam_max / max(n_steps, 1)

    controls = build_geometry_controls({**run_ctx, "setting_pair": setting_pair}, params)
    rho = build_initial_state(params)
    positivity_repaired = False
    repair_count = 0

    for step in range(n_steps):
        k1 = master_rhs(rho, controls, params)
        k2 = master_rhs(rho + 0.5 * dlam * k1, controls, params)
        k3 = master_rhs(rho + 0.5 * dlam * k2, controls, params)
        k4 = master_rhs(rho + dlam * k3, controls, params)
        rho = rho + (dlam / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        rho = hermitize(rho)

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

    diss = active_dissipators(params)
    active_rates = {name: float(gamma) for name, gamma, _ in diss}
    pieces = build_hamiltonian_pieces(controls, params)
    metrics = state_metrics(rho)
    metrics.update({
        "setting_pair": setting_pair,
        "q_plus": float(controls.q_plus),
        "q_cross": float(controls.q_cross),
    })
    hamiltonian_audit = {
        "H_loc_fro_norm": matrix_fro_norm(pieces.H_loc),
        "H_kiss_fro_norm": matrix_fro_norm(pieces.H_kiss),
        "H_plane_fro_norm": matrix_fro_norm(pieces.H_plane),
        "H_shear_fro_norm": matrix_fro_norm(pieces.H_shear),
    }
    dissipator_audit = {
        "locked_channels": [name for name, _, _ in diss],
        "active_rates": active_rates,
    }
    return SolveResult(
        rho_out=rho,
        metrics=metrics,
        positivity_repaired=positivity_repaired,
        repair_count=repair_count,
        steps=n_steps,
        active_rates=active_rates,
        hamiltonian_audit=hamiltonian_audit,
        dissipator_audit=dissipator_audit,
    )


# ---------------------------------------------------------------------------
# Measurement map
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


def probabilities_for_setting(setting_pair: str, rho: np.ndarray, run_ctx: Mapping[str, Any], params: Mapping[str, Any]) -> Dict[str, float]:
    a_label, b_label = SETTING_LABELS[setting_pair]
    a_plus, a_minus, a_zero = measurement_effects(a_label, run_ctx, params)
    b_plus, b_minus, b_zero = measurement_effects(b_label, run_ctx, params)

    out = {
        "P_pp": probability(a_plus, b_plus, rho),
        "P_pm": probability(a_plus, b_minus, rho),
        "P_mp": probability(a_minus, b_plus, rho),
        "P_mm": probability(a_minus, b_minus, rho),
        "P_p0": probability(a_plus, b_zero, rho),
        "P_0p": probability(a_zero, b_plus, rho),
        "P_m0": probability(a_minus, b_zero, rho),
        "P_0m": probability(a_zero, b_minus, rho),
        "P_00": probability(a_zero, b_zero, rho),
    }
    out["P_coinc_occ"] = out["P_pp"] + out["P_pm"] + out["P_mp"] + out["P_mm"]
    if out["P_coinc_occ"] > EPS:
        out["E_cond"] = (
            out["P_pp"] + out["P_mm"] - out["P_pm"] - out["P_mp"]
        ) / out["P_coinc_occ"]
    else:
        out["E_cond"] = float("nan")
    out["prob_sum_main"] = out["P_pp"] + out["P_pm"] + out["P_mp"] + out["P_mm"] + out["P_p0"] + out["P_0p"] + out["P_00"]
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
    active_rates_by_setting: Dict[str, Dict[str, float]] = {}

    for setting_pair in ["00", "01", "10", "11"]:
        result = integrate_density_matrix(setting_pair, run_ctx, merged)
        probs = probabilities_for_setting(setting_pair, result.rho_out, run_ctx, merged)
        setting_outputs[setting_pair] = probs
        entry = dict(result.metrics)
        entry["hamiltonian"] = result.hamiltonian_audit
        entry["dissipators"] = result.dissipator_audit
        entry["measurement"] = measurement_audit(setting_pair, run_ctx, merged)
        state_audit["per_setting"][setting_pair] = entry
        active_rates_by_setting[setting_pair] = result.active_rates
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

    e00 = setting_outputs["00"]["E_cond"]
    e01 = setting_outputs["01"]["E_cond"]
    e10 = setting_outputs["10"]["E_cond"]
    e11 = setting_outputs["11"]["E_cond"]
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
        "active_dissipator_rates": active_rates_by_setting,
        "no_target_run_fit": bool(merged.get("no_target_run_fit", False)),
        "no_observed_probability_injection": True,
        "state_dimension": 9,
        "run_id": run_ctx.get("run_id"),
        "window": run_ctx.get("window"),
    }

    return {
        "P_pp": {k: setting_outputs[k]["P_pp"] for k in ["00", "01", "10", "11"]},
        "P_pm": {k: setting_outputs[k]["P_pm"] for k in ["00", "01", "10", "11"]},
        "P_mp": {k: setting_outputs[k]["P_mp"] for k in ["00", "01", "10", "11"]},
        "P_mm": {k: setting_outputs[k]["P_mm"] for k in ["00", "01", "10", "11"]},
        "P_p0": {k: setting_outputs[k]["P_p0"] for k in ["00", "01", "10", "11"]},
        "P_0p": {k: setting_outputs[k]["P_0p"] for k in ["00", "01", "10", "11"]},
        "P_00": {k: setting_outputs[k]["P_00"] for k in ["00", "01", "10", "11"]},
        "E_model_cond": {k: setting_outputs[k]["E_cond"] for k in ["00", "01", "10", "11"]},
        "P_coinc_occ": {k: setting_outputs[k]["P_coinc_occ"] for k in ["00", "01", "10", "11"]},
        "J_model_prob": float(j_prob),
        "J_model_count": float(j_count),
        "S_model_cond": s_model,
        "__state_audit__": state_audit,
        "__telemetry__": telemetry,
        "__provider_label__": PROVIDER_LABEL,
    }


# Backward-compatible alias in case the caller expects a generic Bell function name.
compute_bell_probabilities = compute_entanglement_bell_probabilities


def load_json(path: Optional[str]) -> Dict[str, Any]:
    if not path:
        return {}
    return json.loads(Path(path).read_text(encoding="utf-8"))


def cli() -> None:
    ap = argparse.ArgumentParser(description="Full-reset entanglement Bell forward model (9x9 qutrit-pair state)")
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
            "positivity_repair_needed": result["__telemetry__"]["positivity_repair_needed"],
        }
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    cli()
