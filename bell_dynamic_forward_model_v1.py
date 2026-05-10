from __future__ import annotations

"""
No-fit first-principles Bell forward-model scaffold for the entanglement sector.

This module implements the v1 contract from `paper/bell_first_principles_spec_v1.md`:
- two-qubit density-matrix state
- GKSL/Lindblad-style evolution skeleton
- explicit H0 / H_couple / H_bias decomposition
- locked dissipator channels
- model-generated Bell probability map

It does not read observed Bell probabilities and does not perform target-run fitting.
"""

import argparse
import copy
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Tuple

import numpy as np


PROVIDER_LABEL = "BELL_FIRSTPRINCIPLES_V1"
EPS = 1e-12

# ---------------------------------------------------------------------------
# Linear algebra primitives
# ---------------------------------------------------------------------------
I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
SP = np.array([[0, 1], [0, 0]], dtype=complex)
SM = np.array([[0, 0], [1, 0]], dtype=complex)

BASIS_KETS = {
    "00": np.array([[1.0], [0.0], [0.0], [0.0]], dtype=complex),
    "01": np.array([[0.0], [1.0], [0.0], [0.0]], dtype=complex),
    "10": np.array([[0.0], [0.0], [1.0], [0.0]], dtype=complex),
    "11": np.array([[0.0], [0.0], [0.0], [1.0]], dtype=complex),
}


def kron(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.kron(a, b)


def projector(ket: np.ndarray) -> np.ndarray:
    return ket @ ket.conj().T


def commutator(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a @ b - b @ a


def anticommutator(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a @ b + b @ a


def hermitize(rho: np.ndarray) -> np.ndarray:
    return 0.5 * (rho + rho.conj().T)


def normalize_trace(rho: np.ndarray) -> np.ndarray:
    tr = np.trace(rho)
    if abs(tr) < EPS:
        return np.eye(rho.shape[0], dtype=complex) / rho.shape[0]
    return rho / tr


def min_eigenvalue(rho: np.ndarray) -> float:
    vals = np.linalg.eigvalsh(hermitize(rho))
    return float(np.min(vals.real))


def state_metrics(rho: np.ndarray) -> Dict[str, Any]:
    rho_h = hermitize(rho)
    vals = np.linalg.eigvalsh(rho_h)
    trace_val = np.trace(rho)
    return {
        "trace_real": float(np.real(trace_val)),
        "trace_imag": float(np.imag(trace_val)),
        "trace_error": float(abs(trace_val - 1.0)),
        "min_eigenvalue": float(np.min(vals.real)),
        "max_eigenvalue": float(np.max(vals.real)),
        "hermiticity_error": float(np.max(np.abs(rho - rho.conj().T))),
        "purity": float(np.real(np.trace(rho_h @ rho_h))),
        "eigenvalues": [float(v.real) for v in vals],
    }


def matrix_fro_norm(a: np.ndarray) -> float:
    return float(np.linalg.norm(a))


def positivity_project(rho: np.ndarray) -> np.ndarray:
    rho_h = hermitize(rho)
    vals, vecs = np.linalg.eigh(rho_h)
    vals = np.clip(vals.real, 0.0, None)
    if float(np.sum(vals)) < EPS:
        rho_p = np.eye(rho.shape[0], dtype=complex) / rho.shape[0]
    else:
        rho_p = (vecs * vals) @ vecs.conj().T
        rho_p = normalize_trace(rho_p)
    return hermitize(rho_p)


# ---------------------------------------------------------------------------
# Parameter defaults and canonicalization
# ---------------------------------------------------------------------------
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


DEFAULT_PARAMS: Dict[str, Any] = {
    "version": "bell_dynamic_forward_model_v1",
    "creation_note": "Scaffold-only embedded defaults for local smoke runs; not a locked paper-facing parameter file.",
    "no_target_run_fit": True,
    "solver": {
        "n_steps": 256,
        "lambda_max": 1.0,
        "integrator": "rk4",
        "project_every": 8,
        "positivity_tol": 1e-10,
    },
    "source_state": {
        "family": "psi_minus",
        "mixing_visibility": 0.94,
        "alpha": np.pi / 4.0,
        "phase": 0.0,
    },
    "hamiltonian": {
        "omega_a": 0.25,
        "omega_b": 0.27,
        "couplings": {
            "xx": 0.85,
            "yy": 0.75,
            "zz": 0.10,
        },
        "bias": {
            "a": 0.015,
            "ap": -0.015,
            "b": 0.012,
            "bp": -0.012,
        },
        "external_map": {
            "gap_norm": 1.0,
            "spread_norm": 1.0,
            "gap_coupling_shift": 0.08,
            "spread_coupling_shift": -0.05,
            "common_phase_slope": 0.0,
        },
    },
    "dissipators": {
        "dephasing": {"gamma_a": 0.035, "gamma_b": 0.035},
        "amplitude_damping": {"gamma_a": 0.018, "gamma_b": 0.018},
        "common_memory": {"gamma": 0.008},
        "external_map": {
            "gap_norm": 1.0,
            "spread_norm": 1.0,
            "dephasing_boost": 0.15,
            "amplitude_boost": 0.08,
            "memory_boost": 0.12,
        },
    },
    "measurement": {
        "a": {"theta": 0.0, "phi": 0.0, "eta": 0.86},
        "ap": {"theta": np.pi / 2.0, "phi": 0.0, "eta": 0.86},
        "b": {"theta": np.pi / 4.0, "phi": 0.0, "eta": 0.86},
        "bp": {"theta": -np.pi / 4.0, "phi": 0.0, "eta": 0.86},
    },
}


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


HASH_FIELDS = {"locked_param_hash", "sha256"}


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
    declared_hash = None
    for key in ("locked_param_hash", "sha256"):
        value = params.get(key)
        if value is not None:
            declared_hash = str(value)
            break

    computed_hash = compute_locked_param_hash(params)
    if declared_hash is not None and declared_hash != computed_hash:
        raise ValueError(
            "Declared locked parameter hash does not match the computed SHA-256 for the supplied parameter payload."
        )
    return (declared_hash or computed_hash), declared_hash, computed_hash


# ---------------------------------------------------------------------------
# External metadata mapping (allowed non-target-fitted inputs)
# ---------------------------------------------------------------------------
def _first_present(mapping: Mapping[str, Any], keys: Iterable[str], default: float = 0.0) -> float:
    for key in keys:
        if key in mapping and mapping[key] is not None:
            try:
                return float(mapping[key])
            except Exception:
                pass
    return float(default)


@dataclass
class ExternalControls:
    gap_center_z: float
    gap_spread_z: float
    setting_pair: str


def build_external_controls(run_ctx: Mapping[str, Any], params: Mapping[str, Any]) -> ExternalControls:
    gap_meta = run_ctx.get("gap_metadata", {}) or {}
    h_map = params["hamiltonian"]["external_map"]
    d_map = params["dissipators"]["external_map"]
    gap_norm = max(float(h_map.get("gap_norm", d_map.get("gap_norm", 1.0))), EPS)
    spread_norm = max(float(h_map.get("spread_norm", d_map.get("spread_norm", 1.0))), EPS)
    gap_center = _first_present(gap_meta, ["gap_center", "coincidence_gap_center", "center", "mean_gap"], 0.0)
    gap_spread = _first_present(gap_meta, ["gap_spread", "coincidence_gap_spread", "spread", "std_gap"], 0.0)
    setting_pair = str(run_ctx.get("setting_pair", "00"))
    return ExternalControls(
        gap_center_z=float(np.tanh(gap_center / gap_norm)),
        gap_spread_z=float(np.tanh(gap_spread / spread_norm)),
        setting_pair=setting_pair,
    )


# ---------------------------------------------------------------------------
# Model construction
# ---------------------------------------------------------------------------
def build_initial_state(params: Mapping[str, Any]) -> np.ndarray:
    cfg = params["source_state"]
    family = str(cfg.get("family", "psi_minus")).lower()
    alpha = float(cfg.get("alpha", np.pi / 4.0))
    phase = float(cfg.get("phase", 0.0))
    visibility = float(cfg.get("mixing_visibility", 1.0))

    if family == "psi_minus":
        ket = np.cos(alpha) * BASIS_KETS["01"] - np.exp(1j * phase) * np.sin(alpha) * BASIS_KETS["10"]
    elif family == "psi_plus":
        ket = np.cos(alpha) * BASIS_KETS["01"] + np.exp(1j * phase) * np.sin(alpha) * BASIS_KETS["10"]
    elif family == "phi_plus":
        ket = np.cos(alpha) * BASIS_KETS["00"] + np.exp(1j * phase) * np.sin(alpha) * BASIS_KETS["11"]
    elif family == "phi_minus":
        ket = np.cos(alpha) * BASIS_KETS["00"] - np.exp(1j * phase) * np.sin(alpha) * BASIS_KETS["11"]
    else:
        raise ValueError(f"Unsupported source_state.family: {family}")

    ket = ket / np.linalg.norm(ket)
    pure = projector(ket)
    mixed = np.eye(4, dtype=complex) / 4.0
    rho0 = visibility * pure + (1.0 - visibility) * mixed
    return positivity_project(rho0)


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


def read_setting_count(counts: Mapping[str, Any], setting_pair: str, default: float = 1.0) -> float:
    aliases = COUNT_KEY_ALIASES[setting_pair]
    for key in aliases:
        if key in counts and counts[key] is not None:
            return float(counts[key])
    return float(default)


@dataclass
class HamiltonianPieces:
    H0: np.ndarray
    H_couple: np.ndarray
    H_bias: np.ndarray
    coupling_envelope: float


def build_hamiltonian_components(
    lam: float,
    setting_pair: str,
    controls: ExternalControls,
    params: Mapping[str, Any],
) -> HamiltonianPieces:
    hcfg = params["hamiltonian"]
    omega_a = float(hcfg["omega_a"])
    omega_b = float(hcfg["omega_b"])
    cpl = hcfg["couplings"]
    bias = hcfg["bias"]
    x_label, y_label = SETTING_LABELS.get(setting_pair, ("a", "b"))

    h0 = 0.5 * omega_a * kron(SZ, I2) + 0.5 * omega_b * kron(I2, SZ)
    h_couple = (
        float(cpl.get("xx", 0.0)) * kron(SX, SX)
        + float(cpl.get("yy", 0.0)) * kron(SY, SY)
        + float(cpl.get("zz", 0.0)) * kron(SZ, SZ)
    )

    ext = hcfg.get("external_map", {})
    gap_shift = float(ext.get("gap_coupling_shift", 0.0)) * controls.gap_center_z
    spread_shift = float(ext.get("spread_coupling_shift", 0.0)) * controls.gap_spread_z
    phase_slope = float(ext.get("common_phase_slope", 0.0))
    envelope = 1.0 + gap_shift + spread_shift + phase_slope * (2.0 * lam - 1.0)

    h_bias = (
        float(bias.get(x_label, 0.0)) * kron(SZ, I2)
        + float(bias.get(y_label, 0.0)) * kron(I2, SZ)
    )
    return HamiltonianPieces(
        H0=hermitize(h0),
        H_couple=hermitize(h_couple),
        H_bias=hermitize(h_bias),
        coupling_envelope=float(envelope),
    )


def build_hamiltonian(lam: float, setting_pair: str, controls: ExternalControls, params: Mapping[str, Any]) -> np.ndarray:
    pieces = build_hamiltonian_components(lam, setting_pair, controls, params)
    return hermitize(pieces.H0 + pieces.coupling_envelope * pieces.H_couple + pieces.H_bias)


LINDLAD_BASES = {
    "dephasing_a": kron(SZ, I2),
    "dephasing_b": kron(I2, SZ),
    "amplitude_a": kron(SM, I2),
    "amplitude_b": kron(I2, SM),
    "common_memory": (kron(SZ, I2) + kron(I2, SZ)) / np.sqrt(2.0),
}


def active_dissipators(controls: ExternalControls, params: Mapping[str, Any]) -> List[Tuple[str, float, np.ndarray]]:
    dcfg = params["dissipators"]
    ext = dcfg.get("external_map", {})
    rates = {
        "dephasing_a": float(dcfg["dephasing"]["gamma_a"]),
        "dephasing_b": float(dcfg["dephasing"]["gamma_b"]),
        "amplitude_a": float(dcfg["amplitude_damping"]["gamma_a"]),
        "amplitude_b": float(dcfg["amplitude_damping"]["gamma_b"]),
        "common_memory": float(dcfg["common_memory"]["gamma"]),
    }

    deph_boost = 1.0 + float(ext.get("dephasing_boost", 0.0)) * (controls.gap_center_z + controls.gap_spread_z)
    amp_boost = 1.0 + float(ext.get("amplitude_boost", 0.0)) * controls.gap_spread_z
    mem_boost = 1.0 + float(ext.get("memory_boost", 0.0)) * controls.gap_center_z

    rates["dephasing_a"] = max(0.0, rates["dephasing_a"] * deph_boost)
    rates["dephasing_b"] = max(0.0, rates["dephasing_b"] * deph_boost)
    rates["amplitude_a"] = max(0.0, rates["amplitude_a"] * amp_boost)
    rates["amplitude_b"] = max(0.0, rates["amplitude_b"] * amp_boost)
    rates["common_memory"] = max(0.0, rates["common_memory"] * mem_boost)

    out = []
    for name, gamma in rates.items():
        if gamma > 0.0:
            out.append((name, gamma, LINDLAD_BASES[name]))
    return out


# ---------------------------------------------------------------------------
# Solver
# ---------------------------------------------------------------------------
def lindblad_term(rho: np.ndarray, dissipators: List[Tuple[str, float, np.ndarray]]) -> np.ndarray:
    total = np.zeros_like(rho, dtype=complex)
    for _, gamma, L in dissipators:
        ld = L.conj().T
        total += gamma * (L @ rho @ ld - 0.5 * anticommutator(ld @ L, rho))
    return total


def master_rhs(rho: np.ndarray, lam: float, setting_pair: str, controls: ExternalControls, params: Mapping[str, Any]) -> np.ndarray:
    H = build_hamiltonian(lam, setting_pair, controls, params)
    diss = active_dissipators(controls, params)
    return -1j * commutator(H, rho) + lindblad_term(rho, diss)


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



def integrate_density_matrix(setting_pair: str, run_ctx: Mapping[str, Any], params: Mapping[str, Any]) -> SolveResult:
    solver = params["solver"]
    n_steps = int(solver["n_steps"])
    lam_max = float(solver["lambda_max"])
    project_every = int(solver.get("project_every", 0))
    positivity_tol = float(solver.get("positivity_tol", 1e-10))
    dlam = lam_max / max(n_steps, 1)

    controls = build_external_controls({**run_ctx, "setting_pair": setting_pair}, params)
    rho = build_initial_state(params)
    positivity_repaired = False
    repair_count = 0

    for step in range(n_steps):
        lam = step * dlam
        k1 = master_rhs(rho, lam, setting_pair, controls, params)
        k2 = master_rhs(rho + 0.5 * dlam * k1, lam + 0.5 * dlam, setting_pair, controls, params)
        k3 = master_rhs(rho + 0.5 * dlam * k2, lam + 0.5 * dlam, setting_pair, controls, params)
        k4 = master_rhs(rho + dlam * k3, lam + dlam, setting_pair, controls, params)
        rho = rho + (dlam / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        rho = hermitize(rho)

        needs_repair = False
        if project_every > 0 and ((step + 1) % project_every == 0):
            needs_repair = True
        if min_eigenvalue(rho) < -positivity_tol:
            needs_repair = True
        if needs_repair:
            rho = positivity_project(rho)
            positivity_repaired = True
            repair_count += 1

    rho = positivity_project(rho)
    if repair_count > 0:
        positivity_repaired = True

    diss = active_dissipators(controls, params)
    active_rates = {name: float(gamma) for name, gamma, _ in diss}
    x_label, y_label = SETTING_LABELS.get(setting_pair, ("a", "b"))
    pieces = build_hamiltonian_components(lam_max, setting_pair, controls, params)
    hamiltonian_audit = {
        "setting_labels": {"alice": x_label, "bob": y_label},
        "H0_fro_norm": matrix_fro_norm(pieces.H0),
        "H_couple_fro_norm": matrix_fro_norm(pieces.H_couple),
        "H_couple_effective_fro_norm": matrix_fro_norm(pieces.coupling_envelope * pieces.H_couple),
        "H_bias_fro_norm": matrix_fro_norm(pieces.H_bias),
        "coupling_envelope_final": float(pieces.coupling_envelope),
    }
    dissipator_audit = {
        "locked_channels": [name for name, _, _ in diss],
        "active_rates": active_rates,
    }
    metrics = state_metrics(rho)
    metrics.update(
        {
            "setting_pair": setting_pair,
            "gap_center_z": controls.gap_center_z,
            "gap_spread_z": controls.gap_spread_z,
        }
    )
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
def bloch_projector(theta: float, phi: float, sign: int = +1) -> np.ndarray:
    nx = np.sin(theta) * np.cos(phi)
    ny = np.sin(theta) * np.sin(phi)
    nz = np.cos(theta)
    sigma_n = nx * SX + ny * SY + nz * SZ
    return 0.5 * (I2 + float(sign) * sigma_n)



def measurement_effect(setting_cfg: Mapping[str, Any]) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    theta = float(setting_cfg.get("theta", 0.0))
    phi = float(setting_cfg.get("phi", 0.0))
    eta = float(setting_cfg.get("eta", 1.0))
    proj_plus = bloch_projector(theta, phi, +1)
    proj_minus = bloch_projector(theta, phi, -1)
    m_plus = eta * proj_plus
    m_zero = I2 - m_plus
    return m_plus, m_zero, proj_plus, proj_minus



def measurement_audit(setting_pair: str, params: Mapping[str, Any]) -> Dict[str, Any]:
    x_label, y_label = SETTING_LABELS[setting_pair]

    def audit_one(label: str) -> Dict[str, Any]:
        cfg = params["measurement"][label]
        return {
            "setting": label,
            "theta": float(cfg.get("theta", 0.0)),
            "phi": float(cfg.get("phi", 0.0)),
            "eta": float(cfg.get("eta", 1.0)),
        }

    return {
        "alice": audit_one(x_label),
        "bob": audit_one(y_label),
    }


def probability(effect_a: np.ndarray, effect_b: np.ndarray, rho: np.ndarray) -> float:
    p = np.real_if_close(np.trace(kron(effect_a, effect_b) @ rho))
    return float(max(0.0, min(1.0, float(np.real(p)))))



def probabilities_for_setting(setting_pair: str, rho: np.ndarray, params: Mapping[str, Any]) -> Dict[str, float]:
    x_label, y_label = SETTING_LABELS[setting_pair]
    m_a_plus, m_a_zero, p_a_plus, p_a_minus = measurement_effect(params["measurement"][x_label])
    m_b_plus, m_b_zero, p_b_plus, p_b_minus = measurement_effect(params["measurement"][y_label])

    out = {
        "P_pp": probability(m_a_plus, m_b_plus, rho),
        "P_p0": probability(m_a_plus, m_b_zero, rho),
        "P_0p": probability(m_a_zero, m_b_plus, rho),
        "P_00": probability(m_a_zero, m_b_zero, rho),
        "P_proj_pp": probability(p_a_plus, p_b_plus, rho),
        "P_proj_pm": probability(p_a_plus, p_b_minus, rho),
        "P_proj_mp": probability(p_a_minus, p_b_plus, rho),
        "P_proj_mm": probability(p_a_minus, p_b_minus, rho),
    }
    # CHSH is retained as a secondary diagnostic on +/- projective outcomes.
    out["E"] = (
        out["P_proj_pp"]
        - out["P_proj_pm"]
        - out["P_proj_mp"]
        + out["P_proj_mm"]
    )
    out["prob_sum_povm"] = out["P_pp"] + out["P_p0"] + out["P_0p"] + out["P_00"]
    out["prob_sum_proj"] = out["P_proj_pp"] + out["P_proj_pm"] + out["P_proj_mp"] + out["P_proj_mm"]
    return out


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def compute_bell_probabilities(run_ctx: Mapping[str, Any], params: Optional[Mapping[str, Any]] = None) -> Dict[str, Any]:
    """
    Compute model-side Bell probabilities for all 2x2 setting pairs.

    Required/expected run_ctx fields:
      - run_id (optional string)
      - window (optional string)
      - settings_counts: dict with keys 00, 01, 10, 11 (optional but used for J_model_count)
      - gap_metadata: allowed non-target-fitted metadata

    The function does not read observed Bell probabilities and performs no target-run fitting.
    """
    merged_params = deep_merge(DEFAULT_PARAMS, params or {})
    param_hash, declared_hash, computed_hash = resolve_locked_param_hash(merged_params)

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
        result = integrate_density_matrix(setting_pair, run_ctx, merged_params)
        probs = probabilities_for_setting(setting_pair, result.rho_out, merged_params)
        setting_outputs[setting_pair] = probs
        setting_audit = dict(result.metrics)
        setting_audit["hamiltonian"] = result.hamiltonian_audit
        setting_audit["dissipators"] = result.dissipator_audit
        setting_audit["measurement"] = measurement_audit(setting_pair, merged_params)
        state_audit["per_setting"][setting_pair] = setting_audit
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
    s_model = (
        setting_outputs["00"]["E"]
        + setting_outputs["01"]["E"]
        + setting_outputs["10"]["E"]
        - setting_outputs["11"]["E"]
    )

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
        "no_target_run_fit": bool(merged_params.get("no_target_run_fit", False)),
        "no_observed_probability_injection": True,
        "run_id": run_ctx.get("run_id"),
        "window": run_ctx.get("window"),
    }

    out = {
        "P_pp": {k: setting_outputs[k]["P_pp"] for k in ["00", "01", "10", "11"]},
        "P_p0": {k: setting_outputs[k]["P_p0"] for k in ["00", "01", "10", "11"]},
        "P_0p": {k: setting_outputs[k]["P_0p"] for k in ["00", "01", "10", "11"]},
        "P_00": {k: setting_outputs[k]["P_00"] for k in ["00", "01", "10", "11"]},
        "P_proj_pp": {k: setting_outputs[k]["P_proj_pp"] for k in ["00", "01", "10", "11"]},
        "P_proj_pm": {k: setting_outputs[k]["P_proj_pm"] for k in ["00", "01", "10", "11"]},
        "P_proj_mp": {k: setting_outputs[k]["P_proj_mp"] for k in ["00", "01", "10", "11"]},
        "P_proj_mm": {k: setting_outputs[k]["P_proj_mm"] for k in ["00", "01", "10", "11"]},
        "E_model": {k: setting_outputs[k]["E"] for k in ["00", "01", "10", "11"]},
        "J_model_prob": float(j_prob),
        "J_model_count": float(j_count),
        "S_model": float(s_model),
        "__telemetry__": telemetry,
        "__state_audit__": state_audit,
        "__provider_label__": PROVIDER_LABEL,
    }
    return out


# ---------------------------------------------------------------------------
# Minimal CLI
# ---------------------------------------------------------------------------
def load_json(path: Optional[str]) -> Dict[str, Any]:
    if not path:
        return {}
    return json.loads(Path(path).read_text(encoding="utf-8"))



def cli() -> None:
    ap = argparse.ArgumentParser(description="First-principles dynamic Bell forward model v1")
    ap.add_argument("--run_ctx_json", help="Path to run_ctx JSON file")
    ap.add_argument("--params_json", help="Path to locked params JSON file")
    ap.add_argument("--out_json", help="Write model output JSON here")
    ap.add_argument("--print_summary", action="store_true", help="Print compact summary to stdout")
    args = ap.parse_args()

    run_ctx = load_json(args.run_ctx_json)
    params = load_json(args.params_json)
    try:
        result = compute_bell_probabilities(run_ctx, params)
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc

    if args.out_json:
        out_path = Path(args.out_json)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(canonicalize_for_hash(result), indent=2), encoding="utf-8")

    if args.print_summary or not args.out_json:
        summary = {
            "provider": result["__provider_label__"],
            "J_model_prob": result["J_model_prob"],
            "J_model_count": result["J_model_count"],
            "S_model": result["S_model"],
            "locked_param_hash": result["__telemetry__"]["locked_param_hash"],
            "positivity_repair_needed": result["__telemetry__"]["positivity_repair_needed"],
        }
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    cli()
