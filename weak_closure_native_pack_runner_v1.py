#!/usr/bin/env python3
from __future__ import annotations

"""Scorer-compatible weak runner driven by the full-closure candidate core.

This is intentionally separate from the paper-canonical historical runner.
It keeps the same outer `--pack/--out` contract and emits the scorer-parsed
`Delta chi2 = chi2_SM - chi2_GEO = <float>` line, but the probability engine is
the dynamic density-matrix closure in `weak_full_closure_core_v1_DROPIN.py`.
"""

import argparse
import copy
import json
import math
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from nova_mastereq_forward_kernel_BREATH_THREAD_fixedbyclaude import (
    chi2_gauss_loose,
    safe_ratio,
    shift_bins,
)


def _ensure_mastereq_on_path() -> None:
    root = Path(__file__).resolve().parent
    integration_root = root / "integration_artifacts"
    if str(integration_root) not in sys.path:
        sys.path.insert(0, str(integration_root))


_ensure_mastereq_on_path()

from mastereq.weak_rate_kernel import compute_event_rates_rec, parse_rate_kernel  # noqa: E402
from mastereq.weak_rate_model import compute_sig_sm_from_pack_rate_model  # noqa: E402

from weak_full_closure_core_v1_DROPIN import (
    ClosureEnvironment,
    MatterProfile,
    OscillationParameters,
    SubstrateState,
    WeakClosureConfig,
    connection_from_substrate,
    decoherence_rates_from_substrate,
    h_geo_from_substrate,
    propagate_weak_closure,
    pure_flavor_density,
    substrate_rhs,
)
from weak_closure_native_rate_model_v1 import build_closure_native_rate_kernel


def _wrap_to_pi(x: float) -> float:
    return (x + math.pi) % (2.0 * math.pi) - math.pi


def _omega_geom(args: argparse.Namespace) -> float:
    if float(args.omega) != 0.0:
        return float(args.omega)
    if str(args.omega0_geom) == "fixed":
        return math.pi / max(float(args.L0_km), 1e-9)
    return 0.0


def _energy_scale(args: argparse.Namespace, energy_gev: float) -> float:
    x = float(energy_gev) / max(float(args.E0), 1e-9)
    return (x ** float(args.n)) * (1.0 + float(args.alpha) * (x - 1.0))


def _thread_gate_factor(L_km: float, args: argparse.Namespace, omega: float) -> float:
    mode = str(args.thread_gate_mode).lower()
    if mode in {"none", "off", "0", "false"}:
        return 1.0
    if float(args.thread_C) == 0.0 or omega == 0.0:
        return 1.0
    dphi = _wrap_to_pi(omega * float(L_km) - omega * float(args.L0_km))
    sigma_phi = max(1e-6, float(args.thread_gate_band) * max(abs(float(args.thread_gamma)), 1e-3))
    return math.exp(-0.5 * (dphi / sigma_phi) ** 2)


def _channel_weight(args: argparse.Namespace, channel_type: str) -> float:
    return float(args.thread_weight_app) if channel_type == "appearance" else float(args.thread_weight_dis)


def _build_environment(args: argparse.Namespace, *, channel_type: str, energy_gev: float) -> ClosureEnvironment:
    omega = _omega_geom(args)
    weight = _channel_weight(args, channel_type)
    e_scale = _energy_scale(args, energy_gev)
    sigma_L = max(1.0, abs(float(args.zeta)) * max(float(args.L0_km), 1.0))

    def drive_profile(L: float) -> float:
        if str(args.kernel) == "none":
            return 0.0
        window = math.exp(-0.5 * ((float(L) - float(args.L0_km)) / sigma_L) ** 2)
        base = math.sin(omega * float(L) + float(args.phi)) if omega != 0.0 else math.sin(float(args.phi))
        breath = 1.0 + float(args.breath_B) * math.cos(max(0.0, float(args.breath_w0)) * float(L))
        gate = _thread_gate_factor(float(L), args, omega)
        return e_scale * window * base * breath * gate * (1.0 + float(args.thread_C) * weight)

    def xi_target_profile(L: float) -> float:
        if str(args.kernel) == "none":
            return 1.0
        gate = _thread_gate_factor(float(L), args, omega)
        x = 1.0 - float(args.kappa_gate) * gate * math.cos(omega * float(L) + float(args.phi) + float(args.mu))
        return float(np.clip(x, -1.0, 1.5))

    return ClosureEnvironment(drive_profile=drive_profile, xi_target_profile=xi_target_profile)


def _theta23_from_sin2(sin2_theta23: float) -> float:
    return math.degrees(math.asin(math.sqrt(max(0.0, min(1.0, sin2_theta23)))))


def _build_geo_config(
    args: argparse.Namespace,
    *,
    energy_gev: float,
    matter_density_gcc: float,
    channel_type: str,
) -> WeakClosureConfig:
    geom_scale = (float(args.k_rt) / 180.0) * _energy_scale(args, energy_gev)
    # Historical `A` is an effective phase-scale knob. The closure-core needs a
    # Hamiltonian-scale coefficient, so we convert it to a perturbative
    # baseline-density by dividing by the characteristic baseline.
    amp = float(args.A) * geom_scale / max(float(args.L0_km), 1.0)
    amp_abs = max(abs(amp), 1e-6)
    weight = _channel_weight(args, channel_type)
    omega = _omega_geom(args)

    # Compatibility map from historical weak knobs into closure-core coefficients.
    osc = OscillationParameters(
        theta12=math.radians(float(args.theta12_deg)),
        theta13=math.radians(float(args.theta13_deg)),
        theta23=math.radians(float(args.theta23_deg)),
        delta_cp=math.radians(float(args.delta_cp_deg)),
        dm21=float(args.dm21_eV2),
        dm31=float(args.dm31_eV2),
    )
    cfg = WeakClosureConfig(
        osc=osc,
        matter=MatterProfile(density_gcc=matter_density_gcc, electron_fraction=float(args.Ye)),
        zeta=max(0.0, float(args.zeta)),
        omega0=max(1e-6, abs(float(args.breath_w0)) if float(args.breath_w0) > 0.0 else abs(omega)),
        drive_amplitude=amp,
        omega_lock=max(0.0, abs(float(args.thread_w0)) if float(args.thread_w0) > 0.0 else abs(omega)),
        delta_k_eb=omega * amp_abs,
        c_q=0.1 * amp_abs * (1.0 + abs(float(args.breath_B)) * (1.0 + weight)),
        c_p=0.05 * amp_abs * (1.0 + abs(float(args.breath_gamma))),
        c_phi=0.1 * amp_abs * (1.0 + abs(float(args.thread_C)) * (1.0 + weight)),
        c_chi=0.05 * amp_abs * (1.0 + abs(float(args.thread_gamma))),
        c_xi=0.05 * amp_abs * abs(float(args.eta)),
        ell_ord=max(1.0, float(args.T0) * max(float(args.L0_km), 1.0)),
        g2=amp * (1.0 + float(args.thread_C) * weight),
        g3=0.5 * amp * (1.0 + abs(float(args.alpha))),
        g5=amp * (1.0 + float(args.breath_B) * weight),
        g7=0.5 * amp * (1.0 + max(0.0, float(args.kappa_gate))),
        g8=0.25 * amp,
        gamma3_0=max(0.0, float(args.zeta) * abs(float(args.thread_gamma)) * amp_abs),
        gamma8_0=max(0.0, float(args.zeta) * abs(float(args.breath_gamma)) * amp_abs),
        gamma3_p2=max(0.0, abs(float(args.thread_gamma)) * amp_abs),
        gamma3_xi=max(0.0, abs(float(args.kappa_gate)) * amp_abs),
        gamma8_chi2=max(0.0, abs(float(args.breath_gamma)) * amp_abs),
        a2_conn=float(args.kappa_gate) * amp_abs,
        a5_conn=float(args.mu) * amp_abs,
        a8_conn=float(args.eta) * amp_abs,
        project_every_step=True,
    )
    if args.disable_dephasing:
        cfg.gamma3_0 = 0.0
        cfg.gamma8_0 = 0.0
        cfg.gamma3_p2 = 0.0
        cfg.gamma3_xi = 0.0
        cfg.gamma8_chi2 = 0.0
    return cfg


def _build_sm_config(geo_cfg: WeakClosureConfig) -> WeakClosureConfig:
    cfg = copy.deepcopy(geo_cfg)
    cfg.g2 = 0.0
    cfg.g3 = 0.0
    cfg.g5 = 0.0
    cfg.g7 = 0.0
    cfg.g8 = 0.0
    cfg.gamma3_0 = 0.0
    cfg.gamma8_0 = 0.0
    cfg.gamma3_p2 = 0.0
    cfg.gamma3_xi = 0.0
    cfg.gamma8_chi2 = 0.0
    cfg.a2_conn = 0.0
    cfg.a5_conn = 0.0
    cfg.a8_conn = 0.0
    return cfg


def _initial_substrate(args: argparse.Namespace, channel_type: str) -> SubstrateState:
    weight = _channel_weight(args, channel_type)
    sign = 1.0 if channel_type == "appearance" else -1.0
    return SubstrateState(
        q=0.0,
        p=0.0,
        phi_lock=float(args.phi),
        chi_eb=0.01 * sign * (1.0 + weight),
        xi_ord=float(np.clip(1.0 - 0.01 * abs(float(args.kappa_gate)), 0.0, 1.0)),
    )


def _probability_for_channel(result, channel_type: str) -> float:
    probs = result.probabilities()[-1]
    if channel_type == "appearance":
        return float(np.clip(probs[0], 0.0, 1.0))
    if channel_type == "disappearance":
        return float(np.clip(probs[1], 0.0, 1.0))
    raise ValueError(f"Unsupported channel type: {channel_type!r}")


def _run_closure_at_energy(
    *,
    energy_gev: float,
    L_km: float,
    args: argparse.Namespace,
    channel_type: str,
    matter_density: float,
):
    env_geo = _build_environment(args, channel_type=channel_type, energy_gev=float(energy_gev))
    cfg_geo = _build_geo_config(args, energy_gev=float(energy_gev), matter_density_gcc=matter_density, channel_type=channel_type)
    cfg_sm = _build_sm_config(cfg_geo)
    x0 = _initial_substrate(args, channel_type)
    L_grid = np.linspace(0.0, float(L_km), int(args.steps) + 1, dtype=float)
    rho0 = pure_flavor_density(1)

    res_sm = propagate_weak_closure(
        energy_gev=float(energy_gev),
        L_grid=L_grid,
        cfg=cfg_sm,
        x0=x0,
        rho0=rho0,
        env=ClosureEnvironment(drive_profile=lambda _L: 0.0, xi_target_profile=lambda _L: 1.0),
    )
    res_geo = propagate_weak_closure(
        energy_gev=float(energy_gev),
        L_grid=L_grid,
        cfg=cfg_geo,
        x0=x0,
        rho0=rho0,
        env=env_geo,
    )

    p_sm = _probability_for_channel(res_sm, channel_type)
    p_geo = _probability_for_channel(res_geo, channel_type)
    x_state_geo = SubstrateState.from_vector(res_geo.substrate_path[-1])
    gamma3_i, gamma8_i = decoherence_rates_from_substrate(x_state_geo, cfg_geo)
    dx_geo = substrate_rhs(float(L_km), res_geo.substrate_path[-1], cfg_geo, env_geo)
    A_geo = connection_from_substrate(dx_geo, cfg_geo)
    return {
        "P_sm": p_sm,
        "P_geo": p_geo,
        "gamma3_geo": gamma3_i,
        "gamma8_geo": gamma8_i,
        "A_norm_geo": float(np.linalg.norm(A_geo)),
        "q_geo": x_state_geo.q,
        "p_geo": x_state_geo.p,
        "chi_eb_geo": x_state_geo.chi_eb,
        "xi_ord_geo": x_state_geo.xi_ord,
    }


def _midpoint_grid(E_lo: float, E_hi: float, n: int) -> np.ndarray:
    n = max(int(n), 3)
    width = float(E_hi) - float(E_lo)
    step = width / float(n)
    return float(E_lo) + (np.arange(n, dtype=float) + 0.5) * step


def _bin_averaged_probabilities(
    *,
    E_lo: float,
    E_hi: float,
    L_km: float,
    args: argparse.Namespace,
    channel_type: str,
    matter_density: float,
) -> tuple[float, float]:
    E_true = _midpoint_grid(float(E_lo), float(E_hi), int(args.true_energy_substeps))
    p_sm = np.zeros_like(E_true, dtype=float)
    p_geo = np.zeros_like(E_true, dtype=float)
    for i, e in enumerate(E_true):
        out = _run_closure_at_energy(
            energy_gev=float(e),
            L_km=L_km,
            args=args,
            channel_type=channel_type,
            matter_density=matter_density,
        )
        p_sm[i] = float(out["P_sm"])
        p_geo[i] = float(out["P_geo"])
    return float(np.mean(p_sm)), float(np.mean(p_geo))


def _build_bootstrap_rate_kernel(
    *,
    E_lo: np.ndarray,
    E_hi: np.ndarray,
    N_noosc_eff: np.ndarray,
    true_subbins_per_reco: int,
) -> dict[str, object]:
    true_lo: list[float] = []
    true_hi: list[float] = []
    flux_y: list[float] = []
    row_idx: list[int] = []
    col_idx: list[int] = []
    val: list[float] = []

    n_sub = max(int(true_subbins_per_reco), 2)
    col = 0
    for i in range(len(E_lo)):
        lo = float(E_lo[i])
        hi = float(E_hi[i])
        width = max(hi - lo, 1e-12)
        density = float(N_noosc_eff[i]) / width
        edges = np.linspace(lo, hi, n_sub + 1, dtype=float)
        for j in range(n_sub):
            true_lo.append(float(edges[j]))
            true_hi.append(float(edges[j + 1]))
            flux_y.append(density)
            row_idx.append(int(i))
            col_idx.append(int(col))
            val.append(1.0)
            col += 1

    return {
        "exposure": 1.0,
        "n_steps": max(64, 8 * n_sub),
        "tabular_coverage": "strict",
        "true_bins": {
            "E_lo": true_lo,
            "E_hi": true_hi,
        },
        "smear_sparse": {
            "format": "coo",
            "n_rec": int(len(E_lo)),
            "n_true": int(len(true_lo)),
            "row_idx": row_idx,
            "col_idx": col_idx,
            "val": val,
        },
        "flux_model": {
            "kind": "hist",
            "E_lo": true_lo,
            "E_hi": true_hi,
            "y": flux_y,
        },
        "sigma_model": {"kind": "const", "value": 1.0},
        "eff_model": {"kind": "const", "value": 1.0},
        "bootstrap_metadata": {
            "source": "closure_native_runner_v1",
            "meaning": "no-oscillation exposure inferred from pack N_sig_sm and closure-native P_sm",
        },
    }


def _is_null_device(path_str: str) -> bool:
    return str(path_str).strip().lower() in {"nul", "null", "/dev/null"}


def main() -> int:
    ap = argparse.ArgumentParser(description="Closure-native weak pack runner with scorer-compatible stdout.")
    ap.add_argument("--pack", required=True, help="Path to weak pack JSON")
    ap.add_argument("--out", required=True, help="Output CSV path or null device")
    ap.add_argument(
        "--bootstrap_rate_kernel_out",
        default="",
        help="Optional path to write an augmented pack with explicit bootstrap rate_kernel blocks.",
    )
    ap.add_argument(
        "--bootstrap_true_subbins_per_reco",
        type=int,
        default=7,
        help="True-energy subbins per reco bin for bootstrap rate_kernel export.",
    )

    ap.add_argument("--bin_shift_app", type=int, default=0)
    ap.add_argument("--bin_shift_dis", type=int, default=0)

    ap.add_argument("--kernel", default="rt", choices=["none", "rt"])
    ap.add_argument("--k_rt", type=float, default=180.0)
    ap.add_argument("--A", type=float, default=0.0)
    ap.add_argument("--alpha", type=float, default=0.0)
    ap.add_argument("--n", type=float, default=0.0)
    ap.add_argument("--E0", type=float, default=1.0)
    ap.add_argument("--phi", type=float, default=math.pi / 2.0)
    ap.add_argument("--omega", type=float, default=0.0)
    ap.add_argument("--omega0_geom", default="fixed", choices=["fixed", "free"])
    ap.add_argument("--L0_km", type=float, default=810.0)
    ap.add_argument("--zeta", type=float, default=0.05)
    ap.add_argument("--breath_B", type=float, default=0.0)
    ap.add_argument("--breath_w0", type=float, default=0.0)
    ap.add_argument("--breath_gamma", type=float, default=0.0)
    ap.add_argument("--thread_C", type=float, default=0.0)
    ap.add_argument("--thread_w0", type=float, default=-1.0)
    ap.add_argument("--thread_gamma", type=float, default=0.0)
    ap.add_argument("--thread_weight_app", type=float, default=0.0)
    ap.add_argument("--thread_weight_dis", type=float, default=1.0)
    ap.add_argument("--thread_gate_mode", type=str, default="resonant", choices=["none", "resonant"])
    ap.add_argument("--thread_gate_band", type=float, default=1.0)
    ap.add_argument("--kappa_gate", type=float, default=0.0)
    ap.add_argument("--T0", type=float, default=1.0)
    ap.add_argument("--mu", type=float, default=0.0)
    ap.add_argument("--eta", type=float, default=0.0)
    ap.add_argument("--rho", type=float, default=0.0)
    ap.add_argument("--Ye", type=float, default=0.5)

    ap.add_argument("--theta12_deg", type=float, default=33.44)
    ap.add_argument("--theta13_deg", type=float, default=8.57)
    ap.add_argument("--theta23_deg", type=float, default=_theta23_from_sin2(0.55))
    ap.add_argument("--delta_cp_deg", type=float, default=math.degrees(-1.5))
    ap.add_argument("--dm21_eV2", type=float, default=7.53e-5)
    ap.add_argument("--dm31_eV2", type=float, default=2.50e-3)
    ap.add_argument("--steps", type=int, default=800, help="Baseline steps per bin for density propagation")
    ap.add_argument("--true_energy_substeps", type=int, default=9, help="Midpoint substeps per reco bin for closure-native rate evaluation")
    ap.add_argument(
        "--closure_native_rate_mode",
        default="analytic_kernel",
        choices=["off", "analytic_kernel"],
        help="Use closure-native analytic flux/sigma/eff/smearing kernel when pack provides no rate kernel.",
    )
    ap.add_argument(
        "--closure_native_rate_norm_mode",
        default="global_pack_total",
        choices=["preset", "global_pack_total"],
        help="Normalization mode for the closure-native analytic kernel.",
    )
    ap.add_argument(
        "--closure_native_true_subbins_per_reco",
        type=int,
        default=7,
        help="True-energy subbins per reco bin for the closure-native analytic kernel.",
    )
    ap.add_argument("--systfrac", type=float, default=0.0)
    ap.add_argument("--sigma_floor", type=float, default=0.0)
    ap.add_argument("--disable_dephasing", action="store_true")

    args = ap.parse_args()

    pack_path = Path(args.pack)
    with pack_path.open("r", encoding="utf-8") as f:
        pack = json.load(f)
    bootstrap_pack = copy.deepcopy(pack) if str(args.bootstrap_rate_kernel_out).strip() else None
    bootstrap_meta_note = (
        "bootstrap rate_kernel added by weak_closure_native_pack_runner_v1; "
        "no-oscillation exposure inferred from pack N_sig_sm and closure-native P_sm."
    )

    baseline_km = float(pack.get("meta", {}).get("baseline_km", float(args.L0_km)))
    rows: list[dict[str, float | int | str]] = []
    totals: list[tuple[str, float, float, float]] = []

    print("\n========================")
    print("WEAK CLOSURE-NATIVE RUNNER")
    print("========================")
    print(f"pack      : {args.pack}")
    print(f"baseline  : L={baseline_km:.1f} km")
    print(f"matter    : rho={args.rho} g/cm^3 (0=>use pack meta), Ye={args.Ye}")
    print(f"closure   : theta23={args.theta23_deg:.4f} deg, delta_cp={args.delta_cp_deg:.4f} deg, dm31={args.dm31_eV2:.6g}")
    print("")

    for ch_idx, ch in enumerate(pack["channels"]):
        name = str(ch["name"])
        ctype = str(ch["type"])
        L_km = float(ch.get("baseline_km", baseline_km))
        matter_density = float(args.rho) if float(args.rho) > 0.0 else float(pack.get("meta", {}).get("matter_density_g_cm3", 2.6))

        bins = ch["bins"]
        E_lo = np.asarray(bins["E_lo"], float)
        E_hi = np.asarray(bins["E_hi"], float)
        E_ctr = np.asarray(bins["E_ctr"], float)
        obs = np.asarray(bins["N_obs"], float)
        sig_sm_pack = np.asarray(bins["N_sig_sm"], float)
        bkg_sm = np.asarray(bins["N_bkg_sm"], float)
        pred_sm = None

        P_sm = np.zeros_like(E_ctr, dtype=float)  # center diagnostics
        P_geo = np.zeros_like(E_ctr, dtype=float)  # center diagnostics
        P_sm_rate = np.zeros_like(E_ctr, dtype=float)
        P_geo_rate = np.zeros_like(E_ctr, dtype=float)
        N_noosc_eff = np.zeros_like(E_ctr, dtype=float)
        gamma3_geo = np.zeros_like(E_ctr, dtype=float)
        gamma8_geo = np.zeros_like(E_ctr, dtype=float)
        conn_norm_geo = np.zeros_like(E_ctr, dtype=float)
        q_geo = np.zeros_like(E_ctr, dtype=float)
        p_geo = np.zeros_like(E_ctr, dtype=float)
        chi_geo = np.zeros_like(E_ctr, dtype=float)
        xi_geo = np.zeros_like(E_ctr, dtype=float)
        scale_total = 1.0

        for i, energy_gev in enumerate(E_ctr):
            out = _run_closure_at_energy(
                energy_gev=float(energy_gev),
                L_km=L_km,
                args=args,
                channel_type=ctype,
                matter_density=matter_density,
            )
            P_sm[i] = float(out["P_sm"])
            P_geo[i] = float(out["P_geo"])
            gamma3_geo[i] = float(out["gamma3_geo"])
            gamma8_geo[i] = float(out["gamma8_geo"])
            conn_norm_geo[i] = float(out["A_norm_geo"])
            q_geo[i] = float(out["q_geo"])
            p_geo[i] = float(out["p_geo"])
            chi_geo[i] = float(out["chi_eb_geo"])
            xi_geo[i] = float(out["xi_ord_geo"])

        rk = parse_rate_kernel(ch, reco_bin_count=len(E_ctr))
        rate_mode = "pack_inferred_noosc"
        if rk is not None:
            rate_mode = "rate_kernel"
            true_E_ctr = 0.5 * (rk.true_E_lo + rk.true_E_hi)
            P_sm_true = np.zeros_like(true_E_ctr, dtype=float)
            P_geo_true = np.zeros_like(true_E_ctr, dtype=float)
            for j, e_true in enumerate(true_E_ctr):
                out = _run_closure_at_energy(
                    energy_gev=float(e_true),
                    L_km=L_km,
                    args=args,
                    channel_type=ctype,
                    matter_density=matter_density,
                )
                P_sm_true[j] = float(out["P_sm"])
                P_geo_true[j] = float(out["P_geo"])

            sig_sm = compute_event_rates_rec(config=rk, P_true=P_sm_true)
            sig_geo = compute_event_rates_rec(config=rk, P_true=P_geo_true)
            pred_sm = sig_sm + bkg_sm
            pred_geo = sig_geo + bkg_sm
            # Reco-facing summary probabilities for CSV only.
            P_sm_rate = np.clip(safe_ratio(sig_sm, np.maximum(sig_sm, 1e-12), floor=1e-12), 0.0, 1.0)
            P_geo_rate = np.clip(safe_ratio(sig_geo, np.maximum(sig_sm, 1e-12), floor=1e-12), 0.0, None)
            N_noosc_eff = np.maximum(sig_sm, 0.0)
        elif str(args.closure_native_rate_mode).lower() == "analytic_kernel":
            rk_payload, rk_preset = build_closure_native_rate_kernel(
                channel_name=name,
                channel_type=ctype,
                baseline_km=L_km,
                E_lo=E_lo,
                E_hi=E_hi,
                reco_E_ctr=E_ctr,
                true_subbins_per_reco=int(args.closure_native_true_subbins_per_reco),
            )
            rk = parse_rate_kernel({"rate_kernel": rk_payload}, reco_bin_count=len(E_ctr))
            true_E_ctr = 0.5 * (rk.true_E_lo + rk.true_E_hi)
            P_sm_true = np.zeros_like(true_E_ctr, dtype=float)
            P_geo_true = np.zeros_like(true_E_ctr, dtype=float)
            for j, e_true in enumerate(true_E_ctr):
                out = _run_closure_at_energy(
                    energy_gev=float(e_true),
                    L_km=L_km,
                    args=args,
                    channel_type=ctype,
                    matter_density=matter_density,
                )
                P_sm_true[j] = float(out["P_sm"])
                P_geo_true[j] = float(out["P_geo"])

            sig_sm = compute_event_rates_rec(config=rk, P_true=P_sm_true)
            sig_geo = compute_event_rates_rec(config=rk, P_true=P_geo_true)
            noosc_reco = compute_event_rates_rec(config=rk, P_true=np.ones_like(P_sm_true, dtype=float))

            if str(args.closure_native_rate_norm_mode).lower() == "global_pack_total":
                denom = float(np.sum(sig_sm))
                numer = float(np.sum(sig_sm_pack))
                if denom > 1e-12:
                    scale_total = numer / denom

            sig_sm = scale_total * sig_sm
            sig_geo = scale_total * sig_geo
            N_noosc_eff = scale_total * noosc_reco
            pred_sm = sig_sm + bkg_sm
            pred_geo = sig_geo + bkg_sm
            P_sm_rate = np.clip(safe_ratio(sig_sm, np.maximum(N_noosc_eff, 1e-12), floor=1e-12), 0.0, None)
            P_geo_rate = np.clip(safe_ratio(sig_geo, np.maximum(N_noosc_eff, 1e-12), floor=1e-12), 0.0, None)
            rate_mode = f"closure_native_rate_kernel_{args.closure_native_rate_norm_mode}"
        else:
            try:
                N_noosc_eff = compute_sig_sm_from_pack_rate_model(channel=ch, E_lo=E_lo, E_hi=E_hi)
                rate_mode = "rate_model_or_N_noosc"
            except Exception:
                N_noosc_eff = np.zeros_like(E_ctr, dtype=float)

            for i in range(len(E_ctr)):
                psm_i, pgeo_i = _bin_averaged_probabilities(
                    E_lo=float(E_lo[i]),
                    E_hi=float(E_hi[i]),
                    L_km=L_km,
                    args=args,
                    channel_type=ctype,
                    matter_density=matter_density,
                )
                P_sm_rate[i] = psm_i
                P_geo_rate[i] = pgeo_i

            if not np.any(N_noosc_eff > 0.0):
                N_noosc_eff = safe_ratio(sig_sm_pack, P_sm_rate, floor=1e-8)
                rate_mode = "pack_inferred_noosc"

            sig_sm = N_noosc_eff * P_sm_rate
            sig_geo = N_noosc_eff * P_geo_rate
            pred_sm = sig_sm + bkg_sm
            pred_geo = sig_geo + bkg_sm

        if bootstrap_pack is not None:
            boot_ch = bootstrap_pack["channels"][ch_idx]
            if boot_ch.get("rate_kernel") is None:
                if rate_mode.startswith("closure_native_rate_kernel_"):
                    native_kernel, native_preset = build_closure_native_rate_kernel(
                        channel_name=name,
                        channel_type=ctype,
                        baseline_km=L_km,
                        E_lo=E_lo,
                        E_hi=E_hi,
                        reco_E_ctr=E_ctr,
                        true_subbins_per_reco=int(args.bootstrap_true_subbins_per_reco),
                    )
                    if str(args.closure_native_rate_norm_mode).lower() == "global_pack_total":
                        native_kernel["exposure"] = float(native_kernel["exposure"]) * float(scale_total)
                    boot_ch["rate_kernel"] = native_kernel
                    boot_ch["closure_native_rate_kernel_metadata"] = {
                        "normalization_mode": str(args.closure_native_rate_norm_mode),
                        "preset_provenance": native_preset.provenance,
                        "runner": "weak_closure_native_pack_runner_v1",
                    }
                else:
                    boot_ch["rate_kernel"] = _build_bootstrap_rate_kernel(
                        E_lo=E_lo,
                        E_hi=E_hi,
                        N_noosc_eff=N_noosc_eff,
                        true_subbins_per_reco=int(args.bootstrap_true_subbins_per_reco),
                    )
                boot_ch["bootstrap_rate_kernel_metadata"] = {
                    "source_rate_mode": rate_mode,
                    "true_subbins_per_reco": int(args.bootstrap_true_subbins_per_reco),
                    "runner": "weak_closure_native_pack_runner_v1",
                }

        if ctype == "appearance" and args.bin_shift_app != 0:
            P_sm = shift_bins(P_sm, args.bin_shift_app)
            P_geo = shift_bins(P_geo, args.bin_shift_app)
            P_sm_rate = shift_bins(P_sm_rate, args.bin_shift_app)
            P_geo_rate = shift_bins(P_geo_rate, args.bin_shift_app)
            N_noosc_eff = shift_bins(N_noosc_eff, args.bin_shift_app)
            gamma3_geo = shift_bins(gamma3_geo, args.bin_shift_app)
            gamma8_geo = shift_bins(gamma8_geo, args.bin_shift_app)
            conn_norm_geo = shift_bins(conn_norm_geo, args.bin_shift_app)
            q_geo = shift_bins(q_geo, args.bin_shift_app)
            p_geo = shift_bins(p_geo, args.bin_shift_app)
            chi_geo = shift_bins(chi_geo, args.bin_shift_app)
            xi_geo = shift_bins(xi_geo, args.bin_shift_app)
            sig_sm = shift_bins(sig_sm, args.bin_shift_app)
            sig_geo = shift_bins(sig_geo, args.bin_shift_app)
            pred_sm = sig_sm + bkg_sm
            pred_geo = sig_geo + bkg_sm

        if ctype == "disappearance" and args.bin_shift_dis != 0:
            P_sm = shift_bins(P_sm, args.bin_shift_dis)
            P_geo = shift_bins(P_geo, args.bin_shift_dis)
            P_sm_rate = shift_bins(P_sm_rate, args.bin_shift_dis)
            P_geo_rate = shift_bins(P_geo_rate, args.bin_shift_dis)
            N_noosc_eff = shift_bins(N_noosc_eff, args.bin_shift_dis)
            gamma3_geo = shift_bins(gamma3_geo, args.bin_shift_dis)
            gamma8_geo = shift_bins(gamma8_geo, args.bin_shift_dis)
            conn_norm_geo = shift_bins(conn_norm_geo, args.bin_shift_dis)
            q_geo = shift_bins(q_geo, args.bin_shift_dis)
            p_geo = shift_bins(p_geo, args.bin_shift_dis)
            chi_geo = shift_bins(chi_geo, args.bin_shift_dis)
            xi_geo = shift_bins(xi_geo, args.bin_shift_dis)
            sig_sm = shift_bins(sig_sm, args.bin_shift_dis)
            sig_geo = shift_bins(sig_geo, args.bin_shift_dis)
            pred_sm = sig_sm + bkg_sm
            pred_geo = sig_geo + bkg_sm

        chi2_sm = chi2_gauss_loose(obs, pred_sm, systfrac=float(args.systfrac), sigma_floor=float(args.sigma_floor))
        chi2_geo = chi2_gauss_loose(obs, pred_geo, systfrac=float(args.systfrac), sigma_floor=float(args.sigma_floor))
        dchi2 = chi2_sm - chi2_geo
        totals.append((name, chi2_sm, chi2_geo, dchi2))

        print(
            f"- {name:18s} type={ctype:12s} bins={len(obs):2d}  "
            f"chi2_SM={chi2_sm:8.3f}  chi2_GEO={chi2_geo:8.3f}  dchi2={dchi2:8.3f}"
        )

        for i in range(len(obs)):
            rows.append(
                {
                    "channel": name,
                    "i": int(i),
                    "E_lo": float(E_lo[i]),
                    "E_hi": float(E_hi[i]),
                    "E_ctr": float(E_ctr[i]),
                    "obs": float(obs[i]),
                    "pred_sm": float(pred_sm[i]),
                    "pred_geo": float(pred_geo[i]),
                    "bkg": float(bkg_sm[i]),
                    "P_sm": float(P_sm[i]),
                    "P_geo": float(P_geo[i]),
                    "P_sm_rate": float(P_sm_rate[i]),
                    "P_geo_rate": float(P_geo_rate[i]),
                    "N_noosc_eff": float(N_noosc_eff[i]),
                    "rate_mode": rate_mode,
                    "gamma3_geo": float(gamma3_geo[i]),
                    "gamma8_geo": float(gamma8_geo[i]),
                    "A_norm_geo": float(conn_norm_geo[i]),
                    "q_geo": float(q_geo[i]),
                    "p_geo": float(p_geo[i]),
                    "chi_eb_geo": float(chi_geo[i]),
                    "xi_ord_geo": float(xi_geo[i]),
                }
            )

    tot_sm = sum(x[1] for x in totals)
    tot_geo = sum(x[2] for x in totals)
    tot_d = tot_sm - tot_geo

    print("\n------------------------")
    print(f"TOTAL chi2_SM  = {tot_sm:.3f}")
    print(f"TOTAL chi2_GEO = {tot_geo:.3f}")
    print(f"Delta chi2 = chi2_SM - chi2_GEO = {tot_d:.3f}")
    print("------------------------\n")

    if not _is_null_device(args.out):
        out_path = Path(args.out)
        if out_path.parent:
            out_path.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(out_path, index=False)
        print(f"Saved: {out_path}")
    else:
        print(f"Skipped CSV write to null device: {args.out}")

    if bootstrap_pack is not None:
        boot_path = Path(args.bootstrap_rate_kernel_out)
        if boot_path.parent:
            boot_path.parent.mkdir(parents=True, exist_ok=True)
        meta = bootstrap_pack.setdefault("meta", {})
        notes = meta.get("notes")
        if isinstance(notes, list):
            notes.append(bootstrap_meta_note)
        elif notes is None:
            meta["notes"] = [bootstrap_meta_note]
        else:
            meta["notes"] = [str(notes), bootstrap_meta_note]
        with boot_path.open("w", encoding="utf-8") as f:
            json.dump(bootstrap_pack, f, indent=2)
        print(f"Saved bootstrap pack: {boot_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
