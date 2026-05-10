#!/usr/bin/env python3
from __future__ import annotations

import argparse
import copy
import json
import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from nova_mastereq_forward_kernel_BREATH_THREAD_fixedbyclaude import (
    chi2_gauss_loose,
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

from weak_full_closure_core_v1_DROPIN import (  # noqa: E402
    MatterProfile,
    OscillationParameters,
    closure_config_from_observable_profile,
    closure_environment_from_observable_profile,
    initial_substrate_from_observable_profile,
    observable_profile_from_mapping,
    propagate_weak_closure,
    pure_flavor_density,
)


def _theta23_from_sin2(sin2_theta23: float) -> float:
    return math.degrees(math.asin(math.sqrt(max(0.0, min(1.0, sin2_theta23)))))


def _build_oscillation_parameters(args: argparse.Namespace) -> OscillationParameters:
    return OscillationParameters(
        theta12=math.radians(float(args.theta12_deg)),
        theta13=math.radians(float(args.theta13_deg)),
        theta23=math.radians(float(args.theta23_deg)),
        delta_cp=math.radians(float(args.delta_cp_deg)),
        dm21=float(args.dm21_eV2),
        dm31=float(args.dm31_eV2),
    )


def _build_sm_config(geo_cfg):
    cfg = copy.deepcopy(geo_cfg)
    cfg.exact_bridge = None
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


def _load_profile_book(path: Path) -> tuple[dict, dict, dict]:
    with path.open("r", encoding="utf-8") as f:
        data = json.load(f)
    default_profile = data.get("default", {})
    channel_profiles = data.get("channels", {})
    type_profiles = data.get("types", {})
    return default_profile, channel_profiles, type_profiles


def _resolve_profile_for_channel(
    *,
    channel: dict,
    default_profile: dict,
    channel_profiles: dict,
    type_profiles: dict,
):
    name = str(channel["name"])
    ctype = str(channel["type"])
    profile_map = dict(default_profile)
    if ctype in type_profiles:
        profile_map.update(type_profiles[ctype])
    if name in channel_profiles:
        profile_map.update(channel_profiles[name])
    return observable_profile_from_mapping(profile_map), name


def _probability_for_channel(result, channel_type: str) -> float:
    probs = result.probabilities()[-1]
    if channel_type == "appearance":
        return float(np.clip(probs[0], 0.0, 1.0))
    if channel_type == "disappearance":
        return float(np.clip(probs[1], 0.0, 1.0))
    raise ValueError(f"Unsupported channel type: {channel_type!r}")


def _midpoint_grid(E_lo: float, E_hi: float, n: int) -> np.ndarray:
    n = max(int(n), 3)
    width = float(E_hi) - float(E_lo)
    step = width / float(n)
    return float(E_lo) + (np.arange(n, dtype=float) + 0.5) * step


def _propagate_at_energy(
    *,
    energy_gev: float,
    L_km: float,
    channel_type: str,
    cfg_geo,
    cfg_sm,
    env_geo,
    x0,
    steps: int,
):
    L_grid = np.linspace(0.0, float(L_km), int(steps) + 1, dtype=float)
    rho0 = pure_flavor_density(1)
    res_sm = propagate_weak_closure(
        energy_gev=float(energy_gev),
        L_grid=L_grid,
        cfg=cfg_sm,
        x0=x0,
        rho0=rho0,
        env=closure_environment_from_observable_profile(
            observable_profile_from_mapping({}),
            baseline_km=L_km,
        ),
    )
    res_geo = propagate_weak_closure(
        energy_gev=float(energy_gev),
        L_grid=L_grid,
        cfg=cfg_geo,
        x0=x0,
        rho0=rho0,
        env=env_geo,
    )
    return _probability_for_channel(res_sm, channel_type), _probability_for_channel(res_geo, channel_type)


def _bin_averaged_probabilities(
    *,
    E_lo: float,
    E_hi: float,
    L_km: float,
    channel_type: str,
    cfg_geo,
    cfg_sm,
    env_geo,
    x0,
    true_energy_substeps: int,
    steps: int,
) -> tuple[float, float]:
    E_true = _midpoint_grid(float(E_lo), float(E_hi), int(true_energy_substeps))
    p_sm = np.zeros_like(E_true, dtype=float)
    p_geo = np.zeros_like(E_true, dtype=float)
    for i, e in enumerate(E_true):
        p_sm[i], p_geo[i] = _propagate_at_energy(
            energy_gev=float(e),
            L_km=L_km,
            channel_type=channel_type,
            cfg_geo=cfg_geo,
            cfg_sm=cfg_sm,
            env_geo=env_geo,
            x0=x0,
            steps=steps,
        )
    return float(np.mean(p_sm)), float(np.mean(p_geo))


def _explicit_noosc_from_channel(channel: dict, E_lo: np.ndarray, E_hi: np.ndarray) -> np.ndarray:
    bins = channel.get("bins", {})
    if "N_noosc" in bins:
        arr = np.asarray(bins["N_noosc"], dtype=float)
        if arr.shape != np.asarray(E_lo).shape:
            raise ValueError("bins.N_noosc shape mismatch")
        return arr
    if "N_sig_noosc" in bins:
        arr = np.asarray(bins["N_sig_noosc"], dtype=float)
        if arr.shape != np.asarray(E_lo).shape:
            raise ValueError("bins.N_sig_noosc shape mismatch")
        return arr
    return compute_sig_sm_from_pack_rate_model(channel=channel, E_lo=E_lo, E_hi=E_hi)


def _is_null_device(path_str: str) -> bool:
    return str(path_str).strip().lower() in {"nul", "null", "/dev/null"}


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Observable-native weak runner with explicit-rate-source requirement."
    )
    ap.add_argument("--pack", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--observable_profile", required=True, help="JSON file with default/types/channels observable profiles")

    ap.add_argument("--bin_shift_app", type=int, default=0)
    ap.add_argument("--bin_shift_dis", type=int, default=0)

    ap.add_argument("--theta12_deg", type=float, default=33.44)
    ap.add_argument("--theta13_deg", type=float, default=8.57)
    ap.add_argument("--theta23_deg", type=float, default=_theta23_from_sin2(0.55))
    ap.add_argument("--delta_cp_deg", type=float, default=math.degrees(-1.5))
    ap.add_argument("--dm21_eV2", type=float, default=7.53e-5)
    ap.add_argument("--dm31_eV2", type=float, default=2.50e-3)
    ap.add_argument("--rho", type=float, default=0.0)
    ap.add_argument("--Ye", type=float, default=0.5)
    ap.add_argument("--steps", type=int, default=400)
    ap.add_argument("--true_energy_substeps", type=int, default=5)
    ap.add_argument("--systfrac", type=float, default=0.0)
    ap.add_argument("--sigma_floor", type=float, default=0.0)
    args = ap.parse_args()

    pack_path = Path(args.pack)
    profile_path = Path(args.observable_profile)
    with pack_path.open("r", encoding="utf-8") as f:
        pack = json.load(f)
    default_profile, channel_profiles, type_profiles = _load_profile_book(profile_path)
    osc = _build_oscillation_parameters(args)

    baseline_km = float(pack.get("meta", {}).get("baseline_km", 0.0))
    rows: list[dict[str, float | int | str]] = []
    totals: list[tuple[str, float, float, float]] = []

    print("\n========================")
    print("WEAK OBSERVABLE-NATIVE RUNNER V2")
    print("========================")
    print(f"pack      : {args.pack}")
    print(f"profile   : {args.observable_profile}")
    print(f"baseline  : L={baseline_km:.1f} km")
    print(f"matter    : rho={args.rho} g/cm^3 (0=>use pack/meta), Ye={args.Ye}")
    print(f"closure   : theta23={args.theta23_deg:.4f} deg, delta_cp={args.delta_cp_deg:.4f} deg, dm31={args.dm31_eV2:.6g}")
    print("")

    for ch in pack["channels"]:
        name = str(ch["name"])
        ctype = str(ch["type"])
        L_km = float(ch.get("baseline_km", baseline_km))
        matter_dict = ch.get("matter", {}) if isinstance(ch.get("matter"), dict) else {}
        matter_density = float(args.rho) if float(args.rho) > 0.0 else float(
            matter_dict.get(
                "density_gcm3",
                pack.get("meta", {}).get("matter_density_g_cm3", pack.get("meta", {}).get("matter_default", {}).get("density_gcm3", 2.6)),
            )
        )
        Ye = float(matter_dict.get("Ye", args.Ye))

        profile, profile_name = _resolve_profile_for_channel(
            channel=ch,
            default_profile=default_profile,
            channel_profiles=channel_profiles,
            type_profiles=type_profiles,
        )
        matter = MatterProfile(density_gcc=matter_density, electron_fraction=Ye, is_antinu=bool(ch.get('is_antinu', False)))
        cfg_geo = closure_config_from_observable_profile(profile, osc=osc, matter=matter, baseline_km=L_km)
        cfg_sm = _build_sm_config(cfg_geo)
        env_geo = closure_environment_from_observable_profile(profile, baseline_km=L_km)
        x0 = initial_substrate_from_observable_profile(profile)

        bins = ch["bins"]
        E_lo = np.asarray(bins["E_lo"], float)
        E_hi = np.asarray(bins["E_hi"], float)
        E_ctr = np.asarray(bins["E_ctr"], float)
        obs = np.asarray(bins["N_obs"], float)
        sig_sm_pack = np.asarray(bins["N_sig_sm"], float)
        bkg_sm = np.asarray(bins["N_bkg_sm"], float)

        P_sm_rate = np.zeros_like(E_ctr, dtype=float)
        P_geo_rate = np.zeros_like(E_ctr, dtype=float)
        pred_sm = None
        pred_geo = None
        rate_mode = "explicit_rate_required"

        rk = parse_rate_kernel(ch, reco_bin_count=len(E_ctr))
        if rk is not None:
            rate_mode = "rate_kernel"
            true_E_ctr = 0.5 * (rk.true_E_lo + rk.true_E_hi)
            P_sm_true = np.zeros_like(true_E_ctr, dtype=float)
            P_geo_true = np.zeros_like(true_E_ctr, dtype=float)
            for j, e_true in enumerate(true_E_ctr):
                P_sm_true[j], P_geo_true[j] = _propagate_at_energy(
                    energy_gev=float(e_true),
                    L_km=L_km,
                    channel_type=ctype,
                    cfg_geo=cfg_geo,
                    cfg_sm=cfg_sm,
                    env_geo=env_geo,
                    x0=x0,
                    steps=int(args.steps),
                )
            sig_sm = compute_event_rates_rec(config=rk, P_true=P_sm_true)
            sig_geo = compute_event_rates_rec(config=rk, P_true=P_geo_true)
            N_noosc_eff = compute_event_rates_rec(config=rk, P_true=np.ones_like(P_sm_true, dtype=float))
            pred_sm = sig_sm + bkg_sm
            pred_geo = sig_geo + bkg_sm
            P_sm_rate = np.clip(sig_sm / np.maximum(N_noosc_eff, 1e-12), 0.0, None)
            P_geo_rate = np.clip(sig_geo / np.maximum(N_noosc_eff, 1e-12), 0.0, None)
        else:
            try:
                N_noosc_eff = _explicit_noosc_from_channel(ch, E_lo=E_lo, E_hi=E_hi)
                rate_mode = "explicit_noosc_or_rate_model"
            except Exception as exc:
                raise ValueError(
                    f"{name}: explicit rate source required. Provide channel.rate_kernel, bins.N_noosc, "
                    f"bins.N_sig_noosc, or channel.rate_model. Missing/invalid source: {exc}"
                ) from exc

            for i in range(len(E_ctr)):
                psm_i, pgeo_i = _bin_averaged_probabilities(
                    E_lo=float(E_lo[i]),
                    E_hi=float(E_hi[i]),
                    L_km=L_km,
                    channel_type=ctype,
                    cfg_geo=cfg_geo,
                    cfg_sm=cfg_sm,
                    env_geo=env_geo,
                    x0=x0,
                    true_energy_substeps=int(args.true_energy_substeps),
                    steps=int(args.steps),
                )
                P_sm_rate[i] = psm_i
                P_geo_rate[i] = pgeo_i

            sig_sm = N_noosc_eff * P_sm_rate
            sig_geo = N_noosc_eff * P_geo_rate
            pred_sm = sig_sm + bkg_sm
            pred_geo = sig_geo + bkg_sm

        if ctype == "appearance":
            pred_sm = shift_bins(pred_sm, args.bin_shift_app)
            pred_geo = shift_bins(pred_geo, args.bin_shift_app)
        else:
            pred_sm = shift_bins(pred_sm, args.bin_shift_dis)
            pred_geo = shift_bins(pred_geo, args.bin_shift_dis)

        chi_sm = chi2_gauss_loose(obs, pred_sm, systfrac=float(args.systfrac), sigma_floor=float(args.sigma_floor))
        chi_geo = chi2_gauss_loose(obs, pred_geo, systfrac=float(args.systfrac), sigma_floor=float(args.sigma_floor))
        dchi2 = float(chi_sm - chi_geo)
        totals.append((name, float(chi_sm), float(chi_geo), dchi2))

        print(f"- {name:<18} type={ctype:<12} bins={len(E_ctr):2d}  chi2_SM={chi_sm:8.3f}  chi2_GEO={chi_geo:8.3f}  dchi2={dchi2:8.3f}")

        for i in range(len(E_ctr)):
            rows.append(
                {
                    "channel": name,
                    "profile_name": profile_name,
                    "rate_mode": rate_mode,
                    "i": int(i),
                    "E_lo": float(E_lo[i]),
                    "E_hi": float(E_hi[i]),
                    "E_ctr": float(E_ctr[i]),
                    "obs": float(obs[i]),
                    "pred_sm": float(pred_sm[i]),
                    "pred_geo": float(pred_geo[i]),
                    "bkg": float(bkg_sm[i]),
                    "P_sm": float(P_sm_rate[i]),
                    "P_geo": float(P_geo_rate[i]),
                    "N_noosc_eff": float(N_noosc_eff[i]),
                    "delta_mean": float(profile.delta_mean),
                    "lambda_mean": float(profile.lambda_mean),
                    "omega_even": float(profile.omega_even),
                    "omega_odd": float(profile.omega_odd),
                    "phi_gate": float(profile.phi_gate),
                    "delta_var": float(profile.delta_var),
                    "lambda_var": float(profile.lambda_var),
                }
            )

    total_sm = float(sum(x[1] for x in totals))
    total_geo = float(sum(x[2] for x in totals))
    total_delta = float(sum(x[3] for x in totals))

    print("\n------------------------")
    print(f"TOTAL chi2_SM  = {total_sm:.3f}")
    print(f"TOTAL chi2_GEO = {total_geo:.3f}")
    print(f"Delta chi2 = chi2_SM - chi2_GEO = {total_delta:.3f}")
    print("------------------------\n")

    if not _is_null_device(args.out):
        pd.DataFrame(rows).to_csv(args.out, index=False)
        print(f"Saved CSV: {args.out}")
    else:
        print(f"Skipped CSV write to null device: {args.out}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
