#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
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
    closure_environment_from_observable_profile,
    initial_substrate_from_observable_profile,
    observable_profile_from_mapping,
    pure_flavor_density,
    propagate_weak_closure,
)
from weak_clean_math_hook_v1 import clean_config_from_profile  # noqa: E402
from weak_clean_observable_engine_v1 import (  # noqa: E402
    channel_geometry_from_pack,
    clean_observable_profile_and_bridge_for_geometry,
)
from weak_closure_native_pack_runner_v2 import (  # noqa: E402
    _bin_averaged_probabilities,
    _build_sm_config,
    _build_oscillation_parameters,
    _explicit_noosc_from_channel,
    _is_null_device,
    _propagate_at_energy,
)


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Clean no-fit weak runner: physical topology -> observables -> clean math hook -> runner."
    )
    ap.add_argument("--pack", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--bin_shift_app", type=int, default=0)
    ap.add_argument("--bin_shift_dis", type=int, default=0)
    ap.add_argument("--theta12_deg", type=float, default=33.44)
    ap.add_argument("--theta13_deg", type=float, default=8.57)
    ap.add_argument("--theta23_deg", type=float, default=47.8695852386334)
    ap.add_argument("--delta_cp_deg", type=float, default=-85.94366926962348)
    ap.add_argument("--dm21_eV2", type=float, default=7.53e-5)
    ap.add_argument("--dm31_eV2", type=float, default=2.50e-3)
    ap.add_argument("--rho", type=float, default=0.0)
    ap.add_argument("--Ye", type=float, default=0.5)
    ap.add_argument("--steps", type=int, default=400)
    ap.add_argument("--true_energy_substeps", type=int, default=5)
    ap.add_argument("--transport_mode", choices=["strict_cycle"], default="strict_cycle")
    ap.add_argument("--k_common_scale", type=float, default=1.0)
    ap.add_argument("--aux_v2_scale", type=float, default=1.0)
    ap.add_argument("--systfrac", type=float, default=0.0)
    ap.add_argument("--sigma_floor", type=float, default=0.0)
    args = ap.parse_args()

    pack_path = Path(args.pack)
    with pack_path.open("r", encoding="utf-8") as f:
        pack = json.load(f)

    osc = _build_oscillation_parameters(args)
    baseline_km = float(pack.get("meta", {}).get("baseline_km", 0.0))
    rows: list[dict[str, float | int | str]] = []
    totals: list[tuple[str, float, float, float]] = []

    print("\n========================")
    print("WEAK CLEAN NO-FIT RUNNER V1")
    print("========================")
    print(f"pack      : {args.pack}")
    print(f"baseline  : L={baseline_km:.1f} km")
    print(f"matter    : rho={args.rho} g/cm^3 (0=>use pack/meta), Ye={args.Ye}")
    print(f"closure   : theta23={args.theta23_deg:.4f} deg, delta_cp={args.delta_cp_deg:.4f} deg, dm31={args.dm31_eV2:.6g}")
    print(f"transport : {args.transport_mode}")
    print(f"k_common  : {args.k_common_scale:.6g}")
    print(f"aux_v2    : {args.aux_v2_scale:.6g}")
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

        geometry = channel_geometry_from_pack(pack, ch)
        profile_map, diagnostics, exact_bridge = clean_observable_profile_and_bridge_for_geometry(
            geometry,
            dm31_ref_eV2=float(args.dm31_eV2),
            matter_density_gcc=float(matter_density),
            electron_fraction=float(Ye),
            transport_mode=str(args.transport_mode),
            k_common_scale=float(args.k_common_scale),
            aux_v2_scale=float(args.aux_v2_scale),
        )
        profile = observable_profile_from_mapping(profile_map)
        matter = MatterProfile(density_gcc=matter_density, electron_fraction=Ye)
        cfg_geo = clean_config_from_profile(
            profile,
            osc=osc,
            matter=matter,
            baseline_km=L_km,
            exact_bridge=exact_bridge,
        )
        cfg_sm = _build_sm_config(cfg_geo)
        env_geo = closure_environment_from_observable_profile(profile, baseline_km=L_km)
        x0 = initial_substrate_from_observable_profile(profile)

        bins = ch["bins"]
        E_lo = np.asarray(bins["E_lo"], float)
        E_hi = np.asarray(bins["E_hi"], float)
        E_ctr = np.asarray(bins["E_ctr"], float)
        obs = np.asarray(bins["N_obs"], float)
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
            N_noosc_eff = _explicit_noosc_from_channel(ch, E_lo=E_lo, E_hi=E_hi)
            rate_mode = "explicit_noosc_or_rate_model"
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
                    "profile_name": "clean_no_fit_topology",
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
                    "phase31": float(diagnostics.phase31_ref),
                    "phase_amp": float(np.tanh(max(float(diagnostics.phase31_ref), 0.0))),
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
