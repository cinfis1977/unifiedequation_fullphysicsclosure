from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from nova_mastereq_forward_kernel_BREATH_THREAD_fixedbyclaude import chi2_gauss_loose, shift_bins


def _configure_import_path(root: Path) -> None:
    tmp = root / ".tmp_weak_batch_20260322"
    sys.path.insert(0, str(tmp))
    sys.path.insert(1, str(root))
    integration_root = root / "integration_artifacts"
    if str(integration_root) not in sys.path:
        sys.path.insert(0, str(integration_root))


def _midpoint_grid(e_lo: float, e_hi: float, n: int) -> np.ndarray:
    n = max(int(n), 1)
    width = float(e_hi) - float(e_lo)
    step = width / float(n)
    return float(e_lo) + (np.arange(n, dtype=float) + 0.5) * step


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pack", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--channel", default="")
    ap.add_argument("--steps", type=int, default=6)
    ap.add_argument("--true-energy-substeps", type=int, default=1)
    args = ap.parse_args()

    root = Path(__file__).resolve().parent
    _configure_import_path(root)

    from weak_clean_physical_topology_v1 import channel_geometry_from_pack
    from weak_clean_observable_engine_v1 import clean_observable_profile_and_bridge_for_geometry
    from weak_clean_math_hook_v1 import clean_config_from_profile
    from mastereq.weak_rate_kernel import compute_event_rates_rec, parse_rate_kernel
    from weak_full_closure_core_v1_DROPIN import (
        MatterProfile,
        OscillationParameters,
        closure_environment_from_observable_profile,
        initial_substrate_from_observable_profile,
        observable_profile_from_mapping,
        propagate_weak_closure,
        pure_flavor_density,
    )
    from weak_closure_native_pack_runner_v2 import _explicit_noosc_from_channel

    pack = json.loads(Path(args.pack).read_text(encoding="utf-8"))
    osc = OscillationParameters(
        theta12=math.radians(33.44),
        theta13=math.radians(8.57),
        theta23=math.radians(47.8695852386334),
        delta_cp=math.radians(-85.94366926962348),
        dm21=7.53e-5,
        dm31=2.5e-3,
    )

    selected = []
    for ch in pack["channels"]:
        if args.channel and str(ch["name"]) != args.channel:
            continue
        selected.append(ch)
    if not selected:
        raise SystemExit("no channels selected")

    out_path = Path(args.out_json)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    start_all = time.perf_counter()
    channel_summaries: list[dict[str, object]] = []
    for channel in selected:
        name = str(channel["name"])
        ctype = str(channel["type"])
        geometry = channel_geometry_from_pack(pack, channel)
        matter_dict = channel.get("matter", {}) if isinstance(channel.get("matter"), dict) else {}
        matter_density = float(
            matter_dict.get(
                "density_gcm3",
                pack.get("meta", {}).get(
                    "matter_density_g_cm3",
                    pack.get("meta", {}).get("matter_default", {}).get("density_gcm3", 2.6),
                ),
            )
        )
        ye = float(matter_dict.get("Ye", 0.5))

        profile_map, diagnostics, exact_bridge = clean_observable_profile_and_bridge_for_geometry(
            geometry,
            dm31_ref_eV2=2.5e-3,
            matter_density_gcc=matter_density,
            electron_fraction=ye,
            transport_mode="strict_cycle",
            k_common_scale=1.0,
            aux_v2_scale=1.0,
        )
        profile = observable_profile_from_mapping(profile_map)
        matter = MatterProfile(density_gcc=matter_density, electron_fraction=ye, is_antinu=bool(geometry.is_antinu))
        cfg_geo = clean_config_from_profile(
            profile,
            osc=osc,
            matter=matter,
            baseline_km=float(geometry.baseline_km),
            exact_bridge=exact_bridge,
        )
        cfg_geo.density_mode = "non_markovian_raw_operator_exact_history"
        cfg_sm = clean_config_from_profile(
            profile,
            osc=osc,
            matter=matter,
            baseline_km=float(geometry.baseline_km),
            exact_bridge=None,
        )
        cfg_sm.g2 = cfg_sm.g3 = cfg_sm.g5 = cfg_sm.g7 = cfg_sm.g8 = 0.0
        cfg_sm.gamma3_0 = cfg_sm.gamma8_0 = cfg_sm.gamma3_p2 = cfg_sm.gamma3_xi = cfg_sm.gamma8_chi2 = 0.0
        cfg_sm.a2_conn = cfg_sm.a5_conn = cfg_sm.a8_conn = 0.0
        cfg_sm.density_mode = "gksl"

        env_geo = closure_environment_from_observable_profile(profile, baseline_km=float(geometry.baseline_km))
        env_sm = closure_environment_from_observable_profile(
            observable_profile_from_mapping({}),
            baseline_km=float(geometry.baseline_km),
        )
        x0 = initial_substrate_from_observable_profile(profile)
        rho0 = pure_flavor_density(1)

        bins = channel["bins"]
        e_lo = np.asarray(bins["E_lo"], dtype=float)
        e_hi = np.asarray(bins["E_hi"], dtype=float)
        e_ctr = np.asarray(bins["E_ctr"], dtype=float)
        obs = np.asarray(bins["N_obs"], dtype=float)
        bkg_sm = np.asarray(bins["N_bkg_sm"], dtype=float)
        p_sm = np.zeros_like(e_ctr)
        p_geo = np.zeros_like(e_ctr)

        channel_start = time.perf_counter()
        rk = parse_rate_kernel(channel, reco_bin_count=len(e_ctr))
        if rk is not None:
            true_e_ctr = 0.5 * (rk.true_E_lo + rk.true_E_hi)
            p_sm_true = np.zeros_like(true_e_ctr)
            p_geo_true = np.zeros_like(true_e_ctr)
            idx = 0 if ctype == "appearance" else 1
            for i, energy in enumerate(true_e_ctr):
                l_grid = np.linspace(0.0, float(geometry.baseline_km), int(args.steps) + 1, dtype=float)
                res_sm = propagate_weak_closure(energy_gev=float(energy), L_grid=l_grid, cfg=cfg_sm, x0=x0, rho0=rho0, env=env_sm)
                res_geo = propagate_weak_closure(energy_gev=float(energy), L_grid=l_grid, cfg=cfg_geo, x0=x0, rho0=rho0, env=env_geo)
                p_sm_true[i] = float(np.clip(res_sm.probabilities()[-1][idx], 0.0, 1.0))
                p_geo_true[i] = float(np.clip(res_geo.probabilities()[-1][idx], 0.0, 1.0))
                print(f"channel={name} true_bin={i+1}/{len(true_e_ctr)} elapsed_sec={time.perf_counter()-channel_start:.3f}", flush=True)
            sig_sm = compute_event_rates_rec(config=rk, P_true=p_sm_true)
            sig_geo = compute_event_rates_rec(config=rk, P_true=p_geo_true)
            n_noosc = compute_event_rates_rec(config=rk, P_true=np.ones_like(p_sm_true, dtype=float))
            pred_sm = sig_sm + bkg_sm
            pred_geo = sig_geo + bkg_sm
            p_sm = np.clip(sig_sm / np.maximum(n_noosc, 1.0e-12), 0.0, None)
            p_geo = np.clip(sig_geo / np.maximum(n_noosc, 1.0e-12), 0.0, None)
        else:
            n_noosc = _explicit_noosc_from_channel(channel, E_lo=e_lo, E_hi=e_hi)
            for i in range(len(e_lo)):
                energies = _midpoint_grid(float(e_lo[i]), float(e_hi[i]), int(args.true_energy_substeps))
                sm_vals = []
                geo_vals = []
                idx = 0 if ctype == "appearance" else 1
                for energy in energies:
                    l_grid = np.linspace(0.0, float(geometry.baseline_km), int(args.steps) + 1, dtype=float)
                    res_sm = propagate_weak_closure(energy_gev=float(energy), L_grid=l_grid, cfg=cfg_sm, x0=x0, rho0=rho0, env=env_sm)
                    res_geo = propagate_weak_closure(energy_gev=float(energy), L_grid=l_grid, cfg=cfg_geo, x0=x0, rho0=rho0, env=env_geo)
                    sm_vals.append(float(np.clip(res_sm.probabilities()[-1][idx], 0.0, 1.0)))
                    geo_vals.append(float(np.clip(res_geo.probabilities()[-1][idx], 0.0, 1.0)))
                p_sm[i] = float(np.mean(sm_vals))
                p_geo[i] = float(np.mean(geo_vals))
                print(f"channel={name} bin={i+1}/{len(e_lo)} elapsed_sec={time.perf_counter()-channel_start:.3f}", flush=True)
            pred_sm = n_noosc * p_sm + bkg_sm
            pred_geo = n_noosc * p_geo + bkg_sm
        pred_sm = shift_bins(pred_sm, 0)
        pred_geo = shift_bins(pred_geo, 0)
        chi_sm = float(chi2_gauss_loose(obs, pred_sm, systfrac=0.0, sigma_floor=0.0))
        chi_geo = float(chi2_gauss_loose(obs, pred_geo, systfrac=0.0, sigma_floor=0.0))
        dchi2 = float(chi_sm - chi_geo)
        elapsed = float(time.perf_counter() - channel_start)
        channel_summaries.append(
            {
                "channel": name,
                "type": ctype,
                "chi_sm": chi_sm,
                "chi_geo": chi_geo,
                "dchi2": dchi2,
                "elapsed_sec": elapsed,
            }
        )
        print(f"CHANNEL_DONE {name} dchi2={dchi2:.6f} elapsed_sec={elapsed:.3f}", flush=True)

    total_sm = float(sum(x["chi_sm"] for x in channel_summaries))
    total_geo = float(sum(x["chi_geo"] for x in channel_summaries))
    total_dchi2 = float(sum(x["dchi2"] for x in channel_summaries))
    payload = {
        "pack": args.pack,
        "channel_filter": args.channel,
        "steps": int(args.steps),
        "true_energy_substeps": int(args.true_energy_substeps),
        "density_mode_geo": "non_markovian_raw_operator_exact_history",
        "density_mode_sm": "gksl",
        "channel_summaries": channel_summaries,
        "total_sm": total_sm,
        "total_geo": total_geo,
        "total_dchi2": total_dchi2,
        "elapsed_sec": float(time.perf_counter() - start_all),
    }
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"TOTAL_DCHI2 {total_dchi2}", flush=True)
    print(f"WROTE {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
