from __future__ import annotations

import argparse
import json
import math
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from tmp_route_free_t2k_validation_adapter import (
    PMNSParams,
    _assert_gate_passed,
    _load_json,
    fit_effective_point,
    poisson_chi2,
    representative_energy,
    route_free_probability,
    sm_probability,
)


ROOT = Path(__file__).resolve().parent


def _channel_matter_density(pack: dict[str, Any], channel: dict[str, Any], default: float) -> float:
    matter = channel.get("matter", {}) if isinstance(channel.get("matter"), dict) else {}
    if "density_gcm3" in matter:
        return float(matter["density_gcm3"])
    if "density_g_cm3" in matter:
        return float(matter["density_g_cm3"])
    meta = pack.get("meta", {}) if isinstance(pack.get("meta"), dict) else {}
    matter_default = meta.get("matter_default", {}) if isinstance(meta.get("matter_default"), dict) else {}
    if "density_gcm3" in matter_default:
        return float(matter_default["density_gcm3"])
    if "density_g_cm3" in matter_default:
        return float(matter_default["density_g_cm3"])
    if "matter_density_g_cm3" in meta:
        return float(meta["matter_density_g_cm3"])
    return float(default)


def _channel_electron_fraction(pack: dict[str, Any], channel: dict[str, Any], default: float) -> float:
    matter = channel.get("matter", {}) if isinstance(channel.get("matter"), dict) else {}
    if "Ye" in matter:
        return float(matter["Ye"])
    meta = pack.get("meta", {}) if isinstance(pack.get("meta"), dict) else {}
    matter_default = meta.get("matter_default", {}) if isinstance(meta.get("matter_default"), dict) else {}
    if "Ye" in matter_default:
        return float(matter_default["Ye"])
    return float(default)


def _pack_baseline(pack: dict[str, Any], default: float) -> float:
    meta = pack.get("meta", {}) if isinstance(pack.get("meta"), dict) else {}
    return float(meta.get("baseline_km", default))


def _array(values: Any) -> np.ndarray:
    return np.asarray(values if values is not None else [], dtype=float)


def _channel_counts(channel: dict[str, Any]) -> tuple[float, float, float, float]:
    bins = channel["bins"]
    obs_total = float(np.sum(_array(bins.get("N_obs", []))))
    sig_sm = float(np.sum(_array(bins.get("N_sig_sm", []))))
    bkg = _array(bins.get("N_bkg_sm", []))
    if bkg.size:
        bkg_sm = float(np.sum(bkg))
    elif "N_tot_sm" in bins:
        bkg_sm = max(float(np.sum(_array(bins.get("N_tot_sm", [])))) - sig_sm, 0.0)
    else:
        bkg_sm = 0.0
    sm_total = sig_sm + bkg_sm
    return obs_total, sig_sm, bkg_sm, sm_total


def evaluate_pack(
    *,
    pack_path: Path,
    pack_label: str,
    base_params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> dict[str, Any]:
    pack = _load_json(pack_path)
    default_baseline = _pack_baseline(pack, 295.0)
    channels: dict[str, Any] = {}
    totals = {
        "all": {"chi2_sm": 0.0, "chi2_route_free": 0.0, "dchi2_sm_minus_route_free": 0.0},
        "appearance": {"chi2_sm": 0.0, "chi2_route_free": 0.0, "dchi2_sm_minus_route_free": 0.0},
        "disappearance": {"chi2_sm": 0.0, "chi2_route_free": 0.0, "dchi2_sm_minus_route_free": 0.0},
    }
    for ch in pack.get("channels", []):
        name = str(ch["name"])
        channel_type = str(ch["type"])
        baseline_km = float(ch.get("baseline_km", default_baseline))
        is_antinu = bool(ch.get("is_antinu", False))
        params = replace(
            base_params,
            matter_density=_channel_matter_density(pack, ch, base_params.matter_density),
            electron_fraction=_channel_electron_fraction(pack, ch, base_params.electron_fraction),
        )
        energy = representative_energy(ch)
        p_sm = sm_probability(energy, baseline_km, params, channel_type=channel_type, is_antinu=is_antinu)
        p_rf, runtime_summary = route_free_probability(
            energy,
            baseline_km,
            params,
            channel_type=channel_type,
            is_antinu=is_antinu,
            points=int(points),
            mu_w=float(mu_w),
            x0=x0,
        )
        obs_total, sig_sm, bkg_sm, sm_total = _channel_counts(ch)
        ratio = float(p_rf / max(p_sm, 1.0e-300))
        route_free_sig = float(max(sig_sm * ratio, 0.0))
        route_free_total = float(max(route_free_sig + bkg_sm, 1.0e-12))
        chi2_sm = poisson_chi2(obs_total, sm_total)
        chi2_rf = poisson_chi2(obs_total, route_free_total)
        dchi2 = float(chi2_sm - chi2_rf)
        for key in ("all", channel_type):
            totals[key]["chi2_sm"] += chi2_sm
            totals[key]["chi2_route_free"] += chi2_rf
            totals[key]["dchi2_sm_minus_route_free"] += dchi2
        channels[name] = {
            "pack_label": pack_label,
            "channel_type": channel_type,
            "is_antinu": is_antinu,
            "baseline_km": baseline_km,
            "matter_density": params.matter_density,
            "electron_fraction": params.electron_fraction,
            "energy_gev": float(energy),
            "p_sm": float(p_sm),
            "p_route_free": float(p_rf),
            "probability_ratio_route_free_over_sm": ratio,
            "obs_total": obs_total,
            "sm_signal_total_from_pack": sig_sm,
            "sm_background_total_from_pack": bkg_sm,
            "sm_total_from_pack": sm_total,
            "route_free_signal_proxy": route_free_sig,
            "route_free_total_proxy": route_free_total,
            "chi2_sm_total_proxy": float(chi2_sm),
            "chi2_route_free_total_proxy": float(chi2_rf),
            "dchi2_total_proxy_sm_minus_route_free": dchi2,
            "runtime_summary": runtime_summary,
        }
    for values in totals.values():
        values["route_free_better_than_sm"] = bool(values["dchi2_sm_minus_route_free"] > 0.0)
    return {
        "pack_label": pack_label,
        "pack_path": str(pack_path.relative_to(ROOT)),
        "meta": pack.get("meta", {}),
        "channel_count": int(len(channels)),
        "channels": channels,
        "totals": totals,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Legacy-free route-free broad validation adapter.")
    parser.add_argument("--nova_pack", default="nova_channels_official_merged_v1.json")
    parser.add_argument("--minos_pack", default="minos_channels_hybrid_v1.json")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--t2k_profiles", default="t2k_release_extract/t2k_frequentist_profiles.json")
    parser.add_argument("--points", type=int, default=33)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_broad_validation_adapter.json",
    )
    args = parser.parse_args()

    gate = _assert_gate_passed()
    base_params = PMNSParams()
    x0 = np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)
    packs = {
        "NOvA": evaluate_pack(
            pack_path=(ROOT / args.nova_pack).resolve(),
            pack_label="NOvA",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
        "MINOS": evaluate_pack(
            pack_path=(ROOT / args.minos_pack).resolve(),
            pack_label="MINOS",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
        "T2K": evaluate_pack(
            pack_path=(ROOT / args.t2k_pack).resolve(),
            pack_label="T2K",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
    }
    profiles = _load_json((ROOT / args.t2k_profiles).resolve())
    t2k_projection = fit_effective_point(packs["T2K"]["channels"], profiles, base_params)
    count_dchi2 = {
        label: float(pack["totals"]["all"]["dchi2_sm_minus_route_free"])
        for label, pack in packs.items()
    }
    appearance_dchi2 = {
        label: float(pack["totals"]["appearance"]["dchi2_sm_minus_route_free"])
        for label, pack in packs.items()
    }
    disappearance_dchi2 = {
        label: float(pack["totals"]["disappearance"]["dchi2_sm_minus_route_free"])
        for label, pack in packs.items()
    }
    total_count_dchi2 = float(sum(count_dchi2.values()))
    combined_with_t2k_penalty = float(total_count_dchi2 + t2k_projection["penalty_improvement_vs_nominal"])
    out = {
        "current_label": "route-free broad validation adapter after physical feature pullback fix",
        "full_physics_closure": False,
        "benchmark_result": "validation_proxy_only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "data_limitations": [
            "NOvA pack is a local public-release-derived JSON proxy, not a full official likelihood",
            "MINOS hybrid pack includes provisional sibling channels; only MINOS_dis_FHC is explicit/current",
            "T2K pack is a non-official digitized approximate pack",
            "All count comparisons use representative-energy signal-only scaling, not full binned likelihoods",
            "The default 33-point grid is a numerical-stability grid, not a fitted physics parameter",
        ],
        "settings": {
            "points": int(args.points),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
            "pmns": {
                "theta12_deg": base_params.theta12_deg,
                "theta13_deg": base_params.theta13_deg,
                "theta23_deg": base_params.theta23_deg,
                "delta_cp_rad": base_params.delta_cp_rad,
                "dm21": base_params.dm21,
                "dm31": base_params.dm31,
                "default_matter_density": base_params.matter_density,
                "default_electron_fraction": base_params.electron_fraction,
            },
        },
        "packs": packs,
        "effective_t2k_penalty_projection": t2k_projection,
        "combined_proxy": {
            "count_dchi2_by_pack": count_dchi2,
            "appearance_count_dchi2_by_pack": appearance_dchi2,
            "disappearance_count_dchi2_by_pack": disappearance_dchi2,
            "total_count_dchi2": total_count_dchi2,
            "t2k_penalty_improvement": float(t2k_projection["penalty_improvement_vs_nominal"]),
            "combined_count_plus_t2k_penalty_improvement": combined_with_t2k_penalty,
            "route_free_better_than_sm_proxy": bool(combined_with_t2k_penalty > 0.0),
        },
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps(out["combined_proxy"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
