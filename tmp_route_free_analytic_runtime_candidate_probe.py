from __future__ import annotations

import argparse
import json
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from tmp_route_free_broad_validation_adapter import (
    _channel_counts,
    _channel_electron_fraction,
    _channel_matter_density,
    _load_json,
    _pack_baseline,
)
from tmp_route_free_t2k_validation_adapter import (
    PMNSParams,
    _assert_gate_passed,
    fit_effective_point,
    pmns_hamiltonian_per_km,
    poisson_chi2,
    representative_energy,
    sm_probability,
)
from weak_route_free_active_theorem_path_analytic_v1 import (
    RouteFreeEnergyFrameChannel,
    assert_active_theorem_analytic_path_clean,
    propagate_intrinsic_route_free_energy_frame_runtime_analytic,
    pure_energy_frame_flavor_density,
    route_free_energy_frame_runtime_summary,
)

ROOT = Path(__file__).resolve().parent


def _default_x0() -> np.ndarray:
    return np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)


def _pack_selection(value: str) -> tuple[str, ...]:
    selected = tuple(item.strip() for item in str(value).split(",") if item.strip())
    valid = {"NOvA", "MINOS", "T2K"}
    if not selected:
        raise ValueError("--packs must select at least one pack")
    unknown = sorted(set(selected) - valid)
    if unknown:
        raise ValueError(f"unknown pack labels: {unknown}")
    return selected


def _runtime_extrema(pack: dict[str, Any]) -> dict[str, float]:
    trace_errors: list[float] = []
    joint_trace_errors: list[float] = []
    min_reduced: list[float] = []
    min_joint: list[float] = []
    for channel in pack["channels"].values():
        summary = channel["runtime_summary"]
        trace_errors.append(float(summary["max_reduced_trace_error"]))
        joint_trace_errors.append(float(summary["max_joint_trace_error"]))
        min_reduced.append(float(summary["min_reduced_density_eig"]))
        min_joint.append(float(summary["min_joint_density_eig"]))
    return {
        "max_reduced_trace_error": float(max(trace_errors) if trace_errors else 0.0),
        "max_joint_trace_error": float(max(joint_trace_errors) if joint_trace_errors else 0.0),
        "min_reduced_density_eig": float(min(min_reduced) if min_reduced else 0.0),
        "min_joint_density_eig": float(min(min_joint) if min_joint else 0.0),
    }


def analytic_route_free_probability(
    energy_gev: float,
    baseline_km: float,
    params: PMNSParams,
    *,
    channel_type: str,
    is_antinu: bool,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> tuple[float, dict[str, Any]]:
    channel = RouteFreeEnergyFrameChannel(
        channel_type=str(channel_type),
        source_flavor=1,
        target_flavor=0 if channel_type == "appearance" else 1,
    )

    def h_sm_fn(_L: float, _x: np.ndarray, e_gev: float) -> np.ndarray:
        return pmns_hamiltonian_per_km(float(e_gev), params, is_antinu=bool(is_antinu))

    grid = np.linspace(0.0, float(baseline_km), int(points), dtype=float)
    result = propagate_intrinsic_route_free_energy_frame_runtime_analytic(
        energy_gev=float(energy_gev),
        L_grid=grid,
        channel=channel,
        mu_w=float(mu_w),
        rho0=pure_energy_frame_flavor_density(1),
        x0=np.asarray(x0, dtype=float),
        h_sm_fn=h_sm_fn,
    )
    return float(result.target_probability_history[-1]), route_free_energy_frame_runtime_summary(result)


def evaluate_pack_analytic(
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
        p_rf, runtime_summary = analytic_route_free_probability(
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


def _combined_proxy(
    packs: dict[str, Any],
    *,
    t2k_profiles_path: Path,
    base_params: PMNSParams,
) -> dict[str, Any]:
    profiles = _load_json(t2k_profiles_path)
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
    combined = float(total_count_dchi2 + t2k_projection["penalty_improvement_vs_nominal"])
    return {
        "count_dchi2_by_pack": count_dchi2,
        "appearance_count_dchi2_by_pack": appearance_dchi2,
        "disappearance_count_dchi2_by_pack": disappearance_dchi2,
        "total_count_dchi2": total_count_dchi2,
        "t2k_penalty_improvement": float(t2k_projection["penalty_improvement_vs_nominal"]),
        "combined_count_plus_t2k_penalty_improvement": combined,
        "route_free_better_than_sm_proxy": bool(combined > 0.0),
    }


def _channel_probability_deltas(reference_pack: dict[str, Any], probe_pack: dict[str, Any]) -> dict[str, Any]:
    deltas: dict[str, Any] = {}
    for name, probe_channel in probe_pack["channels"].items():
        ref_channel = reference_pack["channels"][name]
        ref_p = float(ref_channel["p_route_free"])
        probe_p = float(probe_channel["p_route_free"])
        abs_delta = abs(probe_p - ref_p)
        deltas[name] = {
            "channel_type": probe_channel["channel_type"],
            "reference_probability": ref_p,
            "analytic_probability": probe_p,
            "absolute_probability_delta": float(abs_delta),
            "relative_probability_delta_vs_reference": float(abs_delta / max(abs(ref_p), 1.0e-300)),
        }
    return deltas


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Diagnostic-only route-free analytic energy-connection runtime candidate probe."
    )
    parser.add_argument(
        "--reference_json",
        default="out/weak_batch17_eval_20260401/route_free_broad_validation_adapter_py314_fastpc.json",
    )
    parser.add_argument("--nova_pack", default="nova_channels_official_merged_v1.json")
    parser.add_argument("--minos_pack", default="minos_channels_hybrid_v1.json")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--t2k_profiles", default="t2k_release_extract/t2k_frequentist_profiles.json")
    parser.add_argument("--points", type=int, default=33)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument("--packs", default="NOvA,MINOS,T2K")
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_analytic_runtime_candidate_33_py314_fastpc.json",
    )
    args = parser.parse_args()

    gate = _assert_gate_passed()
    residue = assert_active_theorem_analytic_path_clean(ROOT)
    reference_path = (ROOT / args.reference_json).resolve()
    reference = _load_json(reference_path)
    base_params = PMNSParams()
    x0 = _default_x0()
    pack_paths = {
        "NOvA": (ROOT / args.nova_pack).resolve(),
        "MINOS": (ROOT / args.minos_pack).resolve(),
        "T2K": (ROOT / args.t2k_pack).resolve(),
    }
    selected_packs = _pack_selection(args.packs)
    packs = {}
    for label in selected_packs:
        packs[label] = evaluate_pack_analytic(
            pack_path=pack_paths[label],
            pack_label=label,
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        )
    analytic_combined = _combined_proxy(
        packs,
        t2k_profiles_path=(ROOT / args.t2k_profiles).resolve(),
        base_params=base_params,
    ) if set(packs) == {"NOvA", "MINOS", "T2K"} else None
    reference_combined = reference["combined_proxy"]
    probability_deltas = {
        label: _channel_probability_deltas(reference["packs"][label], pack)
        for label, pack in packs.items()
    }
    all_abs = [
        float(channel["absolute_probability_delta"])
        for pack in probability_deltas.values()
        for channel in pack.values()
    ]
    all_rel = [
        float(channel["relative_probability_delta_vs_reference"])
        for pack in probability_deltas.values()
        for channel in pack.values()
    ]
    runtime_extrema = {label: _runtime_extrema(pack) for label, pack in packs.items()}
    out = {
        "current_label": "route-free analytic energy-connection runtime candidate",
        "full_physics_closure": False,
        "benchmark_result": "validation_proxy_only",
        "benchmark_relevance": "validation/falsification only",
        "diagnostic_only": True,
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "active_analytic_path_clean": bool(int(residue["finding_count"]) == 0),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "canonical_entrypoint": (
            "weak_route_free_active_theorem_path_analytic_v1."
            "propagate_intrinsic_route_free_energy_frame_runtime_analytic"
        ),
        "analytic_change": (
            "finite-difference derivative of sqrt(E_Q) is replaced by the closed-form "
            "diagonal derivative induced by the substrate RHS"
        ),
        "data_limitations": reference.get("data_limitations", []),
        "settings": {
            "reference_json": str(reference_path.relative_to(ROOT)),
            "reference_points": int(reference["settings"]["points"]),
            "analytic_points": int(args.points),
            "packs": list(selected_packs),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
        },
        "reference_combined_proxy": reference_combined,
        "analytic_combined_proxy": analytic_combined,
        "combined_proxy_delta_analytic_minus_reference": (
            {
                "total_count_dchi2": float(
                    analytic_combined["total_count_dchi2"] - reference_combined["total_count_dchi2"]
                ),
                "combined_count_plus_t2k_penalty_improvement": float(
                    analytic_combined["combined_count_plus_t2k_penalty_improvement"]
                    - reference_combined["combined_count_plus_t2k_penalty_improvement"]
                ),
            }
            if analytic_combined is not None
            else None
        ),
        "probability_delta_summary": {
            "max_absolute_probability_delta": float(max(all_abs) if all_abs else 0.0),
            "max_relative_probability_delta_vs_reference": float(max(all_rel) if all_rel else 0.0),
        },
        "probability_deltas_by_pack": probability_deltas,
        "runtime_extrema_by_pack": runtime_extrema,
        "analytic_packs": packs,
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps({
        "settings": out["settings"],
        "combined_proxy_delta_analytic_minus_reference": out["combined_proxy_delta_analytic_minus_reference"],
        "probability_delta_summary": out["probability_delta_summary"],
        "analytic_combined_proxy": out["analytic_combined_proxy"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
