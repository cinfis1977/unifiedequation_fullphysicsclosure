from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np

from tmp_route_free_broad_validation_adapter import (
    _load_json,
    evaluate_pack,
)
from tmp_route_free_t2k_validation_adapter import PMNSParams, _assert_gate_passed, fit_effective_point


ROOT = Path(__file__).resolve().parent


def _default_x0() -> np.ndarray:
    return np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)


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
            "probe_probability": probe_p,
            "absolute_probability_delta": float(abs_delta),
            "relative_probability_delta_vs_reference": float(abs_delta / max(abs(ref_p), 1.0e-300)),
        }
    return deltas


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


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Diagnostic-only route-free validation convergence probe."
    )
    parser.add_argument(
        "--reference_json",
        default="out/weak_batch17_eval_20260401/route_free_broad_validation_adapter_py314_fastpc.json",
    )
    parser.add_argument("--nova_pack", default="nova_channels_official_merged_v1.json")
    parser.add_argument("--minos_pack", default="minos_channels_hybrid_v1.json")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--t2k_profiles", default="t2k_release_extract/t2k_frequentist_profiles.json")
    parser.add_argument("--probe_points", type=int, default=17)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_validation_convergence_probe_py314_fastpc.json",
    )
    args = parser.parse_args()

    gate = _assert_gate_passed()
    reference_path = (ROOT / args.reference_json).resolve()
    reference = _load_json(reference_path)
    reference_points = int(reference["settings"]["points"])
    base_params = PMNSParams()
    x0 = _default_x0()

    packs = {
        "NOvA": evaluate_pack(
            pack_path=(ROOT / args.nova_pack).resolve(),
            pack_label="NOvA",
            base_params=base_params,
            points=int(args.probe_points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
        "MINOS": evaluate_pack(
            pack_path=(ROOT / args.minos_pack).resolve(),
            pack_label="MINOS",
            base_params=base_params,
            points=int(args.probe_points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
        "T2K": evaluate_pack(
            pack_path=(ROOT / args.t2k_pack).resolve(),
            pack_label="T2K",
            base_params=base_params,
            points=int(args.probe_points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
    }
    probe_combined = _combined_proxy(
        packs,
        t2k_profiles_path=(ROOT / args.t2k_profiles).resolve(),
        base_params=base_params,
    )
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
        "current_label": "route-free validation convergence probe, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": "validation_proxy_only",
        "benchmark_relevance": "validation/falsification only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "diagnostic_only": True,
        "data_limitations": reference.get("data_limitations", []),
        "settings": {
            "reference_json": str(reference_path.relative_to(ROOT)),
            "reference_points": reference_points,
            "probe_points": int(args.probe_points),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
        },
        "reference_combined_proxy": reference_combined,
        "probe_combined_proxy": probe_combined,
        "combined_proxy_delta_probe_minus_reference": {
            "total_count_dchi2": float(
                probe_combined["total_count_dchi2"] - reference_combined["total_count_dchi2"]
            ),
            "combined_count_plus_t2k_penalty_improvement": float(
                probe_combined["combined_count_plus_t2k_penalty_improvement"]
                - reference_combined["combined_count_plus_t2k_penalty_improvement"]
            ),
        },
        "probability_delta_summary": {
            "max_absolute_probability_delta": float(max(all_abs) if all_abs else 0.0),
            "max_relative_probability_delta_vs_reference": float(max(all_rel) if all_rel else 0.0),
        },
        "probability_deltas_by_pack": probability_deltas,
        "runtime_extrema_by_pack": runtime_extrema,
        "probe_packs": packs,
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps({
        "settings": out["settings"],
        "combined_proxy_delta_probe_minus_reference": out["combined_proxy_delta_probe_minus_reference"],
        "probability_delta_summary": out["probability_delta_summary"],
        "probe_combined_proxy": out["probe_combined_proxy"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
