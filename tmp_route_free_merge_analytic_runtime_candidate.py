from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from tmp_route_free_t2k_validation_adapter import PMNSParams, fit_effective_point

ROOT = Path(__file__).resolve().parent


def _load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _runtime_extrema(pack: dict[str, Any]) -> dict[str, float]:
    trace_errors = []
    joint_trace_errors = []
    min_reduced = []
    min_joint = []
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


def _combined_proxy(packs: dict[str, Any], profiles: dict[str, Any], base_params: PMNSParams) -> dict[str, Any]:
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


def _flatten_probability_deltas(items: dict[str, Any]) -> tuple[float, float]:
    abs_values = []
    rel_values = []
    for item in items.values():
        for channel in item["probability_deltas_by_pack"].values():
            for delta in channel.values():
                abs_values.append(float(delta["absolute_probability_delta"]))
                rel_values.append(float(delta["relative_probability_delta_vs_reference"]))
    return (
        float(max(abs_values) if abs_values else 0.0),
        float(max(rel_values) if rel_values else 0.0),
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Merge split analytic runtime candidate artifacts.")
    parser.add_argument(
        "--reference_json",
        default="out/weak_batch17_eval_20260401/route_free_broad_validation_adapter_py314_fastpc.json",
    )
    parser.add_argument("--nova_json", required=True)
    parser.add_argument("--minos_json", required=True)
    parser.add_argument("--t2k_json", required=True)
    parser.add_argument("--t2k_profiles", default="t2k_release_extract/t2k_frequentist_profiles.json")
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_analytic_runtime_candidate_33_combined_py314_fastpc.json",
    )
    args = parser.parse_args()

    reference_path = (ROOT / args.reference_json).resolve()
    reference = _load(reference_path)
    split = {
        "NOvA": _load((ROOT / args.nova_json).resolve()),
        "MINOS": _load((ROOT / args.minos_json).resolve()),
        "T2K": _load((ROOT / args.t2k_json).resolve()),
    }
    packs = {
        label: item["analytic_packs"][label]
        for label, item in split.items()
    }
    combined = _combined_proxy(
        packs,
        _load((ROOT / args.t2k_profiles).resolve()),
        PMNSParams(),
    )
    reference_combined = reference["combined_proxy"]
    max_abs, max_rel = _flatten_probability_deltas(split)
    out = {
        "current_label": "route-free analytic energy-connection runtime candidate, split-merged 33-point",
        "full_physics_closure": False,
        "benchmark_result": "validation_proxy_only",
        "benchmark_relevance": "validation/falsification only",
        "diagnostic_only": True,
        "closure_gate_pass": all(bool(item["closure_gate_pass"]) for item in split.values()),
        "active_analytic_path_clean": all(bool(item["active_analytic_path_clean"]) for item in split.values()),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "canonical_entrypoint": split["NOvA"]["canonical_entrypoint"],
        "analytic_change": split["NOvA"]["analytic_change"],
        "settings": {
            "reference_json": str(reference_path.relative_to(ROOT)),
            "reference_points": int(reference["settings"]["points"]),
            "analytic_points": int(split["NOvA"]["settings"]["analytic_points"]),
            "split_artifacts": {
                label: str((ROOT / path).resolve().relative_to(ROOT))
                for label, path in {
                    "NOvA": args.nova_json,
                    "MINOS": args.minos_json,
                    "T2K": args.t2k_json,
                }.items()
            },
            "mu_w": float(split["NOvA"]["settings"]["mu_w"]),
            "x0": split["NOvA"]["settings"]["x0"],
        },
        "reference_combined_proxy": reference_combined,
        "analytic_combined_proxy": combined,
        "combined_proxy_delta_analytic_minus_reference": {
            "total_count_dchi2": float(combined["total_count_dchi2"] - reference_combined["total_count_dchi2"]),
            "combined_count_plus_t2k_penalty_improvement": float(
                combined["combined_count_plus_t2k_penalty_improvement"]
                - reference_combined["combined_count_plus_t2k_penalty_improvement"]
            ),
        },
        "probability_delta_summary": {
            "max_absolute_probability_delta": max_abs,
            "max_relative_probability_delta_vs_reference": max_rel,
        },
        "probability_deltas_by_pack": {
            label: item["probability_deltas_by_pack"][label]
            for label, item in split.items()
        },
        "runtime_extrema_by_pack": {
            label: _runtime_extrema(pack)
            for label, pack in packs.items()
        },
        "analytic_packs": packs,
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps({
        "combined_proxy_delta_analytic_minus_reference": out["combined_proxy_delta_analytic_minus_reference"],
        "probability_delta_summary": out["probability_delta_summary"],
        "analytic_combined_proxy": out["analytic_combined_proxy"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
