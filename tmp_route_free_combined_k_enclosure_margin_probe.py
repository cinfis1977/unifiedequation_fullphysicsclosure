from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parent
COMPONENTS: tuple[str, ...] = (
    "system_hamiltonian",
    "auxiliary_hamiltonian",
    "interaction_hamiltonian",
    "kossakowski_dissipator_nuclear",
    "total",
)


def _load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _ratio(numerator: float, denominator: float) -> float:
    if denominator == 0.0:
        return 1.0 if numerator == 0.0 else float("inf")
    return float(numerator / denominator)


def _compare_channel(parent_channel: dict[str, Any], child_channel: dict[str, Any]) -> dict[str, Any]:
    parent_rows = parent_channel["step_rows"]
    child_rows = child_channel["step_rows"]
    if len(child_rows) != 2 * len(parent_rows):
        raise ValueError(
            f"nested rows mismatch for {parent_channel['channel_name']}: "
            f"parent={len(parent_rows)} child={len(child_rows)}"
        )
    max_ratio = {key: 0.0 for key in COMPONENTS}
    max_child_over_parent_local_bound_ratio = {key: 0.0 for key in COMPONENTS}
    parent_global = {key: 0.0 for key in COMPONENTS}
    child_global_projected_to_parent = {key: 0.0 for key in COMPONENTS}
    rows: list[dict[str, Any]] = []
    for idx, parent in enumerate(parent_rows):
        child_a = child_rows[2 * idx]
        child_b = child_rows[2 * idx + 1]
        parent_k = parent["sampled_K_by_component"]
        child_a_k = child_a["sampled_K_by_component"]
        child_b_k = child_b["sampled_K_by_component"]
        parent_bound = parent["local_cp_contractive_bound_by_component"]
        child_a_bound = child_a["local_cp_contractive_bound_by_component"]
        child_b_bound = child_b["local_cp_contractive_bound_by_component"]
        row_ratios: dict[str, float] = {}
        local_bound_ratios: dict[str, float] = {}
        child_max_k: dict[str, float] = {}
        child_bound_sum: dict[str, float] = {}
        for key in COMPONENTS:
            child_max_k[key] = float(max(float(child_a_k[key]), float(child_b_k[key])))
            child_bound_sum[key] = float(float(child_a_bound[key]) + float(child_b_bound[key]))
            row_ratios[key] = _ratio(child_max_k[key], float(parent_k[key]))
            local_bound_ratios[key] = _ratio(child_bound_sum[key], float(parent_bound[key]))
            max_ratio[key] = float(max(max_ratio[key], row_ratios[key]))
            max_child_over_parent_local_bound_ratio[key] = float(
                max(max_child_over_parent_local_bound_ratio[key], local_bound_ratios[key])
            )
            parent_global[key] += float(parent_bound[key])
            child_global_projected_to_parent[key] += child_bound_sum[key]
        rows.append(
            {
                "parent_step_index": int(idx),
                "L_left": float(parent["L_left"]),
                "L_right": float(parent["L_right"]),
                "parent_K": parent_k,
                "child_max_K": child_max_k,
                "child_over_parent_K_ratio": row_ratios,
                "parent_local_bound": parent_bound,
                "child_local_bound_sum": child_bound_sum,
                "child_over_parent_local_bound_ratio": local_bound_ratios,
            }
        )
    global_child_over_parent = {
        key: _ratio(child_global_projected_to_parent[key], parent_global[key])
        for key in COMPONENTS
    }
    return {
        "pack_label": parent_channel["pack_label"],
        "channel_name": parent_channel["channel_name"],
        "channel_type": parent_channel["channel_type"],
        "parent_runtime_points": int(parent_channel["runtime_points"]),
        "child_runtime_points": int(child_channel["runtime_points"]),
        "max_child_over_parent_K_ratio": max_ratio,
        "max_child_over_parent_local_bound_ratio": max_child_over_parent_local_bound_ratio,
        "parent_global_bound_by_component": parent_global,
        "child_global_bound_by_component": child_global_projected_to_parent,
        "global_child_over_parent_bound_ratio": global_child_over_parent,
        "interval_rows": rows,
    }


def _compare_artifacts(parent: dict[str, Any], child: dict[str, Any]) -> dict[str, Any]:
    parent_points = int(parent["settings"]["points"])
    child_points = int(child["settings"]["points"])
    if child_points != 2 * (parent_points - 1) + 1:
        raise ValueError(f"expected child points 2*(parent-1)+1, got parent={parent_points} child={child_points}")
    packs: dict[str, Any] = {}
    channels: list[dict[str, Any]] = []
    for pack_label, parent_pack in parent["packs"].items():
        child_pack = child["packs"][pack_label]
        pack_channels = {
            name: _compare_channel(parent_channel, child_pack["channels"][name])
            for name, parent_channel in parent_pack["channels"].items()
        }
        packs[pack_label] = {
            "pack_label": pack_label,
            "channel_count": int(len(pack_channels)),
            "channels": pack_channels,
        }
        channels.extend(pack_channels.values())
    summary = {
        "parent_points": parent_points,
        "child_points": child_points,
        "max_child_over_parent_K_ratio": {
            key: float(max(channel["max_child_over_parent_K_ratio"][key] for channel in channels))
            for key in COMPONENTS
        },
        "max_child_over_parent_local_bound_ratio": {
            key: float(max(channel["max_child_over_parent_local_bound_ratio"][key] for channel in channels))
            for key in COMPONENTS
        },
        "max_global_child_over_parent_bound_ratio": {
            key: float(max(channel["global_child_over_parent_bound_ratio"][key] for channel in channels))
            for key in COMPONENTS
        },
    }
    return {
        "summary": summary,
        "packs": packs,
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Diagnostic nested-sample enclosure margin for combined Kossakowski step bounds."
    )
    parser.add_argument(
        "--artifacts",
        nargs="+",
        default=[
            "out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_65_py314_fastpc.json",
            "out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_129_py314_fastpc.json",
            "out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_257_py314_fastpc.json",
        ],
    )
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_combined_k_enclosure_margin_65_129_257_py314_fastpc.json",
    )
    args = parser.parse_args()

    paths = [(ROOT / item).resolve() for item in args.artifacts]
    artifacts = [_load_json(path) for path in paths]
    comparisons: dict[str, Any] = {}
    for parent_path, child_path, parent, child in zip(paths[:-1], paths[1:], artifacts[:-1], artifacts[1:]):
        key = f"{parent['settings']['points']}_to_{child['settings']['points']}"
        comparison = _compare_artifacts(parent, child)
        comparison["parent_artifact"] = str(parent_path.relative_to(ROOT))
        comparison["child_artifact"] = str(child_path.relative_to(ROOT))
        comparisons[key] = comparison
    out = {
        "current_label": "route-free nested-sample K enclosure margin, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "diagnostic_only": True,
        "active_path_change": "none",
        "source_limitation": "Compares nested sampled K values. This is not an interval proof; it estimates enclosure margins needed for the interval theorem.",
        "comparisons": comparisons,
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps({key: value["summary"] for key, value in comparisons.items()}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
