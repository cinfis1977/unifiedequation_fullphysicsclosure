from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from tmp_route_free_combined_kossakowski_step_bound_probe import COMPONENTS

ROOT = Path(__file__).resolve().parent


def _load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _ratio(num: float, den: float) -> float:
    if den == 0.0:
        return 1.0 if num == 0.0 else float("inf")
    return float(num / den)


def _channels(artifact: dict[str, Any]) -> dict[tuple[str, str], dict[str, Any]]:
    out: dict[tuple[str, str], dict[str, Any]] = {}
    for pack_label, pack in artifact["packs"].items():
        for name, channel in pack["channels"].items():
            out[(str(pack_label), str(name))] = channel
    return out


def _compare_pair(parent: dict[str, Any], child: dict[str, Any]) -> dict[str, Any]:
    parent_channels = _channels(parent)
    child_channels = _channels(child)
    rows: list[dict[str, Any]] = []
    max_channel_global_ratio = {key: 0.0 for key in COMPONENTS}
    max_interval_bound_ratio = {key: 0.0 for key in COMPONENTS}
    max_interval_k_ratio = {key: 0.0 for key in COMPONENTS}
    worst_interval_by_total: dict[str, Any] | None = None
    for key, p_ch in parent_channels.items():
        c_ch = child_channels[key]
        channel_global_ratio = {
            comp: _ratio(
                float(c_ch["global_sample_supremum_bound_by_component"][comp]),
                float(p_ch["global_sample_supremum_bound_by_component"][comp]),
            )
            for comp in COMPONENTS
        }
        for comp in COMPONENTS:
            max_channel_global_ratio[comp] = float(max(max_channel_global_ratio[comp], channel_global_ratio[comp]))
        for p_row, c_row in zip(p_ch["interval_rows"], c_ch["interval_rows"]):
            interval_bound_ratio = {
                comp: _ratio(
                    float(c_row["local_cp_contractive_bound_by_component"][comp]),
                    float(p_row["local_cp_contractive_bound_by_component"][comp]),
                )
                for comp in COMPONENTS
            }
            interval_k_ratio = {
                comp: _ratio(
                    float(c_row["sample_supremum_K_by_component"][comp]),
                    float(p_row["sample_supremum_K_by_component"][comp]),
                )
                for comp in COMPONENTS
            }
            for comp in COMPONENTS:
                max_interval_bound_ratio[comp] = float(max(max_interval_bound_ratio[comp], interval_bound_ratio[comp]))
                max_interval_k_ratio[comp] = float(max(max_interval_k_ratio[comp], interval_k_ratio[comp]))
            candidate = {
                "pack_label": key[0],
                "channel_name": key[1],
                "parent_step_index": int(p_row["parent_step_index"]),
                "L_left": float(p_row["L_left"]),
                "L_right": float(p_row["L_right"]),
                "total_bound_ratio_child_over_parent": float(interval_bound_ratio["total"]),
                "total_K_ratio_child_over_parent": float(interval_k_ratio["total"]),
                "parent_total_bound": float(p_row["local_cp_contractive_bound_by_component"]["total"]),
                "child_total_bound": float(c_row["local_cp_contractive_bound_by_component"]["total"]),
                "parent_total_K": float(p_row["sample_supremum_K_by_component"]["total"]),
                "child_total_K": float(c_row["sample_supremum_K_by_component"]["total"]),
            }
            rows.append(candidate)
            if worst_interval_by_total is None or candidate["total_bound_ratio_child_over_parent"] > float(
                worst_interval_by_total["total_bound_ratio_child_over_parent"]
            ):
                worst_interval_by_total = candidate
    rows.sort(key=lambda item: float(item["total_bound_ratio_child_over_parent"]), reverse=True)
    return {
        "parent_depth": int(parent["settings"]["dyadic_depth"]),
        "child_depth": int(child["settings"]["dyadic_depth"]),
        "max_channel_global_ratio": max_channel_global_ratio,
        "max_interval_bound_ratio": max_interval_bound_ratio,
        "max_interval_K_ratio": max_interval_k_ratio,
        "worst_interval_by_total_ratio": worst_interval_by_total,
        "top_interval_total_ratios": rows[:12],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit dyadic-depth stability of analytic K supremum candidates.")
    parser.add_argument(
        "--artifacts",
        nargs="+",
        required=True,
    )
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_depth_audit_py314_fastpc.json",
    )
    args = parser.parse_args()

    paths = [(ROOT / item).resolve() for item in args.artifacts]
    artifacts = [_load(path) for path in paths]
    comparisons: dict[str, Any] = {}
    for parent_path, child_path, parent, child in zip(paths[:-1], paths[1:], artifacts[:-1], artifacts[1:]):
        key = f"depth_{parent['settings']['dyadic_depth']}_to_{child['settings']['dyadic_depth']}"
        comparison = _compare_pair(parent, child)
        comparison["parent_artifact"] = str(parent_path.relative_to(ROOT))
        comparison["child_artifact"] = str(child_path.relative_to(ROOT))
        comparisons[key] = comparison
    summary = {
        key: {
            "max_channel_global_total_ratio": value["max_channel_global_ratio"]["total"],
            "max_interval_total_bound_ratio": value["max_interval_bound_ratio"]["total"],
            "max_interval_total_K_ratio": value["max_interval_K_ratio"]["total"],
            "worst_interval_by_total_ratio": value["worst_interval_by_total_ratio"],
        }
        for key, value in comparisons.items()
    }
    out = {
        "current_label": "route-free analytic K dyadic-depth stability audit, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "diagnostic_only": True,
        "source_limitation": "Depth stability of sampled supremum candidates is not an interval proof.",
        "artifacts": [str(path.relative_to(ROOT)) for path in paths],
        "summary": summary,
        "comparisons": comparisons,
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
