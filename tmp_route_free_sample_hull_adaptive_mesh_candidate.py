from __future__ import annotations

import argparse
import heapq
import json
import math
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


def _targets(raw: str) -> tuple[float, ...]:
    values = tuple(float(item.strip()) for item in str(raw).split(",") if item.strip())
    if not values:
        raise ValueError("at least one target is required")
    if any(value <= 0.0 for value in values):
        raise ValueError("targets must be positive")
    return values


def _greedy_subdivide(local_bounds: list[float], target: float) -> dict[str, Any]:
    base = [float(max(value, 0.0)) for value in local_bounds]
    subdivisions = [1 for _ in base]
    current = float(sum(base))
    heap: list[tuple[float, int]] = []
    for idx, value in enumerate(base):
        if value > 0.0:
            heapq.heappush(heap, (-(value / 2.0), idx))
    while current > float(target) and heap:
        neg_improvement, idx = heapq.heappop(heap)
        improvement = -float(neg_improvement)
        old_n = subdivisions[idx]
        current -= improvement
        new_n = old_n + 1
        subdivisions[idx] = new_n
        next_improvement = base[idx] / (float(new_n) * float(new_n + 1))
        heapq.heappush(heap, (-next_improvement, idx))
    achieved = [base[idx] / float(subdivisions[idx]) for idx in range(len(base))]
    uniform_factor = int(math.ceil(sum(base) / float(target))) if sum(base) > float(target) else 1
    return {
        "target_epsilon": float(target),
        "base_global_bound": float(sum(base)),
        "achieved_global_bound": float(sum(achieved)),
        "base_step_count": int(len(base)),
        "adaptive_substep_count": int(sum(subdivisions)),
        "adaptive_point_count": int(sum(subdivisions) + 1),
        "max_subdivision_per_base_step": int(max(subdivisions) if subdivisions else 0),
        "uniform_subdivision_factor": int(uniform_factor),
        "uniform_substep_count": int(uniform_factor * len(base)),
        "adaptive_over_uniform_substep_ratio": float(sum(subdivisions) / max(uniform_factor * len(base), 1)),
    }


def _channel_sample_hull(parent_channel: dict[str, Any], child_channel: dict[str, Any], targets: tuple[float, ...]) -> dict[str, Any]:
    parent_rows = parent_channel["step_rows"]
    child_rows = child_channel["step_rows"]
    if len(child_rows) != 2 * len(parent_rows):
        raise ValueError(
            f"nested row mismatch for {parent_channel['channel_name']}: "
            f"parent={len(parent_rows)} child={len(child_rows)}"
        )
    local_hull_bounds = {key: [] for key in COMPONENTS}
    local_parent_bounds = {key: [] for key in COMPONENTS}
    max_hull_over_parent_k = {key: 0.0 for key in COMPONENTS}
    interval_rows: list[dict[str, Any]] = []
    for idx, parent in enumerate(parent_rows):
        child_a = child_rows[2 * idx]
        child_b = child_rows[2 * idx + 1]
        h = float(parent["h"])
        parent_k = parent["sampled_K_by_component"]
        child_a_k = child_a["sampled_K_by_component"]
        child_b_k = child_b["sampled_K_by_component"]
        hull_k: dict[str, float] = {}
        hull_bound: dict[str, float] = {}
        parent_bound: dict[str, float] = {}
        hull_over_parent: dict[str, float] = {}
        for key in COMPONENTS:
            p_k = float(parent_k[key])
            h_k = float(max(p_k, float(child_a_k[key]), float(child_b_k[key])))
            hull_k[key] = h_k
            hull_bound[key] = float(0.5 * h_k * h * h)
            parent_bound[key] = float(parent["local_cp_contractive_bound_by_component"][key])
            if p_k == 0.0:
                ratio = 1.0 if h_k == 0.0 else float("inf")
            else:
                ratio = h_k / p_k
            hull_over_parent[key] = float(ratio)
            max_hull_over_parent_k[key] = float(max(max_hull_over_parent_k[key], ratio))
            local_hull_bounds[key].append(hull_bound[key])
            local_parent_bounds[key].append(parent_bound[key])
        interval_rows.append(
            {
                "parent_step_index": int(idx),
                "L_left": float(parent["L_left"]),
                "L_right": float(parent["L_right"]),
                "h": h,
                "parent_K": parent_k,
                "sample_hull_K": hull_k,
                "hull_over_parent_K_ratio": hull_over_parent,
                "parent_local_bound": parent_bound,
                "sample_hull_local_bound": hull_bound,
            }
        )
    parent_global = {key: float(sum(values)) for key, values in local_parent_bounds.items()}
    hull_global = {key: float(sum(values)) for key, values in local_hull_bounds.items()}
    adaptive = {
        str(float(target)): _greedy_subdivide(local_hull_bounds["total"], float(target))
        for target in targets
    }
    return {
        "pack_label": parent_channel["pack_label"],
        "channel_name": parent_channel["channel_name"],
        "channel_type": parent_channel["channel_type"],
        "parent_runtime_points": int(parent_channel["runtime_points"]),
        "child_runtime_points": int(child_channel["runtime_points"]),
        "parent_global_bound_by_component": parent_global,
        "sample_hull_global_bound_by_component": hull_global,
        "sample_hull_over_parent_global_bound_ratio": {
            key: float(hull_global[key] / max(parent_global[key], 1.0e-300))
            for key in COMPONENTS
        },
        "max_hull_over_parent_K_ratio": max_hull_over_parent_k,
        "candidate_by_target_epsilon": adaptive,
        "interval_rows": interval_rows,
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Diagnostic adaptive mesh candidate using nested sample-hull combined K."
    )
    parser.add_argument(
        "--parent_json",
        default="out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_129_py314_fastpc.json",
    )
    parser.add_argument(
        "--child_json",
        default="out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_257_py314_fastpc.json",
    )
    parser.add_argument("--targets", default="0.25,0.1,0.05")
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_sample_hull_adaptive_mesh_candidate_129_257_py314_fastpc.json",
    )
    args = parser.parse_args()

    parent_path = (ROOT / args.parent_json).resolve()
    child_path = (ROOT / args.child_json).resolve()
    parent = _load_json(parent_path)
    child = _load_json(child_path)
    targets = _targets(args.targets)
    if int(child["settings"]["points"]) != 2 * (int(parent["settings"]["points"]) - 1) + 1:
        raise ValueError("child artifact must be the exact nested refinement of parent artifact")

    packs: dict[str, Any] = {}
    channels: list[dict[str, Any]] = []
    for pack_label, parent_pack in parent["packs"].items():
        child_pack = child["packs"][pack_label]
        pack_channels = {
            name: _channel_sample_hull(parent_channel, child_pack["channels"][name], targets)
            for name, parent_channel in parent_pack["channels"].items()
        }
        packs[pack_label] = {
            "pack_label": pack_label,
            "channel_count": int(len(pack_channels)),
            "channels": pack_channels,
        }
        channels.extend(pack_channels.values())

    target_summary: dict[str, Any] = {}
    for target in targets:
        key = str(float(target))
        selected = [channel["candidate_by_target_epsilon"][key] for channel in channels]
        target_summary[key] = {
            "target_epsilon": float(target),
            "max_adaptive_point_count": int(max(item["adaptive_point_count"] for item in selected)),
            "max_adaptive_substep_count": int(max(item["adaptive_substep_count"] for item in selected)),
            "max_subdivision_per_base_step": int(max(item["max_subdivision_per_base_step"] for item in selected)),
            "max_achieved_global_bound": float(max(item["achieved_global_bound"] for item in selected)),
            "max_uniform_substep_count": int(max(item["uniform_substep_count"] for item in selected)),
        }

    summary = {
        "parent_points": int(parent["settings"]["points"]),
        "child_points": int(child["settings"]["points"]),
        "max_sample_hull_global_total_bound": float(
            max(channel["sample_hull_global_bound_by_component"]["total"] for channel in channels)
        ),
        "max_parent_global_total_bound": float(
            max(channel["parent_global_bound_by_component"]["total"] for channel in channels)
        ),
        "max_sample_hull_over_parent_global_total_ratio": float(
            max(channel["sample_hull_over_parent_global_bound_ratio"]["total"] for channel in channels)
        ),
        "max_hull_over_parent_K_ratio_total": float(
            max(channel["max_hull_over_parent_K_ratio"]["total"] for channel in channels)
        ),
        "max_hull_over_parent_K_ratio_kossakowski": float(
            max(channel["max_hull_over_parent_K_ratio"]["kossakowski_dissipator_nuclear"] for channel in channels)
        ),
        "target_summary": target_summary,
    }
    out = {
        "current_label": "route-free sample-hull adaptive mesh candidate, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "diagnostic_only": True,
        "active_path_change": "none",
        "source_limitation": "Uses nested finite samples to form a sample hull. This is not an interval proof and must not be promoted as certified.",
        "parent_json": str(parent_path.relative_to(ROOT)),
        "child_json": str(child_path.relative_to(ROOT)),
        "summary": summary,
        "packs": packs,
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
