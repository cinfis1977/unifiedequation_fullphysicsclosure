from __future__ import annotations

import argparse
import heapq
import json
import math
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parent


def _load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _as_targets(raw: str) -> tuple[float, ...]:
    values = tuple(float(item.strip()) for item in str(raw).split(",") if item.strip())
    if not values:
        raise ValueError("at least one target epsilon is required")
    if any(value <= 0.0 for value in values):
        raise ValueError("target epsilons must be positive")
    return values


def _greedy_subdivide(local_bounds: list[float], target: float) -> dict[str, Any]:
    bounds = [float(max(value, 0.0)) for value in local_bounds]
    subdivisions = [1 for _ in bounds]
    current = float(sum(bounds))
    heap: list[tuple[float, int]] = []
    for idx, value in enumerate(bounds):
        if value <= 0.0:
            continue
        improvement = value / 2.0
        heapq.heappush(heap, (-improvement, idx))
    while current > float(target) and heap:
        neg_improvement, idx = heapq.heappop(heap)
        improvement = -float(neg_improvement)
        n_old = subdivisions[idx]
        current -= improvement
        n_new = n_old + 1
        subdivisions[idx] = n_new
        next_improvement = bounds[idx] / (float(n_new) * float(n_new + 1))
        heapq.heappush(heap, (-next_improvement, idx))
    achieved_terms = [bounds[idx] / float(subdivisions[idx]) for idx in range(len(bounds))]
    total_substeps = int(sum(subdivisions))
    uniform_factor = int(math.ceil(sum(bounds) / float(target))) if sum(bounds) > float(target) else 1
    top_intervals = sorted(
        (
            {
                "base_step_index": int(idx),
                "base_local_bound": float(bounds[idx]),
                "subdivision_count": int(subdivisions[idx]),
                "achieved_local_bound": float(achieved_terms[idx]),
            }
            for idx in range(len(bounds))
        ),
        key=lambda row: (int(row["subdivision_count"]), float(row["base_local_bound"])),
        reverse=True,
    )[:10]
    return {
        "target_epsilon": float(target),
        "base_global_bound": float(sum(bounds)),
        "achieved_global_bound": float(sum(achieved_terms)),
        "base_step_count": int(len(bounds)),
        "adaptive_substep_count": total_substeps,
        "adaptive_point_count": total_substeps + 1,
        "max_subdivision_per_base_step": int(max(subdivisions) if subdivisions else 0),
        "mean_subdivision_per_base_step": float(total_substeps / max(len(bounds), 1)),
        "uniform_subdivision_factor": uniform_factor,
        "uniform_substep_count": int(uniform_factor * len(bounds)),
        "adaptive_over_uniform_substep_ratio": float(total_substeps / max(uniform_factor * len(bounds), 1)),
        "top_refined_intervals": top_intervals,
    }


def _channel_candidates(channel: dict[str, Any], targets: tuple[float, ...]) -> dict[str, Any]:
    rows = channel["step_rows"]
    local_total = [
        float(row["local_cp_contractive_bound_by_component"]["total"])
        for row in rows
    ]
    local_aux = [
        float(row["local_cp_contractive_bound_by_component"]["auxiliary_hamiltonian"])
        for row in rows
    ]
    local_koss = [
        float(row["local_cp_contractive_bound_by_component"]["kossakowski_dissipator_nuclear"])
        for row in rows
    ]
    candidates = {
        str(target): _greedy_subdivide(local_total, float(target))
        for target in targets
    }
    return {
        "pack_label": channel["pack_label"],
        "channel_name": channel["channel_name"],
        "channel_type": channel["channel_type"],
        "is_antinu": bool(channel["is_antinu"]),
        "source_runtime_points": int(channel["runtime_points"]),
        "source_base_step_count": int(len(rows)),
        "source_total_bound": float(sum(local_total)),
        "source_auxiliary_hamiltonian_bound": float(sum(local_aux)),
        "source_kossakowski_dissipator_bound": float(sum(local_koss)),
        "dominant_non_total_component": channel["dominant_non_total_component"],
        "candidate_by_target_epsilon": candidates,
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Diagnostic adaptive mesh candidate from combined Kossakowski step bounds."
    )
    parser.add_argument(
        "--source_json",
        default="out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_129_py314_fastpc.json",
    )
    parser.add_argument("--targets", default="0.25,0.1,0.05")
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_adaptive_mesh_candidate_from_129_py314_fastpc.json",
    )
    args = parser.parse_args()

    source_path = (ROOT / args.source_json).resolve()
    source = _load_json(source_path)
    targets = _as_targets(args.targets)
    packs: dict[str, Any] = {}
    channels_flat: list[dict[str, Any]] = []
    for pack_label, pack in source["packs"].items():
        pack_channels = {
            name: _channel_candidates(channel, targets)
            for name, channel in pack["channels"].items()
        }
        packs[pack_label] = {
            "pack_label": pack_label,
            "channel_count": int(len(pack_channels)),
            "channels": pack_channels,
        }
        channels_flat.extend(pack_channels.values())

    target_summaries: dict[str, Any] = {}
    for target in targets:
        key = str(float(target))
        selected = [channel["candidate_by_target_epsilon"][key] for channel in channels_flat]
        target_summaries[key] = {
            "target_epsilon": float(target),
            "max_adaptive_point_count": int(max(item["adaptive_point_count"] for item in selected)),
            "max_adaptive_substep_count": int(max(item["adaptive_substep_count"] for item in selected)),
            "max_subdivision_per_base_step": int(max(item["max_subdivision_per_base_step"] for item in selected)),
            "max_achieved_global_bound": float(max(item["achieved_global_bound"] for item in selected)),
            "max_uniform_substep_count": int(max(item["uniform_substep_count"] for item in selected)),
            "min_adaptive_over_uniform_substep_ratio": float(
                min(item["adaptive_over_uniform_substep_ratio"] for item in selected)
            ),
            "max_adaptive_over_uniform_substep_ratio": float(
                max(item["adaptive_over_uniform_substep_ratio"] for item in selected)
            ),
        }

    out = {
        "current_label": "route-free adaptive mesh certificate candidate, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "diagnostic_only": True,
        "active_path_change": "none",
        "source_json": str(source_path.relative_to(ROOT)),
        "source_limitation": "Uses midpoint-sampled combined K_i from the source artifact. This is an adaptive mesh candidate, not an interval-enclosed certificate.",
        "theorem_target": "Replace midpoint-sampled K_i by interval-enclosed K_i, then promote the adaptive mesh only after certification.",
        "targets": [float(target) for target in targets],
        "summary_by_target_epsilon": target_summaries,
        "packs": packs,
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps(out["summary_by_target_epsilon"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
