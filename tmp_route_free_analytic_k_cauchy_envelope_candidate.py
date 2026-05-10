from __future__ import annotations

import argparse
import heapq
import json
import math
from pathlib import Path
from typing import Any

from tmp_route_free_combined_kossakowski_step_bound_probe import COMPONENTS

ROOT = Path(__file__).resolve().parent


def _load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _targets(raw: str) -> tuple[float, ...]:
    values = tuple(float(item.strip()) for item in str(raw).split(",") if item.strip())
    if not values:
        raise ValueError("at least one target is required")
    if any(value <= 0.0 for value in values):
        raise ValueError("targets must be positive")
    return values


def _ratio(num: float, den: float) -> float:
    if den == 0.0:
        return 0.0 if num == 0.0 else float("inf")
    return float(num / den)


def _channels(artifact: dict[str, Any]) -> dict[tuple[str, str], dict[str, Any]]:
    out: dict[tuple[str, str], dict[str, Any]] = {}
    for pack_label, pack in artifact["packs"].items():
        for name, channel in pack["channels"].items():
            out[(str(pack_label), str(name))] = channel
    return out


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


def _tail_from_sequence(values: list[float], *, ratio_cap: float, default_tail_factor: float) -> dict[str, float | bool]:
    if len(values) < 3:
        raise ValueError("need at least three depth values for Cauchy-tail candidate")
    increments = [max(float(values[idx + 1]) - float(values[idx]), 0.0) for idx in range(len(values) - 1)]
    last_inc = float(increments[-1])
    prev_inc = float(increments[-2])
    observed_ratio = _ratio(last_inc, prev_inc)
    contraction_observed = bool(prev_inc > 0.0 and 0.0 <= observed_ratio < 1.0)
    if contraction_observed:
        capped_ratio = min(float(observed_ratio), float(ratio_cap))
        tail = last_inc * capped_ratio / max(1.0 - capped_ratio, 1.0e-300)
    else:
        capped_ratio = float("nan")
        tail = float(default_tail_factor) * last_inc
    return {
        "last_value": float(values[-1]),
        "previous_value": float(values[-2]),
        "last_increment": last_inc,
        "previous_increment": prev_inc,
        "observed_ratio": float(observed_ratio),
        "ratio_cap": float(ratio_cap),
        "contraction_observed": contraction_observed,
        "tail_candidate": float(tail),
        "envelope_value": float(values[-1] + tail),
    }


def _channel_envelope(
    *,
    key: tuple[str, str],
    depth_channels: list[dict[str, Any]],
    ratio_cap: float,
    default_tail_factor: float,
    targets: tuple[float, ...],
) -> dict[str, Any]:
    last = depth_channels[-1]
    interval_count = len(last["interval_rows"])
    local_bounds = {comp: [] for comp in COMPONENTS}
    max_envelope_k = {comp: 0.0 for comp in COMPONENTS}
    max_tail_over_last_increment = {comp: 0.0 for comp in COMPONENTS}
    failed_contraction_count = {comp: 0 for comp in COMPONENTS}
    rows: list[dict[str, Any]] = []
    for idx in range(interval_count):
        last_row = last["interval_rows"][idx]
        h = float(last_row["h"])
        comp_tail: dict[str, Any] = {}
        comp_bound: dict[str, float] = {}
        for comp in COMPONENTS:
            values = [
                float(ch["interval_rows"][idx]["sample_supremum_K_by_component"][comp])
                for ch in depth_channels
            ]
            tail = _tail_from_sequence(
                values,
                ratio_cap=float(ratio_cap),
                default_tail_factor=float(default_tail_factor),
            )
            if not bool(tail["contraction_observed"]):
                failed_contraction_count[comp] += 1
            last_inc = float(tail["last_increment"])
            tail_over_inc = float(tail["tail_candidate"]) / max(last_inc, 1.0e-300)
            max_tail_over_last_increment[comp] = float(max(max_tail_over_last_increment[comp], tail_over_inc))
            envelope_k = float(tail["envelope_value"])
            max_envelope_k[comp] = float(max(max_envelope_k[comp], envelope_k))
            bound = float(0.5 * envelope_k * h * h)
            comp_bound[comp] = bound
            local_bounds[comp].append(bound)
            comp_tail[comp] = tail
        rows.append(
            {
                "parent_step_index": int(last_row["parent_step_index"]),
                "L_left": float(last_row["L_left"]),
                "L_right": float(last_row["L_right"]),
                "h": h,
                "component_tail_candidates": comp_tail,
                "local_cauchy_envelope_bound_by_component": comp_bound,
            }
        )
    global_bounds = {comp: float(sum(local_bounds[comp])) for comp in COMPONENTS}
    adaptive = {
        str(float(target)): _greedy_subdivide(local_bounds["total"], float(target))
        for target in targets
    }
    return {
        "pack_label": key[0],
        "channel_name": key[1],
        "channel_type": str(last["channel_type"]),
        "is_antinu": bool(last["is_antinu"]),
        "parent_points": int(last["parent_points"]),
        "depths": [int(ch["dyadic_depth"]) for ch in depth_channels],
        "max_cauchy_envelope_K_by_component": max_envelope_k,
        "global_cauchy_envelope_bound_by_component": global_bounds,
        "max_tail_over_last_increment": max_tail_over_last_increment,
        "failed_contraction_count_by_component": failed_contraction_count,
        "candidate_by_target_epsilon": adaptive,
        "interval_rows": rows,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Build a sampled Cauchy-tail envelope candidate from dyadic K artifacts.")
    parser.add_argument("--artifacts", nargs="+", required=True)
    parser.add_argument("--ratio_cap", type=float, default=0.75)
    parser.add_argument("--default_tail_factor", type=float, default=2.0)
    parser.add_argument("--targets", default="0.25,0.1,0.05")
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_analytic_k_cauchy_envelope_candidate_py314_fastpc.json",
    )
    args = parser.parse_args()

    paths = [(ROOT / item).resolve() for item in args.artifacts]
    artifacts = [_load(path) for path in paths]
    targets = _targets(args.targets)
    depth_channels = [_channels(artifact) for artifact in artifacts]
    keys = sorted(depth_channels[-1])
    packs: dict[str, Any] = {}
    channels: list[dict[str, Any]] = []
    for key in keys:
        ch = _channel_envelope(
            key=key,
            depth_channels=[item[key] for item in depth_channels],
            ratio_cap=float(args.ratio_cap),
            default_tail_factor=float(args.default_tail_factor),
            targets=targets,
        )
        packs.setdefault(key[0], {"pack_label": key[0], "channel_count": 0, "channels": {}})
        packs[key[0]]["channels"][key[1]] = ch
        packs[key[0]]["channel_count"] = int(packs[key[0]]["channel_count"]) + 1
        channels.append(ch)
    target_summary: dict[str, Any] = {}
    for target in targets:
        tkey = str(float(target))
        selected = [channel["candidate_by_target_epsilon"][tkey] for channel in channels]
        target_summary[tkey] = {
            "target_epsilon": float(target),
            "max_adaptive_point_count": int(max(item["adaptive_point_count"] for item in selected)),
            "max_adaptive_substep_count": int(max(item["adaptive_substep_count"] for item in selected)),
            "max_subdivision_per_base_step": int(max(item["max_subdivision_per_base_step"] for item in selected)),
            "max_achieved_global_bound": float(max(item["achieved_global_bound"] for item in selected)),
            "max_uniform_substep_count": int(max(item["uniform_substep_count"] for item in selected)),
        }
    summary = {
        "depths": [int(artifact["settings"]["dyadic_depth"]) for artifact in artifacts],
        "ratio_cap": float(args.ratio_cap),
        "default_tail_factor": float(args.default_tail_factor),
        "channel_count": int(len(channels)),
        "max_cauchy_envelope_K_by_component": {
            comp: float(max(channel["max_cauchy_envelope_K_by_component"][comp] for channel in channels))
            for comp in COMPONENTS
        },
        "max_global_cauchy_envelope_bound_by_component": {
            comp: float(max(channel["global_cauchy_envelope_bound_by_component"][comp] for channel in channels))
            for comp in COMPONENTS
        },
        "max_tail_over_last_increment": {
            comp: float(max(channel["max_tail_over_last_increment"][comp] for channel in channels))
            for comp in COMPONENTS
        },
        "failed_contraction_count_by_component": {
            comp: int(sum(channel["failed_contraction_count_by_component"][comp] for channel in channels))
            for comp in COMPONENTS
        },
        "target_summary": target_summary,
    }
    out = {
        "current_label": "route-free analytic K Cauchy-tail envelope candidate, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "diagnostic_only": True,
        "source_limitation": "Cauchy-tail envelope is sampled a posteriori evidence, not an interval proof.",
        "artifacts": [str(path.relative_to(ROOT)) for path in paths],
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
