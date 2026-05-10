from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from tmp_route_free_broad_validation_adapter import _load_json
from tmp_route_free_t2k_validation_adapter import PMNSParams, _assert_gate_passed
from tmp_route_free_trace_norm_operator_modulus_probe import (
    ROOT,
    _default_x0,
    _op_norm,
    channel_objects,
    generator_difference_trace_norm_bound,
)
from weak_route_free_energy_frame_enlarged_cp_dynamics_v1 import RouteFreeEnergyFrameEnlargedCPObject


def _component_pair_bounds(
    left: RouteFreeEnergyFrameEnlargedCPObject,
    right: RouteFreeEnergyFrameEnlargedCPObject,
) -> dict[str, float]:
    if len(left.collapse_ops_joint) != len(right.collapse_ops_joint):
        raise ValueError("collapse operator counts must match")
    system = 2.0 * _op_norm(right.h_system - left.h_system)
    auxiliary = 2.0 * _op_norm(right.h_auxiliary - left.h_auxiliary)
    interaction = 2.0 * _op_norm(right.h_interaction - left.h_interaction)
    joint_direct = 2.0 * _op_norm(right.h_joint - left.h_joint)
    collapse = 0.0
    for l_left, l_right in zip(left.collapse_ops_joint, right.collapse_ops_joint):
        delta_norm = _op_norm(l_right - l_left)
        collapse += 2.0 * delta_norm * (_op_norm(l_left) + _op_norm(l_right))
    total_direct = generator_difference_trace_norm_bound(left, right)["total_trace_norm_bound"]
    total_component_sum = system + auxiliary + interaction + collapse
    return {
        "system_hamiltonian": float(system),
        "auxiliary_hamiltonian": float(auxiliary),
        "interaction_hamiltonian": float(interaction),
        "joint_hamiltonian_direct": float(joint_direct),
        "collapse_dissipator": float(collapse),
        "total_direct": float(total_direct),
        "total_component_sum": float(total_component_sum),
    }


def _merge_max(a: dict[str, float], b: dict[str, float]) -> dict[str, float]:
    keys = set(a) | set(b)
    return {key: float(max(a.get(key, 0.0), b.get(key, 0.0))) for key in keys}


def _scale(bounds: dict[str, float], factor: float) -> dict[str, float]:
    return {key: float(value * factor) for key, value in bounds.items()}


def _empty_component_totals() -> dict[str, float]:
    return {
        "system_hamiltonian": 0.0,
        "auxiliary_hamiltonian": 0.0,
        "interaction_hamiltonian": 0.0,
        "joint_hamiltonian_direct": 0.0,
        "collapse_dissipator": 0.0,
        "total_direct": 0.0,
        "total_component_sum": 0.0,
    }


PHYSICAL_COMPONENTS: tuple[str, ...] = (
    "system_hamiltonian",
    "auxiliary_hamiltonian",
    "interaction_hamiltonian",
    "collapse_dissipator",
)


def channel_component_audit(
    *,
    pack: dict[str, Any],
    pack_label: str,
    channel: dict[str, Any],
    base_params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> dict[str, Any]:
    grid, objects = channel_objects(
        pack=pack,
        channel=channel,
        base_params=base_params,
        points=int(points),
        mu_w=float(mu_w),
        x0=x0,
    )
    max_k = _empty_component_totals()
    global_bounds = _empty_component_totals()
    rows: list[dict[str, Any]] = []
    for coarse_idx in range(int(points) - 1):
        left_idx = 2 * coarse_idx
        mid_idx = left_idx + 1
        right_idx = left_idx + 2
        h = float(grid[right_idx] - grid[left_idx])
        half_h = 0.5 * h
        lm = _component_pair_bounds(objects[left_idx], objects[mid_idx])
        mr = _component_pair_bounds(objects[mid_idx], objects[right_idx])
        step_k = _merge_max(_scale(lm, 1.0 / max(half_h, 1.0e-300)), _scale(mr, 1.0 / max(half_h, 1.0e-300)))
        step_bounds = _scale(step_k, 0.5 * h * h)
        for key, value in step_k.items():
            max_k[key] = float(max(max_k.get(key, 0.0), value))
        for key, value in step_bounds.items():
            global_bounds[key] = float(global_bounds.get(key, 0.0) + value)
        rows.append(
            {
                "step_index": int(coarse_idx),
                "L_left": float(grid[left_idx]),
                "L_mid": float(grid[mid_idx]),
                "L_right": float(grid[right_idx]),
                "h": h,
                "left_mid_component_difference_bounds": lm,
                "mid_right_component_difference_bounds": mr,
                "sampled_K_by_component": step_k,
                "local_cp_contractive_bound_by_component": step_bounds,
            }
        )
    dominant_key = max(global_bounds, key=lambda key: global_bounds[key])
    dominant_physical_key = max(PHYSICAL_COMPONENTS, key=lambda key: global_bounds[key])
    return {
        "pack_label": pack_label,
        "channel_name": str(channel["name"]),
        "channel_type": str(channel["type"]),
        "is_antinu": bool(channel.get("is_antinu", False)),
        "runtime_points": int(points),
        "midpoint_sample_points": int(grid.size),
        "step_count": int(points) - 1,
        "mesh_h_max": float(max(row["h"] for row in rows)),
        "max_sampled_K_by_component": max_k,
        "global_cp_contractive_bound_by_component": global_bounds,
        "dominant_global_component": dominant_key,
        "dominant_global_component_bound": float(global_bounds[dominant_key]),
        "dominant_physical_component": dominant_physical_key,
        "dominant_physical_component_bound": float(global_bounds[dominant_physical_key]),
        "step_component_rows": rows,
    }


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
    channels = {
        str(channel["name"]): channel_component_audit(
            pack=pack,
            pack_label=pack_label,
            channel=channel,
            base_params=base_params,
            points=int(points),
            mu_w=float(mu_w),
            x0=x0,
        )
        for channel in pack.get("channels", [])
    }
    return {
        "pack_label": pack_label,
        "pack_path": str(pack_path.relative_to(ROOT)),
        "meta": pack.get("meta", {}),
        "channel_count": int(len(channels)),
        "channels": channels,
    }


def _global_component_summary(channels: list[dict[str, Any]]) -> dict[str, Any]:
    component_max: dict[str, float] = _empty_component_totals()
    component_global_max: dict[str, float] = _empty_component_totals()
    dominant_counts: dict[str, int] = {}
    dominant_physical_counts: dict[str, int] = {}
    for channel in channels:
        for key, value in channel["max_sampled_K_by_component"].items():
            component_max[key] = float(max(component_max.get(key, 0.0), float(value)))
        for key, value in channel["global_cp_contractive_bound_by_component"].items():
            component_global_max[key] = float(max(component_global_max.get(key, 0.0), float(value)))
        dom = str(channel["dominant_global_component"])
        dominant_counts[dom] = int(dominant_counts.get(dom, 0) + 1)
        physical_dom = str(channel["dominant_physical_component"])
        dominant_physical_counts[physical_dom] = int(dominant_physical_counts.get(physical_dom, 0) + 1)
    worst_key = max(component_global_max, key=lambda key: component_global_max[key])
    worst_physical_key = max(PHYSICAL_COMPONENTS, key=lambda key: component_global_max[key])
    return {
        "max_sampled_K_by_component": component_max,
        "max_global_cp_contractive_bound_by_component": component_global_max,
        "dominant_component_counts": dominant_counts,
        "dominant_physical_component_counts": dominant_physical_counts,
        "worst_component_by_global_bound": worst_key,
        "worst_component_global_bound": float(component_global_max[worst_key]),
        "worst_physical_component_by_global_bound": worst_physical_key,
        "worst_physical_component_global_bound": float(component_global_max[worst_physical_key]),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Diagnostic component audit for route-free trace-norm operator modulus."
    )
    parser.add_argument("--nova_pack", default="nova_channels_official_merged_v1.json")
    parser.add_argument("--minos_pack", default="minos_channels_hybrid_v1.json")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--points", type=int, default=33)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_operator_modulus_component_audit_33_py314_fastpc.json",
    )
    args = parser.parse_args()

    gate = _assert_gate_passed()
    base_params = PMNSParams()
    x0 = _default_x0()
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
    channels = [channel for pack in packs.values() for channel in pack["channels"].values()]
    out = {
        "current_label": "route-free operator-modulus component audit, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "diagnostic_only": True,
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "active_path_change": "none",
        "settings": {
            "points": int(args.points),
            "midpoint_sample_points_per_channel": int(2 * (int(args.points) - 1) + 1),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
        },
        "summary": _global_component_summary(channels),
        "packs": packs,
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps(out["summary"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
