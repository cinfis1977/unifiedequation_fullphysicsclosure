from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np

from tmp_route_free_broad_validation_adapter import _load_json
from tmp_route_free_damping_matrix_modulus_probe import channel_points_and_objects
from tmp_route_free_t2k_validation_adapter import PMNSParams, _assert_gate_passed
from tmp_route_free_trace_norm_operator_modulus_probe import ROOT, _default_x0, _op_norm


COMPONENTS: tuple[str, ...] = (
    "system_hamiltonian",
    "auxiliary_hamiltonian",
    "interaction_hamiltonian",
    "kossakowski_dissipator_nuclear",
    "total",
)


def _nuclear_norm(a: np.ndarray) -> float:
    return float(np.linalg.norm(np.asarray(a, dtype=np.complex128), ord="nuc"))


def _pair_component_bounds(left_point: Any, right_point: Any, left_obj: Any, right_obj: Any) -> dict[str, float]:
    system = 2.0 * _op_norm(right_obj.h_system - left_obj.h_system)
    auxiliary = 2.0 * _op_norm(right_obj.h_auxiliary - left_obj.h_auxiliary)
    interaction = 2.0 * _op_norm(right_obj.h_interaction - left_obj.h_interaction)
    damping_delta = np.asarray(right_point.damping_matrix - left_point.damping_matrix, dtype=np.complex128)
    dissipator = 2.0 * _nuclear_norm(damping_delta)
    total = system + auxiliary + interaction + dissipator
    return {
        "system_hamiltonian": float(system),
        "auxiliary_hamiltonian": float(auxiliary),
        "interaction_hamiltonian": float(interaction),
        "kossakowski_dissipator_nuclear": float(dissipator),
        "total": float(total),
    }


def _zero_components() -> dict[str, float]:
    return {key: 0.0 for key in COMPONENTS}


def _combine_max(a: dict[str, float], b: dict[str, float]) -> dict[str, float]:
    return {key: float(max(a[key], b[key])) for key in COMPONENTS}


def _scale(a: dict[str, float], factor: float) -> dict[str, float]:
    return {key: float(value * float(factor)) for key, value in a.items()}


def channel_combined_bound(
    *,
    pack: dict[str, Any],
    pack_label: str,
    channel: dict[str, Any],
    base_params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> dict[str, Any]:
    grid, energy_points, objects = channel_points_and_objects(
        pack=pack,
        channel=channel,
        base_params=base_params,
        points=int(points),
        mu_w=float(mu_w),
        x0=x0,
    )
    max_k = _zero_components()
    global_bounds = _zero_components()
    rows: list[dict[str, Any]] = []
    for coarse_idx in range(int(points) - 1):
        left_idx = 2 * coarse_idx
        mid_idx = left_idx + 1
        right_idx = left_idx + 2
        h = float(grid[right_idx] - grid[left_idx])
        half_h = 0.5 * h
        lm = _pair_component_bounds(energy_points[left_idx], energy_points[mid_idx], objects[left_idx], objects[mid_idx])
        mr = _pair_component_bounds(energy_points[mid_idx], energy_points[right_idx], objects[mid_idx], objects[right_idx])
        step_k = _combine_max(_scale(lm, 1.0 / max(half_h, 1.0e-300)), _scale(mr, 1.0 / max(half_h, 1.0e-300)))
        local_bounds = _scale(step_k, 0.5 * h * h)
        for key in COMPONENTS:
            max_k[key] = float(max(max_k[key], step_k[key]))
            global_bounds[key] = float(global_bounds[key] + local_bounds[key])
        rows.append(
            {
                "step_index": int(coarse_idx),
                "L_left": float(grid[left_idx]),
                "L_mid": float(grid[mid_idx]),
                "L_right": float(grid[right_idx]),
                "h": h,
                "left_mid_component_bounds": lm,
                "mid_right_component_bounds": mr,
                "sampled_K_by_component": step_k,
                "local_cp_contractive_bound_by_component": local_bounds,
            }
        )
    dominant = max((key for key in COMPONENTS if key != "total"), key=lambda key: global_bounds[key])
    return {
        "pack_label": pack_label,
        "channel_name": str(channel["name"]),
        "channel_type": str(channel["type"]),
        "is_antinu": bool(channel.get("is_antinu", False)),
        "runtime_points": int(points),
        "midpoint_sample_points": int(grid.size),
        "mesh_h_max": float(max(row["h"] for row in rows)),
        "max_sampled_K_by_component": max_k,
        "global_cp_contractive_bound_by_component": global_bounds,
        "dominant_non_total_component": dominant,
        "dominant_non_total_component_bound": float(global_bounds[dominant]),
        "step_rows": rows,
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
        str(channel["name"]): channel_combined_bound(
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


def _summary(channels: list[dict[str, Any]]) -> dict[str, Any]:
    component_global = {
        key: float(max(channel["global_cp_contractive_bound_by_component"][key] for channel in channels))
        for key in COMPONENTS
    }
    component_k = {
        key: float(max(channel["max_sampled_K_by_component"][key] for channel in channels))
        for key in COMPONENTS
    }
    dominant_counts: dict[str, int] = {}
    for channel in channels:
        key = str(channel["dominant_non_total_component"])
        dominant_counts[key] = int(dominant_counts.get(key, 0) + 1)
    return {
        "channel_count": int(len(channels)),
        "max_sampled_K_by_component": component_k,
        "max_global_cp_contractive_bound_by_component": component_global,
        "dominant_non_total_component_counts": dominant_counts,
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Diagnostic combined Hamiltonian + Kossakowski frozen-step bound probe."
    )
    parser.add_argument("--nova_pack", default="nova_channels_official_merged_v1.json")
    parser.add_argument("--minos_pack", default="minos_channels_hybrid_v1.json")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--points", type=int, default=33)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_33_py314_fastpc.json",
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
        "current_label": "route-free combined Kossakowski step-bound probe, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "diagnostic_only": True,
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "active_path_change": "none",
        "theorem_form": {
            "hamiltonian_components": "||-i[Delta H, .]||_{1->1} <= 2||Delta H||_op",
            "dissipator_component": "||D_C-D_D||_{1->1} <= 2||C-D||_*",
            "local_bound": "0.5 * K_i * h_i^2",
            "global_bound": "sum_i local_bound_i by CP trace-norm contraction",
            "limitation": "K_i is midpoint-sampled, not interval-enclosed.",
        },
        "settings": {
            "points": int(args.points),
            "midpoint_sample_points_per_channel": int(2 * (int(args.points) - 1) + 1),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
        },
        "summary": _summary(channels),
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
