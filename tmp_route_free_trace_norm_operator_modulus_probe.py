from __future__ import annotations

import argparse
import json
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from tmp_route_free_broad_validation_adapter import (
    _channel_electron_fraction,
    _channel_matter_density,
    _load_json,
    _pack_baseline,
)
from tmp_route_free_t2k_validation_adapter import PMNSParams, _assert_gate_passed, pmns_hamiltonian_per_km, representative_energy
from weak_route_free_active_theorem_path_v1 import (
    RouteFreeEnergyFrameChannel,
    RouteFreeIntrinsicSubstrateParams,
    fixed_energy_frame_edge_ops,
    intrinsic_substrate_rhs,
)
from weak_route_free_energy_frame_cp_v1 import energy_frame_points
from weak_route_free_energy_frame_enlarged_cp_dynamics_v1 import (
    RouteFreeEnergyFrameEnlargedCPObject,
    energy_frame_enlarged_cp_object,
)
from weak_route_free_energy_frame_runtime_v1 import build_energy_frame_runtime_inputs


ROOT = Path(__file__).resolve().parent


def _op_norm(a: np.ndarray) -> float:
    return float(np.linalg.norm(np.asarray(a, dtype=np.complex128), ord=2))


def _default_x0() -> np.ndarray:
    return np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)


def _channel_params(pack: dict[str, Any], channel: dict[str, Any], base_params: PMNSParams) -> PMNSParams:
    return replace(
        base_params,
        matter_density=_channel_matter_density(pack, channel, base_params.matter_density),
        electron_fraction=_channel_electron_fraction(pack, channel, base_params.electron_fraction),
    )


def generator_trace_norm_bound(obj: RouteFreeEnergyFrameEnlargedCPObject) -> float:
    h_bound = 2.0 * _op_norm(obj.h_joint)
    d_bound = 0.0
    for collapse in obj.collapse_ops_joint:
        norm_l = _op_norm(collapse)
        d_bound += 2.0 * norm_l * norm_l
    return float(h_bound + d_bound)


def generator_difference_trace_norm_bound(
    left: RouteFreeEnergyFrameEnlargedCPObject,
    right: RouteFreeEnergyFrameEnlargedCPObject,
) -> dict[str, float]:
    if len(left.collapse_ops_joint) != len(right.collapse_ops_joint):
        raise ValueError("collapse operator counts must match")
    h_delta = np.asarray(right.h_joint - left.h_joint, dtype=np.complex128)
    h_bound = 2.0 * _op_norm(h_delta)
    d_bound = 0.0
    max_collapse_delta = 0.0
    for l_left, l_right in zip(left.collapse_ops_joint, right.collapse_ops_joint):
        delta = np.asarray(l_right - l_left, dtype=np.complex128)
        delta_norm = _op_norm(delta)
        max_collapse_delta = max(max_collapse_delta, delta_norm)
        d_bound += 2.0 * delta_norm * (_op_norm(l_left) + _op_norm(l_right))
    return {
        "hamiltonian_trace_norm_bound": float(h_bound),
        "dissipator_trace_norm_bound": float(d_bound),
        "total_trace_norm_bound": float(h_bound + d_bound),
        "max_collapse_operator_delta_norm": float(max_collapse_delta),
    }


def channel_objects(
    *,
    pack: dict[str, Any],
    channel: dict[str, Any],
    base_params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> tuple[np.ndarray, tuple[RouteFreeEnergyFrameEnlargedCPObject, ...]]:
    channel_type = str(channel["type"])
    baseline_km = float(channel.get("baseline_km", _pack_baseline(pack, 295.0)))
    is_antinu = bool(channel.get("is_antinu", False))
    params = _channel_params(pack, channel, base_params)
    energy = representative_energy(channel)
    rf_channel = RouteFreeEnergyFrameChannel(
        channel_type=channel_type,
        source_flavor=1,
        target_flavor=0 if channel_type == "appearance" else 1,
    )

    def h_sm_fn(_L: float, _x: np.ndarray, e_gev: float) -> np.ndarray:
        return pmns_hamiltonian_per_km(float(e_gev), params, is_antinu=is_antinu)

    substrate_params = RouteFreeIntrinsicSubstrateParams()

    def substrate_rhs(L: float, x: np.ndarray) -> np.ndarray:
        return intrinsic_substrate_rhs(float(L), x, substrate_params)

    # Include midpoints so the per-interval modulus is sampled at left, middle,
    # and right without changing the active runtime mesh.
    runtime_points = int(points)
    dense_points = 2 * (runtime_points - 1) + 1
    grid = np.linspace(0.0, baseline_km, dense_points, dtype=float)
    _, states, h_systems = build_energy_frame_runtime_inputs(
        energy_gev=float(energy),
        L_grid=grid,
        channel=rf_channel,
        mu_w=float(mu_w),
        x0=x0,
        substrate_rhs=substrate_rhs,
        h_sm_fn=h_sm_fn,
    )
    ops = fixed_energy_frame_edge_ops(rf_channel)
    energy_points = energy_frame_points(states, ops, L_grid=grid)
    objects = tuple(
        energy_frame_enlarged_cp_object(point, ops, h_system=h_system)
        for point, h_system in zip(energy_points, h_systems)
    )
    return grid, objects


def channel_modulus_certificate(
    *,
    pack: dict[str, Any],
    pack_label: str,
    channel: dict[str, Any],
    base_params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> dict[str, Any]:
    name = str(channel["name"])
    channel_type = str(channel["type"])
    baseline_km = float(channel.get("baseline_km", _pack_baseline(pack, 295.0)))
    energy = representative_energy(channel)
    grid, objects = channel_objects(
        pack=pack,
        channel=channel,
        base_params=base_params,
        points=int(points),
        mu_w=float(mu_w),
        x0=x0,
    )
    rows: list[dict[str, Any]] = []
    local_bounds: list[float] = []
    k_samples: list[float] = []
    relative_variations: list[float] = []
    for coarse_idx in range(int(points) - 1):
        left_idx = 2 * coarse_idx
        mid_idx = left_idx + 1
        right_idx = left_idx + 2
        h = float(grid[right_idx] - grid[left_idx])
        half_h = 0.5 * h
        left = objects[left_idx]
        mid = objects[mid_idx]
        right = objects[right_idx]
        lm = generator_difference_trace_norm_bound(left, mid)
        mr = generator_difference_trace_norm_bound(mid, right)
        lr = generator_difference_trace_norm_bound(left, right)
        k_left_mid = float(lm["total_trace_norm_bound"] / max(half_h, 1.0e-300))
        k_mid_right = float(mr["total_trace_norm_bound"] / max(half_h, 1.0e-300))
        k_sample = max(k_left_mid, k_mid_right)
        local_bound = 0.5 * k_sample * h * h
        g_left = generator_trace_norm_bound(left)
        g_right = generator_trace_norm_bound(right)
        rel = float(lr["total_trace_norm_bound"] / max(g_left, g_right, 1.0e-300))
        k_samples.append(k_sample)
        local_bounds.append(local_bound)
        relative_variations.append(rel)
        rows.append(
            {
                "step_index": int(coarse_idx),
                "L_left": float(grid[left_idx]),
                "L_mid": float(grid[mid_idx]),
                "L_right": float(grid[right_idx]),
                "h": h,
                "generator_trace_norm_bound_left": float(g_left),
                "generator_trace_norm_bound_right": float(g_right),
                "left_mid_difference_bound": lm,
                "mid_right_difference_bound": mr,
                "left_right_difference_bound": lr,
                "sampled_operator_modulus_K_trace": float(k_sample),
                "local_cp_contractive_error_bound": float(local_bound),
                "relative_generator_variation_trace_bound": rel,
            }
        )
    return {
        "pack_label": pack_label,
        "channel_name": name,
        "channel_type": channel_type,
        "is_antinu": bool(channel.get("is_antinu", False)),
        "baseline_km": baseline_km,
        "energy_gev": float(energy),
        "runtime_points": int(points),
        "midpoint_sample_points": int(grid.size),
        "step_count": int(points) - 1,
        "mesh_h_max": float(max(row["h"] for row in rows)),
        "max_sampled_operator_modulus_K_trace": float(max(k_samples)),
        "max_local_cp_contractive_error_bound": float(max(local_bounds)),
        "global_cp_contractive_error_bound": float(sum(local_bounds)),
        "max_relative_generator_variation_trace_bound": float(max(relative_variations)),
        "step_certificates": rows,
    }


def evaluate_pack_modulus(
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
        str(channel["name"]): channel_modulus_certificate(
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


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Diagnostic trace-norm operator modulus probe for route-free frozen steps."
    )
    parser.add_argument("--nova_pack", default="nova_channels_official_merged_v1.json")
    parser.add_argument("--minos_pack", default="minos_channels_hybrid_v1.json")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--points", type=int, default=33)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_trace_norm_operator_modulus_33_py314_fastpc.json",
    )
    args = parser.parse_args()

    gate = _assert_gate_passed()
    base_params = PMNSParams()
    x0 = _default_x0()
    packs = {
        "NOvA": evaluate_pack_modulus(
            pack_path=(ROOT / args.nova_pack).resolve(),
            pack_label="NOvA",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
        "MINOS": evaluate_pack_modulus(
            pack_path=(ROOT / args.minos_pack).resolve(),
            pack_label="MINOS",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
        "T2K": evaluate_pack_modulus(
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
        "current_label": "route-free trace-norm operator modulus probe, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "diagnostic_only": True,
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "theorem_form": {
            "hamiltonian_bound": "||-i[Delta H, .]||_{1->1} <= 2 ||Delta H||_op",
            "dissipator_difference_bound": "||D_L - D_M||_{1->1} <= 2 ||L-M||_op (||L||_op + ||M||_op)",
            "local_cp_contractive_error_bound": "0.5 * K_i * h_i^2 using midpoint-sampled K_i",
            "global_cp_contractive_error_bound": "sum_i local bounds by CP trace-norm contraction",
            "active_path_change": "none",
            "limitation": "K_i is midpoint-sampled. Final closure still requires a proved interval supremum or adaptive enclosure.",
        },
        "settings": {
            "points": int(args.points),
            "midpoint_sample_points_per_channel": int(2 * (int(args.points) - 1) + 1),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
        },
        "summary": {
            "channel_count": int(len(channels)),
            "max_mesh_h": float(max(channel["mesh_h_max"] for channel in channels)),
            "max_sampled_operator_modulus_K_trace": float(
                max(channel["max_sampled_operator_modulus_K_trace"] for channel in channels)
            ),
            "max_local_cp_contractive_error_bound": float(
                max(channel["max_local_cp_contractive_error_bound"] for channel in channels)
            ),
            "max_global_cp_contractive_error_bound": float(
                max(channel["global_cp_contractive_error_bound"] for channel in channels)
            ),
            "max_relative_generator_variation_trace_bound": float(
                max(channel["max_relative_generator_variation_trace_bound"] for channel in channels)
            ),
        },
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
