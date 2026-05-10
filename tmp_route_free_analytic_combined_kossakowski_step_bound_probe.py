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
from tmp_route_free_combined_kossakowski_step_bound_probe import (
    COMPONENTS,
    _combine_max,
    _pair_component_bounds,
    _scale,
    _summary,
    _zero_components,
)
from tmp_route_free_t2k_validation_adapter import (
    PMNSParams,
    _assert_gate_passed,
    pmns_hamiltonian_per_km,
    representative_energy,
)
from tmp_route_free_trace_norm_operator_modulus_probe import ROOT, _default_x0
from weak_route_free_active_theorem_path_analytic_v1 import (
    RouteFreeEnergyFrameChannel,
    RouteFreeIntrinsicSubstrateParams,
    assert_active_theorem_analytic_path_clean,
    fixed_energy_frame_edge_ops,
    intrinsic_substrate_rhs,
)
from weak_route_free_energy_frame_cp_analytic_v1 import analytic_energy_frame_points
from weak_route_free_energy_frame_enlarged_cp_dynamics_v1 import energy_frame_enlarged_cp_object
from weak_route_free_energy_frame_runtime_v1 import build_energy_frame_runtime_inputs


def _pack_selection(value: str) -> tuple[str, ...]:
    selected = tuple(item.strip() for item in str(value).split(",") if item.strip())
    valid = {"NOvA", "MINOS", "T2K"}
    if not selected:
        raise ValueError("--packs must select at least one pack")
    unknown = sorted(set(selected) - valid)
    if unknown:
        raise ValueError(f"unknown pack labels: {unknown}")
    return selected


def _channel_params(pack: dict[str, Any], channel: dict[str, Any], base_params: PMNSParams) -> PMNSParams:
    return replace(
        base_params,
        matter_density=_channel_matter_density(pack, channel, base_params.matter_density),
        electron_fraction=_channel_electron_fraction(pack, channel, base_params.electron_fraction),
    )


def channel_points_and_objects_analytic(
    *,
    pack: dict[str, Any],
    channel: dict[str, Any],
    base_params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
):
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

    dense_points = 2 * (int(points) - 1) + 1
    grid = np.linspace(0.0, baseline_km, dense_points, dtype=float)
    x_hist, states, h_systems = build_energy_frame_runtime_inputs(
        energy_gev=float(energy),
        L_grid=grid,
        channel=rf_channel,
        mu_w=float(mu_w),
        x0=x0,
        substrate_rhs=substrate_rhs,
        h_sm_fn=h_sm_fn,
    )
    dx_hist = np.stack(
        [np.asarray(substrate_rhs(float(L), x_hist[idx]), dtype=float) for idx, L in enumerate(grid)],
        axis=0,
    )
    ops = fixed_energy_frame_edge_ops(rf_channel)
    energy_points = analytic_energy_frame_points(
        states,
        ops,
        L_grid=grid,
        x_history=x_hist,
        dx_history=dx_hist,
        mu_w=float(mu_w),
    )
    objects = tuple(
        energy_frame_enlarged_cp_object(point, ops, h_system=h_system)
        for point, h_system in zip(energy_points, h_systems)
    )
    return grid, energy_points, objects


def channel_combined_bound_analytic(
    *,
    pack: dict[str, Any],
    pack_label: str,
    channel: dict[str, Any],
    base_params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> dict[str, Any]:
    grid, energy_points, objects = channel_points_and_objects_analytic(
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
        str(channel["name"]): channel_combined_bound_analytic(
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
        description="Diagnostic analytic-connection combined Hamiltonian + Kossakowski step-bound probe."
    )
    parser.add_argument("--nova_pack", default="nova_channels_official_merged_v1.json")
    parser.add_argument("--minos_pack", default="minos_channels_hybrid_v1.json")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--packs", default="NOvA,MINOS,T2K")
    parser.add_argument("--points", type=int, default=129)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_analytic_combined_kossakowski_step_bound_129_py314_fastpc.json",
    )
    args = parser.parse_args()

    gate = _assert_gate_passed()
    residue = assert_active_theorem_analytic_path_clean(ROOT)
    base_params = PMNSParams()
    x0 = _default_x0()
    pack_paths = {
        "NOvA": (ROOT / args.nova_pack).resolve(),
        "MINOS": (ROOT / args.minos_pack).resolve(),
        "T2K": (ROOT / args.t2k_pack).resolve(),
    }
    selected = _pack_selection(args.packs)
    packs = {
        label: evaluate_pack(
            pack_path=pack_paths[label],
            pack_label=label,
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        )
        for label in selected
    }
    channels = [channel for pack in packs.values() for channel in pack["channels"].values()]
    out = {
        "current_label": "route-free analytic-connection combined Kossakowski step-bound probe, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "active_analytic_path_clean": bool(int(residue["finding_count"]) == 0),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "diagnostic_only": True,
        "canonical_entrypoint": (
            "weak_route_free_active_theorem_path_analytic_v1."
            "propagate_intrinsic_route_free_energy_frame_runtime_analytic"
        ),
        "active_path_change": "none",
        "theorem_form": {
            "hamiltonian_components": "||-i[Delta H, .]||_{1->1} <= 2||Delta H||_op",
            "dissipator_component": "||D_C-D_D||_{1->1} <= 2||C-D||_*",
            "local_bound": "0.5 * K_i * h_i^2",
            "global_bound": "sum_i local_bound_i by CP trace-norm contraction",
            "limitation": "K_i is sampled from analytic generator midpoint refinements, not interval-enclosed.",
        },
        "settings": {
            "points": int(args.points),
            "packs": list(selected),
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
