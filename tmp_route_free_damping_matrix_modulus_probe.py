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
from tmp_route_free_trace_norm_operator_modulus_probe import ROOT, _default_x0, _op_norm
from weak_route_free_active_theorem_path_v1 import (
    RouteFreeEnergyFrameChannel,
    RouteFreeIntrinsicSubstrateParams,
    fixed_energy_frame_edge_ops,
    intrinsic_substrate_rhs,
)
from weak_route_free_energy_frame_cp_helpers_v1 import lindblad_liouvillian_matrix
from weak_route_free_energy_frame_cp_v1 import RouteFreeEnergyFramePoint, energy_frame_points
from weak_route_free_energy_frame_enlarged_cp_dynamics_v1 import (
    RouteFreeEnergyFrameEnlargedCPObject,
    energy_frame_enlarged_cp_object,
)
from weak_route_free_energy_frame_runtime_v1 import build_energy_frame_runtime_inputs


def _channel_params(pack: dict[str, Any], channel: dict[str, Any], base_params: PMNSParams) -> PMNSParams:
    return replace(
        base_params,
        matter_density=_channel_matter_density(pack, channel, base_params.matter_density),
        electron_fraction=_channel_electron_fraction(pack, channel, base_params.electron_fraction),
    )


def _zero_hamiltonian_like(obj: RouteFreeEnergyFrameEnlargedCPObject) -> np.ndarray:
    return np.zeros_like(obj.h_joint, dtype=np.complex128)


def _dissipator_superoperator(obj: RouteFreeEnergyFrameEnlargedCPObject) -> np.ndarray:
    return lindblad_liouvillian_matrix(_zero_hamiltonian_like(obj), obj.collapse_ops_joint)


def channel_points_and_objects(
    *,
    pack: dict[str, Any],
    channel: dict[str, Any],
    base_params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> tuple[np.ndarray, tuple[RouteFreeEnergyFramePoint, ...], tuple[RouteFreeEnergyFrameEnlargedCPObject, ...]]:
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
    return grid, energy_points, objects


def _pair_metrics(
    left_point: RouteFreeEnergyFramePoint,
    right_point: RouteFreeEnergyFramePoint,
    left_obj: RouteFreeEnergyFrameEnlargedCPObject,
    right_obj: RouteFreeEnergyFrameEnlargedCPObject,
    *,
    include_superoperator_spectral: bool,
) -> dict[str, float]:
    damping_delta = np.asarray(right_point.damping_matrix - left_point.damping_matrix, dtype=np.complex128)
    dissipator_spectral = float("nan")
    if include_superoperator_spectral:
        dissipator_delta = _dissipator_superoperator(right_obj) - _dissipator_superoperator(left_obj)
        dissipator_spectral = float(_op_norm(dissipator_delta))
    collapse_bound = 0.0
    for l_left, l_right in zip(left_obj.collapse_ops_joint, right_obj.collapse_ops_joint):
        delta_norm = _op_norm(l_right - l_left)
        collapse_bound += 2.0 * delta_norm * (_op_norm(l_left) + _op_norm(l_right))
    return {
        "damping_matrix_delta_op_norm": float(_op_norm(damping_delta)),
        "damping_matrix_delta_fro_norm": float(np.linalg.norm(damping_delta, ord="fro")),
        "dissipator_superoperator_delta_spectral_norm": dissipator_spectral,
        "collapse_operator_bound": float(collapse_bound),
        "collapse_bound_over_damping_op_delta": float(collapse_bound / max(_op_norm(damping_delta), 1.0e-300)),
        "collapse_bound_over_dissipator_spectral_delta": (
            float(collapse_bound / max(dissipator_spectral, 1.0e-300))
            if include_superoperator_spectral
            else float("nan")
        ),
    }


def channel_damping_audit(
    *,
    pack: dict[str, Any],
    pack_label: str,
    channel: dict[str, Any],
    base_params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
    include_superoperator_spectral: bool,
) -> dict[str, Any]:
    grid, energy_points, objects = channel_points_and_objects(
        pack=pack,
        channel=channel,
        base_params=base_params,
        points=int(points),
        mu_w=float(mu_w),
        x0=x0,
    )
    rows: list[dict[str, Any]] = []
    max_k = {
        "damping_matrix_op": 0.0,
        "dissipator_superoperator_spectral": 0.0,
        "collapse_operator_bound": 0.0,
    }
    global_bounds = {key: 0.0 for key in max_k}
    ratios: list[float] = []
    spectral_ratios: list[float] = []
    for coarse_idx in range(int(points) - 1):
        left_idx = 2 * coarse_idx
        mid_idx = left_idx + 1
        right_idx = left_idx + 2
        h = float(grid[right_idx] - grid[left_idx])
        half_h = 0.5 * h
        lm = _pair_metrics(
            energy_points[left_idx],
            energy_points[mid_idx],
            objects[left_idx],
            objects[mid_idx],
            include_superoperator_spectral=include_superoperator_spectral,
        )
        mr = _pair_metrics(
            energy_points[mid_idx],
            energy_points[right_idx],
            objects[mid_idx],
            objects[right_idx],
            include_superoperator_spectral=include_superoperator_spectral,
        )
        k_damping = max(lm["damping_matrix_delta_op_norm"], mr["damping_matrix_delta_op_norm"]) / max(half_h, 1.0e-300)
        k_spectral = (
            max(
                lm["dissipator_superoperator_delta_spectral_norm"],
                mr["dissipator_superoperator_delta_spectral_norm"],
            )
            / max(half_h, 1.0e-300)
            if include_superoperator_spectral
            else float("nan")
        )
        k_collapse = max(lm["collapse_operator_bound"], mr["collapse_operator_bound"]) / max(half_h, 1.0e-300)
        step_k = {
            "damping_matrix_op": float(k_damping),
            "dissipator_superoperator_spectral": float(k_spectral),
            "collapse_operator_bound": float(k_collapse),
        }
        step_bound = {key: float(0.5 * value * h * h) for key, value in step_k.items()}
        for key, value in step_k.items():
            max_k[key] = float(max(max_k[key], value))
            global_bounds[key] = float(global_bounds[key] + step_bound[key])
        ratios.extend([lm["collapse_bound_over_damping_op_delta"], mr["collapse_bound_over_damping_op_delta"]])
        spectral_ratios.extend(
            [lm["collapse_bound_over_dissipator_spectral_delta"], mr["collapse_bound_over_dissipator_spectral_delta"]]
        )
        rows.append(
            {
                "step_index": int(coarse_idx),
                "L_left": float(grid[left_idx]),
                "L_mid": float(grid[mid_idx]),
                "L_right": float(grid[right_idx]),
                "h": h,
                "left_mid": lm,
                "mid_right": mr,
                "sampled_K": step_k,
                "local_cp_contractive_diagnostic_bounds": step_bound,
            }
        )
    return {
        "pack_label": pack_label,
        "channel_name": str(channel["name"]),
        "channel_type": str(channel["type"]),
        "is_antinu": bool(channel.get("is_antinu", False)),
        "runtime_points": int(points),
        "midpoint_sample_points": int(grid.size),
        "include_superoperator_spectral": bool(include_superoperator_spectral),
        "mesh_h_max": float(max(row["h"] for row in rows)),
        "max_sampled_K": max_k,
        "global_cp_contractive_diagnostic_bounds": global_bounds,
        "max_collapse_bound_over_damping_op_delta": float(max(ratios)),
        "max_collapse_bound_over_dissipator_spectral_delta": float(max(spectral_ratios)),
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
    include_superoperator_spectral: bool,
) -> dict[str, Any]:
    pack = _load_json(pack_path)
    channels = {
        str(channel["name"]): channel_damping_audit(
            pack=pack,
            pack_label=pack_label,
            channel=channel,
            base_params=base_params,
            points=int(points),
            mu_w=float(mu_w),
            x0=x0,
            include_superoperator_spectral=bool(include_superoperator_spectral),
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
        description="Diagnostic damping-matrix modulus audit for route-free dissipator bounds."
    )
    parser.add_argument("--nova_pack", default="nova_channels_official_merged_v1.json")
    parser.add_argument("--minos_pack", default="minos_channels_hybrid_v1.json")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--points", type=int, default=33)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument("--include_superoperator_spectral", action="store_true")
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_damping_matrix_modulus_33_py314_fastpc.json",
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
            include_superoperator_spectral=bool(args.include_superoperator_spectral),
        ),
        "MINOS": evaluate_pack(
            pack_path=(ROOT / args.minos_pack).resolve(),
            pack_label="MINOS",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
            include_superoperator_spectral=bool(args.include_superoperator_spectral),
        ),
        "T2K": evaluate_pack(
            pack_path=(ROOT / args.t2k_pack).resolve(),
            pack_label="T2K",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
            include_superoperator_spectral=bool(args.include_superoperator_spectral),
        ),
    }
    channels = [channel for pack in packs.values() for channel in pack["channels"].values()]
    summary = {
        "channel_count": int(len(channels)),
        "include_superoperator_spectral": bool(args.include_superoperator_spectral),
        "max_K_damping_matrix_op": float(max(ch["max_sampled_K"]["damping_matrix_op"] for ch in channels)),
        "max_K_dissipator_superoperator_spectral": (
            float(max(ch["max_sampled_K"]["dissipator_superoperator_spectral"] for ch in channels))
            if bool(args.include_superoperator_spectral)
            else None
        ),
        "max_K_collapse_operator_bound": float(max(ch["max_sampled_K"]["collapse_operator_bound"] for ch in channels)),
        "max_global_damping_matrix_op_bound": float(
            max(ch["global_cp_contractive_diagnostic_bounds"]["damping_matrix_op"] for ch in channels)
        ),
        "max_global_dissipator_superoperator_spectral_bound": (
            float(
                max(
                    ch["global_cp_contractive_diagnostic_bounds"]["dissipator_superoperator_spectral"]
                    for ch in channels
                )
            )
            if bool(args.include_superoperator_spectral)
            else None
        ),
        "max_global_collapse_operator_bound": float(
            max(ch["global_cp_contractive_diagnostic_bounds"]["collapse_operator_bound"] for ch in channels)
        ),
        "max_collapse_bound_over_damping_op_delta": float(
            max(ch["max_collapse_bound_over_damping_op_delta"] for ch in channels)
        ),
        "max_collapse_bound_over_dissipator_spectral_delta": (
            float(max(ch["max_collapse_bound_over_dissipator_spectral_delta"] for ch in channels))
            if bool(args.include_superoperator_spectral)
            else None
        ),
    }
    out = {
        "current_label": "route-free damping-matrix modulus diagnostic, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "diagnostic_only": True,
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "active_path_change": "none",
        "interpretation_note": "Collapse operators are a non-unique factorization of the damping/Kossakowski matrix. This probe compares collapse-factor bounds with gauge-invariant damping-matrix and dissipator-superoperator deltas.",
        "settings": {
            "points": int(args.points),
            "midpoint_sample_points_per_channel": int(2 * (int(args.points) - 1) + 1),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
            "include_superoperator_spectral": bool(args.include_superoperator_spectral),
        },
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
