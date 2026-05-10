from __future__ import annotations

import argparse
import heapq
import json
import math
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, replace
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
    _nuclear_norm,
)
from tmp_route_free_t2k_validation_adapter import (
    PMNSParams,
    _assert_gate_passed,
    pmns_hamiltonian_per_km,
    representative_energy,
)
from tmp_route_free_trace_norm_operator_modulus_probe import ROOT, _default_x0, _op_norm
from weak_route_free_active_theorem_path_analytic_v1 import (
    RouteFreeEnergyFrameChannel,
    RouteFreeIntrinsicSubstrateParams,
    assert_active_theorem_analytic_path_clean,
    fixed_energy_frame_edge_ops,
    intrinsic_substrate_rhs,
)
from weak_route_free_cp_dilation_v1 import auxiliary_hamiltonian_matrix
from weak_route_free_energy_frame_cp_analytic_v1 import analytic_energy_frame_points
from weak_route_free_energy_frame_cp_helpers_v1 import (
    aux_lowering_from_mode,
    interaction_hamiltonian_from_bath_ops,
)
from weak_route_free_energy_frame_runtime_v1 import build_energy_frame_runtime_inputs


@dataclass(frozen=True)
class LightweightCPObject:
    h_system: np.ndarray
    h_auxiliary: np.ndarray
    h_interaction: np.ndarray


def _c128(a: object) -> np.ndarray:
    return np.asarray(a, dtype=np.complex128)


def _hermitize(a: np.ndarray) -> np.ndarray:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def _pack_selection(value: str) -> tuple[str, ...]:
    selected = tuple(item.strip() for item in str(value).split(",") if item.strip())
    valid = {"NOvA", "MINOS", "T2K"}
    if not selected:
        raise ValueError("--packs must select at least one pack")
    unknown = sorted(set(selected) - valid)
    if unknown:
        raise ValueError(f"unknown pack labels: {unknown}")
    return selected


def _targets(raw: str) -> tuple[float, ...]:
    values = tuple(float(item.strip()) for item in str(raw).split(",") if item.strip())
    if not values:
        raise ValueError("at least one target is required")
    if any(value <= 0.0 for value in values):
        raise ValueError("targets must be positive")
    return values


def _channel_params(pack: dict[str, Any], channel: dict[str, Any], base_params: PMNSParams) -> PMNSParams:
    return replace(
        base_params,
        matter_density=_channel_matter_density(pack, channel, base_params.matter_density),
        electron_fraction=_channel_electron_fraction(pack, channel, base_params.electron_fraction),
    )


def _lightweight_object(point: Any, ops: tuple[np.ndarray, ...], h_system: np.ndarray) -> LightweightCPObject:
    excited_dim = int(point.full_energy_generator.shape[0])
    port_scale = float(np.sqrt(excited_dim))
    bath_ops = tuple(aux_lowering_from_mode(port_scale * row) for row in point.energy_output_modes)
    h_aux = auxiliary_hamiltonian_matrix(point.h_aux)
    h_int = interaction_hamiltonian_from_bath_ops(tuple(_c128(op) for op in ops), bath_ops)
    return LightweightCPObject(
        h_system=_hermitize(h_system),
        h_auxiliary=_c128(h_aux),
        h_interaction=_c128(h_int),
    )


def _pair_component_k(left_point: Any, right_point: Any, left_obj: Any, right_obj: Any, h: float) -> dict[str, float]:
    step = max(float(h), 1.0e-300)
    system = 2.0 * _op_norm(right_obj.h_system - left_obj.h_system) / step
    auxiliary = 2.0 * _op_norm(right_obj.h_auxiliary - left_obj.h_auxiliary) / step
    interaction = 2.0 * _op_norm(right_obj.h_interaction - left_obj.h_interaction) / step
    damping_delta = np.asarray(right_point.damping_matrix - left_point.damping_matrix, dtype=np.complex128)
    dissipator = 2.0 * _nuclear_norm(damping_delta) / step
    total = system + auxiliary + interaction + dissipator
    return {
        "system_hamiltonian": float(system),
        "auxiliary_hamiltonian": float(auxiliary),
        "interaction_hamiltonian": float(interaction),
        "kossakowski_dissipator_nuclear": float(dissipator),
        "total": float(total),
    }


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


def _dense_channel_points_and_objects(
    *,
    pack: dict[str, Any],
    channel: dict[str, Any],
    base_params: PMNSParams,
    dense_points: int,
    mu_w: float,
    x0: np.ndarray,
) -> tuple[np.ndarray, tuple[Any, ...], tuple[LightweightCPObject, ...]]:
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

    grid = np.linspace(0.0, baseline_km, int(dense_points), dtype=float)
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
    points = analytic_energy_frame_points(
        states,
        ops,
        L_grid=grid,
        x_history=x_hist,
        dx_history=dx_hist,
        mu_w=float(mu_w),
    )
    objects = tuple(
        _lightweight_object(point, ops, h_system)
        for point, h_system in zip(points, h_systems)
    )
    return grid, points, objects


def _channel_supremum_candidate(
    *,
    pack_label: str,
    pack_path: str,
    channel_name: str,
    parent_points: int,
    dyadic_depth: int,
    mu_w: float,
    x0_values: list[float],
    targets: tuple[float, ...],
) -> dict[str, Any]:
    # Keep BLAS from oversubscribing inside each channel process when possible.
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")
    os.environ.setdefault("OMP_NUM_THREADS", "1")

    pack = _load_json(Path(pack_path))
    channels_by_name = {str(channel["name"]): channel for channel in pack.get("channels", [])}
    channel = channels_by_name[channel_name]
    base_params = PMNSParams()
    parent_steps = int(parent_points) - 1
    if parent_steps <= 0:
        raise ValueError("parent_points must be at least 2")
    depth = int(dyadic_depth)
    if depth < 1:
        raise ValueError("dyadic_depth must be at least 1")
    stride0 = 2 ** depth
    dense_points = parent_steps * stride0 + 1
    grid, points, objects = _dense_channel_points_and_objects(
        pack=pack,
        channel=channel,
        base_params=base_params,
        dense_points=dense_points,
        mu_w=float(mu_w),
        x0=np.asarray(x0_values, dtype=float),
    )
    parent_h_values: list[float] = []
    local_candidate_bounds = {key: [] for key in COMPONENTS}
    max_k = {key: 0.0 for key in COMPONENTS}
    max_depth_k = {str(level): {key: 0.0 for key in COMPONENTS} for level in range(1, depth + 1)}
    interval_rows: list[dict[str, Any]] = []
    for parent_idx in range(parent_steps):
        base_left = parent_idx * stride0
        base_right = (parent_idx + 1) * stride0
        parent_h = float(grid[base_right] - grid[base_left])
        parent_h_values.append(parent_h)
        interval_k = {key: 0.0 for key in COMPONENTS}
        depth_k = {str(level): {key: 0.0 for key in COMPONENTS} for level in range(1, depth + 1)}
        for level in range(1, depth + 1):
            stride = 2 ** (depth - level)
            sub_h_values: list[float] = []
            for left in range(base_left, base_right, stride):
                right = left + stride
                sub_h = float(grid[right] - grid[left])
                sub_h_values.append(sub_h)
                pair_k = _pair_component_k(points[left], points[right], objects[left], objects[right], sub_h)
                for key in COMPONENTS:
                    interval_k[key] = float(max(interval_k[key], pair_k[key]))
                    depth_k[str(level)][key] = float(max(depth_k[str(level)][key], pair_k[key]))
                    max_depth_k[str(level)][key] = float(max(max_depth_k[str(level)][key], pair_k[key]))
        local_bound = {key: float(0.5 * interval_k[key] * parent_h * parent_h) for key in COMPONENTS}
        for key in COMPONENTS:
            local_candidate_bounds[key].append(local_bound[key])
            max_k[key] = float(max(max_k[key], interval_k[key]))
        interval_rows.append(
            {
                "parent_step_index": int(parent_idx),
                "L_left": float(grid[base_left]),
                "L_right": float(grid[base_right]),
                "h": parent_h,
                "dyadic_depth_K_by_component": depth_k,
                "sample_supremum_K_by_component": interval_k,
                "local_cp_contractive_bound_by_component": local_bound,
            }
        )
    global_bounds = {key: float(sum(local_candidate_bounds[key])) for key in COMPONENTS}
    adaptive = {
        str(float(target)): _greedy_subdivide(local_candidate_bounds["total"], float(target))
        for target in targets
    }
    return {
        "pack_label": pack_label,
        "channel_name": channel_name,
        "channel_type": str(channel["type"]),
        "is_antinu": bool(channel.get("is_antinu", False)),
        "parent_points": int(parent_points),
        "dyadic_depth": int(depth),
        "dense_points": int(dense_points),
        "max_parent_h": float(max(parent_h_values) if parent_h_values else 0.0),
        "max_sample_supremum_K_by_component": max_k,
        "max_depth_K_by_component": max_depth_k,
        "global_sample_supremum_bound_by_component": global_bounds,
        "candidate_by_target_epsilon": adaptive,
        "interval_rows": interval_rows,
    }


def _worker(args: dict[str, Any]) -> dict[str, Any]:
    return _channel_supremum_candidate(**args)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Parallel dyadic supremum-search candidate for analytic route-free K_i bounds."
    )
    parser.add_argument("--nova_pack", default="nova_channels_official_merged_v1.json")
    parser.add_argument("--minos_pack", default="minos_channels_hybrid_v1.json")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--packs", default="NOvA,MINOS,T2K")
    parser.add_argument("--parent_points", type=int, default=129)
    parser.add_argument("--dyadic_depth", type=int, default=3)
    parser.add_argument("--workers", type=int, default=min(12, os.cpu_count() or 1))
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument("--targets", default="0.25,0.1,0.05")
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_candidate_129_depth3_py314_fastpc.json",
    )
    args = parser.parse_args()

    gate = _assert_gate_passed()
    residue = assert_active_theorem_analytic_path_clean(ROOT)
    selected = _pack_selection(args.packs)
    targets = _targets(args.targets)
    pack_paths = {
        "NOvA": (ROOT / args.nova_pack).resolve(),
        "MINOS": (ROOT / args.minos_pack).resolve(),
        "T2K": (ROOT / args.t2k_pack).resolve(),
    }
    tasks: list[dict[str, Any]] = []
    for pack_label in selected:
        pack = _load_json(pack_paths[pack_label])
        for channel in pack.get("channels", []):
            tasks.append(
                {
                    "pack_label": pack_label,
                    "pack_path": str(pack_paths[pack_label]),
                    "channel_name": str(channel["name"]),
                    "parent_points": int(args.parent_points),
                    "dyadic_depth": int(args.dyadic_depth),
                    "mu_w": float(args.mu_w),
                    "x0_values": [float(v) for v in _default_x0().tolist()],
                    "targets": targets,
                }
            )
    max_workers = max(1, min(int(args.workers), len(tasks)))
    channel_results: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = {executor.submit(_worker, task): task for task in tasks}
        for future in as_completed(futures):
            channel_results.append(future.result())
    channel_results.sort(key=lambda item: (str(item["pack_label"]), str(item["channel_name"])))
    packs: dict[str, Any] = {}
    for pack_label in selected:
        channels = {
            str(item["channel_name"]): item
            for item in channel_results
            if str(item["pack_label"]) == pack_label
        }
        packs[pack_label] = {
            "pack_label": pack_label,
            "channel_count": int(len(channels)),
            "channels": channels,
        }
    target_summary: dict[str, Any] = {}
    for target in targets:
        key = str(float(target))
        selected_adaptive = [channel["candidate_by_target_epsilon"][key] for channel in channel_results]
        target_summary[key] = {
            "target_epsilon": float(target),
            "max_adaptive_point_count": int(max(item["adaptive_point_count"] for item in selected_adaptive)),
            "max_adaptive_substep_count": int(max(item["adaptive_substep_count"] for item in selected_adaptive)),
            "max_subdivision_per_base_step": int(max(item["max_subdivision_per_base_step"] for item in selected_adaptive)),
            "max_achieved_global_bound": float(max(item["achieved_global_bound"] for item in selected_adaptive)),
            "max_uniform_substep_count": int(max(item["uniform_substep_count"] for item in selected_adaptive)),
        }
    summary = {
        "channel_count": int(len(channel_results)),
        "workers": int(max_workers),
        "parent_points": int(args.parent_points),
        "dyadic_depth": int(args.dyadic_depth),
        "dense_points_per_channel": int((int(args.parent_points) - 1) * (2 ** int(args.dyadic_depth)) + 1),
        "max_sample_supremum_K_by_component": {
            key: float(max(channel["max_sample_supremum_K_by_component"][key] for channel in channel_results))
            for key in COMPONENTS
        },
        "max_global_sample_supremum_bound_by_component": {
            key: float(max(channel["global_sample_supremum_bound_by_component"][key] for channel in channel_results))
            for key in COMPONENTS
        },
        "target_summary": target_summary,
    }
    out = {
        "current_label": "route-free analytic K dyadic supremum-search candidate, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "active_analytic_path_clean": bool(int(residue["finding_count"]) == 0),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "diagnostic_only": True,
        "active_path_change": "none",
        "source_limitation": "Dyadic sampled supremum search is not an interval proof. It is a parallel diagnostic bridge toward K_i^cert.",
        "settings": {
            "packs": list(selected),
            "parent_points": int(args.parent_points),
            "dyadic_depth": int(args.dyadic_depth),
            "workers": int(max_workers),
            "mu_w": float(args.mu_w),
            "targets": [float(v) for v in targets],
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
