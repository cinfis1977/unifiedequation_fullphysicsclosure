from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from tmp_route_free_t2k_validation_adapter import (
    PMNSParams,
    _assert_gate_passed,
    _load_json,
    pmns_hamiltonian_per_km,
    representative_energy,
    sm_probability,
)
from weak_route_free_active_theorem_path_v1 import (
    RouteFreeEnergyFrameChannel,
    propagate_intrinsic_route_free_energy_frame_runtime,
    pure_energy_frame_flavor_density,
    route_free_energy_frame_runtime_summary,
)


ROOT = Path(__file__).resolve().parent
OUT_DIR = ROOT / "out" / "weak_batch17_eval_20260401"


def _norm(a: np.ndarray) -> float:
    return float(np.linalg.norm(np.asarray(a, dtype=np.complex128)))


def _weighted_segment_action(values: np.ndarray, dL: np.ndarray) -> float:
    if dL.size == 0:
        return 0.0
    return float(np.sum(np.asarray(values[:-1], dtype=float) * np.asarray(dL, dtype=float)))


def operator_budget(result: Any) -> dict[str, Any]:
    grid = np.asarray(result.L_grid, dtype=float)
    dL = np.diff(grid)
    objects = tuple(result.propagation.objects)
    h_system = np.asarray([_norm(obj.h_system) for obj in objects], dtype=float)
    h_auxiliary = np.asarray([_norm(obj.h_auxiliary) for obj in objects], dtype=float)
    h_interaction = np.asarray([_norm(obj.h_interaction) for obj in objects], dtype=float)
    h_joint = np.asarray([_norm(obj.h_joint) for obj in objects], dtype=float)
    liouvillian = np.asarray([_norm(obj.liouvillian) for obj in objects], dtype=float)
    damping_max = np.asarray([float(obj.damping_max_eig) for obj in objects], dtype=float)
    damping_min = np.asarray([float(obj.damping_min_eig) for obj in objects], dtype=float)
    port_scale = np.asarray([float(obj.covariance_port_scale) for obj in objects], dtype=float)
    covariance_trace = np.asarray([float(obj.covariance_trace) for obj in objects], dtype=float)
    segment_h_interaction_action = h_interaction[:-1] * dL if dL.size else np.asarray([], dtype=float)
    segment_liouvillian_action = liouvillian[:-1] * dL if dL.size else np.asarray([], dtype=float)
    h_system_action = _weighted_segment_action(h_system, dL)
    h_interaction_action = _weighted_segment_action(h_interaction, dL)
    liouvillian_action = _weighted_segment_action(liouvillian, dL)
    return {
        "L_start": float(grid[0]),
        "L_end": float(grid[-1]),
        "point_count": int(grid.size),
        "max_step": float(np.max(dL)) if dL.size else 0.0,
        "h_system_norm_min": float(np.min(h_system)),
        "h_system_norm_max": float(np.max(h_system)),
        "h_auxiliary_norm_min": float(np.min(h_auxiliary)),
        "h_auxiliary_norm_max": float(np.max(h_auxiliary)),
        "h_interaction_norm_min": float(np.min(h_interaction)),
        "h_interaction_norm_max": float(np.max(h_interaction)),
        "h_joint_norm_min": float(np.min(h_joint)),
        "h_joint_norm_max": float(np.max(h_joint)),
        "liouvillian_norm_min": float(np.min(liouvillian)),
        "liouvillian_norm_max": float(np.max(liouvillian)),
        "damping_min_eig_min": float(np.min(damping_min)),
        "damping_min_eig_max": float(np.max(damping_min)),
        "damping_max_eig_min": float(np.min(damping_max)),
        "damping_max_eig_max": float(np.max(damping_max)),
        "covariance_port_scale_min": float(np.min(port_scale)),
        "covariance_port_scale_max": float(np.max(port_scale)),
        "covariance_trace_min": float(np.min(covariance_trace)),
        "covariance_trace_max": float(np.max(covariance_trace)),
        "integrated_h_system_action": h_system_action,
        "integrated_h_auxiliary_action": _weighted_segment_action(h_auxiliary, dL),
        "integrated_h_interaction_action": h_interaction_action,
        "integrated_h_joint_action": _weighted_segment_action(h_joint, dL),
        "integrated_liouvillian_action": liouvillian_action,
        "integrated_damping_max_action": _weighted_segment_action(damping_max, dL),
        "interaction_action_over_system_action": float(h_interaction_action / max(h_system_action, 1.0e-300)),
        "liouvillian_action_over_system_action": float(liouvillian_action / max(h_system_action, 1.0e-300)),
        "max_segment_h_interaction_action": float(np.max(segment_h_interaction_action))
        if segment_h_interaction_action.size
        else 0.0,
        "max_segment_liouvillian_action": float(np.max(segment_liouvillian_action))
        if segment_liouvillian_action.size
        else 0.0,
    }


def run_channel(
    *,
    energy_gev: float,
    baseline_km: float,
    channel_type: str,
    is_antinu: bool,
    params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> tuple[float, dict[str, Any], dict[str, Any]]:
    channel = RouteFreeEnergyFrameChannel(
        channel_type=str(channel_type),
        source_flavor=1,
        target_flavor=0 if channel_type == "appearance" else 1,
    )

    def h_sm_fn(_L: float, _x: np.ndarray, e_gev: float) -> np.ndarray:
        return pmns_hamiltonian_per_km(float(e_gev), params, is_antinu=bool(is_antinu))

    result = propagate_intrinsic_route_free_energy_frame_runtime(
        energy_gev=float(energy_gev),
        L_grid=np.linspace(0.0, float(baseline_km), int(points), dtype=float),
        channel=channel,
        mu_w=float(mu_w),
        rho0=pure_energy_frame_flavor_density(1),
        x0=np.asarray(x0, dtype=float),
        h_sm_fn=h_sm_fn,
    )
    return (
        float(result.target_probability_history[-1]),
        route_free_energy_frame_runtime_summary(result),
        operator_budget(result),
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Diagnostic-only route-free physical unit handoff audit.")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--points", type=int, default=5)
    parser.add_argument("--compact_L", type=float, default=2.0)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_physical_unit_handoff_audit.json",
    )
    args = parser.parse_args()

    gate = _assert_gate_passed()
    pack = _load_json((ROOT / args.t2k_pack).resolve())
    meta = pack.get("meta", {})
    params = PMNSParams(
        matter_density=float(meta.get("matter_density_g_cm3", 2.6)),
        electron_fraction=0.5,
    )
    x0 = np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)

    channels: dict[str, Any] = {}
    for ch in pack["channels"]:
        name = str(ch["name"])
        channel_type = str(ch["type"])
        baseline_km = float(ch.get("baseline_km", meta.get("baseline_km", 295.0)))
        energy = representative_energy(ch)
        is_antinu = bool(ch.get("is_antinu", False))
        p_sm = sm_probability(energy, baseline_km, params, channel_type=channel_type, is_antinu=is_antinu)
        p_physical, summary_physical, budget_physical = run_channel(
            energy_gev=energy,
            baseline_km=baseline_km,
            channel_type=channel_type,
            is_antinu=is_antinu,
            params=params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        )
        p_compact, summary_compact, budget_compact = run_channel(
            energy_gev=energy,
            baseline_km=float(args.compact_L),
            channel_type=channel_type,
            is_antinu=is_antinu,
            params=params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        )
        channels[name] = {
            "channel_type": channel_type,
            "is_antinu": is_antinu,
            "energy_gev": float(energy),
            "physical_baseline_km": float(baseline_km),
            "compact_reference_L": float(args.compact_L),
            "p_sm_physical": float(p_sm),
            "physical_route_free": {
                "target_probability_final": float(p_physical),
                "probability_ratio_route_free_over_sm": float(p_physical / max(p_sm, 1.0e-300)),
                "runtime_summary": summary_physical,
                "operator_budget": budget_physical,
            },
            "compact_reference_same_generator": {
                "target_probability_final": float(p_compact),
                "runtime_summary": summary_compact,
                "operator_budget": budget_compact,
            },
            "physical_over_compact_action_ratios": {
                "h_interaction": float(
                    budget_physical["integrated_h_interaction_action"]
                    / max(float(budget_compact["integrated_h_interaction_action"]), 1.0e-300)
                ),
                "liouvillian": float(
                    budget_physical["integrated_liouvillian_action"]
                    / max(float(budget_compact["integrated_liouvillian_action"]), 1.0e-300)
                ),
                "damping_max": float(
                    budget_physical["integrated_damping_max_action"]
                    / max(float(budget_compact["integrated_damping_max_action"]), 1.0e-300)
                ),
            },
            "physical_minus_compact_target_probability": float(p_physical - p_compact),
        }

    interaction_ratios = [
        float(v["physical_route_free"]["operator_budget"]["interaction_action_over_system_action"])
        for v in channels.values()
    ]
    out = {
        "current_label": "diagnostic-only route-free physical unit handoff audit",
        "full_physics_closure": False,
        "targeted_open_circle": "physical dimensionalization / baseline-unit handoff of route-free flavor-auxiliary coupling",
        "what_was_done": (
            "Measured accumulated operator actions in the theorem-clean route-free runtime on physical T2K baselines "
            "and on a compact same-generator reference interval."
        ),
        "legacy_heuristic_residue": (
            "No active solution-path residue added. The T2K pack and compact reference are diagnostic-only; "
            "no suppressor, gate, anchor, rescaling, or benchmark-shaped parameter is introduced."
        ),
        "does_this_directly_serve_closure": True,
        "why": (
            "A physical weak transport theorem must specify the units of the auxiliary interaction, damping, and "
            "non-autonomous generator relative to baseline length before benchmark interpretation is meaningful."
        ),
        "benchmark_relevance": "falsification/localization only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "settings": {
            "points": int(args.points),
            "compact_L": float(args.compact_L),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
            "pmns": {
                "theta12_deg": params.theta12_deg,
                "theta13_deg": params.theta13_deg,
                "theta23_deg": params.theta23_deg,
                "delta_cp_rad": params.delta_cp_rad,
                "dm21": params.dm21,
                "dm31": params.dm31,
                "matter_density": params.matter_density,
                "electron_fraction": params.electron_fraction,
            },
        },
        "summary": {
            "max_physical_interaction_over_system_action": float(max(interaction_ratios)),
            "min_physical_interaction_over_system_action": float(min(interaction_ratios)),
            "channel_count": int(len(channels)),
        },
        "channels": channels,
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps(out["summary"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
