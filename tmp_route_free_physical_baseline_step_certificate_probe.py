from __future__ import annotations

import argparse
import json
import math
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
from weak_route_free_energy_frame_enlarged_cp_dynamics_v1 import energy_frame_enlarged_cp_object
from weak_route_free_energy_frame_runtime_v1 import build_energy_frame_runtime_inputs


ROOT = Path(__file__).resolve().parent


def _frob_norm(a: np.ndarray) -> float:
    return float(np.linalg.norm(np.asarray(a, dtype=np.complex128), ord="fro"))


def _log_local_frozen_defect(k_lip: float, h: float, m_norm: float) -> float:
    if k_lip <= 0.0 or h <= 0.0:
        return float("-inf")
    return float(math.log(0.5 * k_lip * h * h) + 2.0 * m_norm * h)


def _logsumexp(values: list[float]) -> float:
    finite = [float(v) for v in values if math.isfinite(float(v))]
    if not finite:
        return float("-inf")
    vmax = max(finite)
    return float(vmax + math.log(sum(math.exp(v - vmax) for v in finite)))


def _channel_params(pack: dict[str, Any], channel: dict[str, Any], base_params: PMNSParams) -> PMNSParams:
    return replace(
        base_params,
        matter_density=_channel_matter_density(pack, channel, base_params.matter_density),
        electron_fraction=_channel_electron_fraction(pack, channel, base_params.electron_fraction),
    )


def _default_x0() -> np.ndarray:
    return np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)


def channel_certificate(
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

    grid = np.linspace(0.0, baseline_km, int(points), dtype=float)
    x_hist, states, h_systems = build_energy_frame_runtime_inputs(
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
    liouvillians = tuple(np.asarray(obj.liouvillian, dtype=np.complex128) for obj in objects)
    norms = np.asarray([_frob_norm(g) for g in liouvillians], dtype=np.float64)
    steps = np.diff(grid)
    local_rows: list[dict[str, float]] = []
    local_log_bounds: list[float] = []
    local_contractive_form: list[float] = []
    for idx, h in enumerate(steps):
        delta_norm = _frob_norm(liouvillians[idx + 1] - liouvillians[idx])
        k_est = float(delta_norm / float(h))
        m_step = float(max(norms[idx], norms[idx + 1]))
        log_defect = _log_local_frozen_defect(k_est, float(h), m_step)
        local_log_bounds.append(log_defect)
        contractive_form = float(0.5 * k_est * float(h) * float(h))
        local_contractive_form.append(contractive_form)
        local_rows.append(
            {
                "step_index": float(idx),
                "L_left": float(grid[idx]),
                "L_right": float(grid[idx + 1]),
                "h": float(h),
                "liouvillian_fro_norm_left": float(norms[idx]),
                "liouvillian_fro_norm_right": float(norms[idx + 1]),
                "delta_liouvillian_fro_norm": float(delta_norm),
                "finite_difference_K_fro_estimate": float(k_est),
                "local_log_bound_with_fro_growth": float(log_defect),
                "local_half_K_h2_contractive_form": contractive_form,
            }
        )
    log_global = _logsumexp(local_log_bounds)
    contractive_sum = float(sum(local_contractive_form))
    return {
        "pack_label": pack_label,
        "channel_name": name,
        "channel_type": channel_type,
        "is_antinu": is_antinu,
        "baseline_km": baseline_km,
        "energy_gev": float(energy),
        "points": int(points),
        "step_count": int(len(steps)),
        "mesh_h_max": float(np.max(steps)),
        "liouvillian_dim": int(liouvillians[0].shape[0]),
        "liouvillian_fro_norm_min": float(np.min(norms)),
        "liouvillian_fro_norm_max": float(np.max(norms)),
        "finite_difference_K_fro_min": float(min(row["finite_difference_K_fro_estimate"] for row in local_rows)),
        "finite_difference_K_fro_max": float(max(row["finite_difference_K_fro_estimate"] for row in local_rows)),
        "max_relative_step_generator_variation": float(
            max(
                row["delta_liouvillian_fro_norm"]
                / max(row["liouvillian_fro_norm_left"], row["liouvillian_fro_norm_right"], 1.0e-300)
                for row in local_rows
            )
        ),
        "global_log_bound_with_fro_growth": float(log_global),
        "global_bound_with_fro_growth_status": "overflow" if log_global > 700.0 else "finite",
        "global_bound_with_fro_growth": float(math.exp(log_global)) if log_global <= 700.0 else float("inf"),
        "sum_half_K_h2_contractive_form": contractive_sum,
        "x_history_endpoint": {
            "initial": [float(v) for v in x_hist[0].tolist()],
            "final": [float(v) for v in x_hist[-1].tolist()],
        },
        "local_step_certificates": local_rows,
    }


def evaluate_pack_certificate(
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
        str(channel["name"]): channel_certificate(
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
        description="Diagnostic physical-baseline frozen-step generator certificate probe."
    )
    parser.add_argument("--nova_pack", default="nova_channels_official_merged_v1.json")
    parser.add_argument("--minos_pack", default="minos_channels_hybrid_v1.json")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--points", type=int, default=33)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_physical_baseline_step_certificate_py314_fastpc.json",
    )
    args = parser.parse_args()

    gate = _assert_gate_passed()
    base_params = PMNSParams()
    x0 = _default_x0()
    packs = {
        "NOvA": evaluate_pack_certificate(
            pack_path=(ROOT / args.nova_pack).resolve(),
            pack_label="NOvA",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
        "MINOS": evaluate_pack_certificate(
            pack_path=(ROOT / args.minos_pack).resolve(),
            pack_label="MINOS",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
        "T2K": evaluate_pack_certificate(
            pack_path=(ROOT / args.t2k_pack).resolve(),
            pack_label="T2K",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
    }
    all_channels = [
        channel
        for pack in packs.values()
        for channel in pack["channels"].values()
    ]
    out = {
        "current_label": "route-free physical-baseline frozen-step certificate probe, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical certificate diagnostic only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "diagnostic_only": True,
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "theorem_form": {
            "local_frozen_defect_form": "log(0.5*K_i*h_i^2) + 2*M_i*h_i in Frobenius superoperator norm",
            "contractive_form_note": "sum 0.5*K_i*h_i^2 is recorded as the trace-norm contraction form, but the current diagnostic estimates K_i in Frobenius norm; it is not yet a final theorem certificate.",
            "K_i_status": "finite-difference generator variation estimate on the validation grid",
            "active_path_change": "none",
        },
        "settings": {
            "points": int(args.points),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
        },
        "summary": {
            "channel_count": int(len(all_channels)),
            "max_mesh_h": float(max(channel["mesh_h_max"] for channel in all_channels)),
            "max_liouvillian_fro_norm": float(max(channel["liouvillian_fro_norm_max"] for channel in all_channels)),
            "max_finite_difference_K_fro": float(
                max(channel["finite_difference_K_fro_max"] for channel in all_channels)
            ),
            "max_relative_step_generator_variation": float(
                max(channel["max_relative_step_generator_variation"] for channel in all_channels)
            ),
            "max_global_log_bound_with_fro_growth": float(
                max(channel["global_log_bound_with_fro_growth"] for channel in all_channels)
            ),
            "fro_growth_overflow_channel_count": int(
                sum(channel["global_bound_with_fro_growth_status"] == "overflow" for channel in all_channels)
            ),
            "max_sum_half_K_h2_contractive_form": float(
                max(channel["sum_half_K_h2_contractive_form"] for channel in all_channels)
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
