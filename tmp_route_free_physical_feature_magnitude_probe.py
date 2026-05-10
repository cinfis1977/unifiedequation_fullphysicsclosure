from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

import weak_route_free_kernel_core_v1 as rf


def _preserve_physical_feature_magnitude(a: np.ndarray, *, tol: float = 1.0e-14) -> np.ndarray:
    _ = tol
    return np.asarray(a, dtype=np.complex128)


ACTIVE_SOURCE_ALREADY_PRESERVES_MAGNITUDE = not hasattr(rf, "_normalize_hs")

if not ACTIVE_SOURCE_ALREADY_PRESERVES_MAGNITUDE:
    # Diagnostic-only monkeypatch.  The active source is not modified here.
    rf._normalize_hs = _preserve_physical_feature_magnitude  # type: ignore[attr-defined]

from tmp_route_free_physical_unit_handoff_audit import operator_budget  # noqa: E402
from tmp_route_free_t2k_validation_adapter import (  # noqa: E402
    PMNSParams,
    _assert_gate_passed,
    _load_json,
    pmns_hamiltonian_per_km,
    representative_energy,
    sm_probability,
)
from weak_route_free_active_theorem_path_v1 import (  # noqa: E402
    RouteFreeEnergyFrameChannel,
    propagate_intrinsic_route_free_energy_frame_runtime,
    pure_energy_frame_flavor_density,
    route_free_energy_frame_runtime_summary,
)


ROOT = Path(__file__).resolve().parent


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
    parser = argparse.ArgumentParser(
        description="Diagnostic-only probe preserving physical SM feature magnitudes in route-free kernel construction."
    )
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--points", type=int, default=5)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_physical_feature_magnitude_probe.json",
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
        p_rf, runtime_summary, budget = run_channel(
            energy_gev=energy,
            baseline_km=baseline_km,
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
            "baseline_km": float(baseline_km),
            "p_sm": float(p_sm),
            "p_route_free_physical_feature_magnitude": float(p_rf),
            "probability_ratio_route_free_over_sm": float(p_rf / max(p_sm, 1.0e-300)),
            "runtime_summary": runtime_summary,
            "operator_budget": budget,
        }

    interaction_ratios = [
        float(v["operator_budget"]["interaction_action_over_system_action"])
        for v in channels.values()
    ]
    out = {
        "current_label": "diagnostic-only physical feature magnitude probe",
        "full_physics_closure": False,
        "targeted_open_circle": "physical dimensionalization of SM feature pullback inside route-free kernel construction",
        "what_was_done": (
            "Active source already preserves physical SM feature magnitudes; reran the representative T2K "
            "route-free runtime."
            if ACTIVE_SOURCE_ALREADY_PRESERVES_MAGNITUDE
            else "Replaced HS-normalized SM feature directions with physically dimensioned SM feature operators "
            "inside this process only, then reran the representative T2K route-free runtime."
        ),
        "active_source_modified": False,
        "diagnostic_only": True,
        "active_source_already_preserves_magnitude": bool(ACTIVE_SOURCE_ALREADY_PRESERVES_MAGNITUDE),
        "closure_gate_pass_before_probe": bool(gate.get("gate_pass", False)),
        "forbidden_as_solution": (
            "This probe is not a solution. Promotion would require a theorem update proving that the physical "
            "SM pullback, not the normalized direction bundle, is the model-faithful kernel object."
        ),
        "settings": {
            "points": int(args.points),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
        },
        "summary": {
            "max_interaction_over_system_action": float(max(interaction_ratios)),
            "min_interaction_over_system_action": float(min(interaction_ratios)),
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
