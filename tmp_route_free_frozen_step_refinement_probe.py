from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from weak_route_free_active_theorem_path_v1 import (
    RouteFreeEnergyFrameChannel,
    propagate_intrinsic_route_free_energy_frame_runtime,
    pure_energy_frame_flavor_density,
    route_free_energy_frame_runtime_summary,
)
from weak_route_free_energy_frame_sample_path_v1 import h_sm_fn, sample_x0


def _frob_norm(a: np.ndarray) -> float:
    return float(np.linalg.norm(np.asarray(a, dtype=np.complex128), ord="fro"))


def run_channel(channel: RouteFreeEnergyFrameChannel, point_counts: tuple[int, ...]) -> dict[str, object]:
    runs = []
    for n_points in point_counts:
        grid = np.linspace(0.0, 2.0, int(n_points))
        result = propagate_intrinsic_route_free_energy_frame_runtime(
            energy_gev=2.25,
            L_grid=grid,
            channel=channel,
            mu_w=2.5e-3,
            rho0=pure_energy_frame_flavor_density(int(channel.source_flavor)),
            x0=sample_x0(),
            h_sm_fn=h_sm_fn,
        )
        runs.append(
            {
                "n_points": int(n_points),
                "h": float(np.max(np.diff(grid))),
                "grid": grid,
                "rho": np.asarray(result.reduced_rho_history, dtype=np.complex128),
                "summary": route_free_energy_frame_runtime_summary(result),
            }
        )

    pair_errors = []
    for coarse, fine in zip(runs[:-1], runs[1:]):
        stride = int((int(fine["n_points"]) - 1) / (int(coarse["n_points"]) - 1))
        if stride <= 0 or (int(fine["n_points"]) - 1) % (int(coarse["n_points"]) - 1) != 0:
            raise ValueError("point_counts must define nested grids")
        fine_on_coarse = fine["rho"][::stride]
        diff = coarse["rho"] - fine_on_coarse
        node_errors = np.asarray([_frob_norm(delta) for delta in diff], dtype=np.float64)
        pair_errors.append(
            {
                "coarse_points": int(coarse["n_points"]),
                "fine_points": int(fine["n_points"]),
                "coarse_h": float(coarse["h"]),
                "fine_h": float(fine["h"]),
                "max_reduced_rho_fro_error": float(np.max(node_errors)),
                "final_reduced_rho_fro_error": float(node_errors[-1]),
                "target_probability_delta": float(
                    abs(coarse["summary"]["target_probability_final"] - fine["summary"]["target_probability_final"])
                ),
            }
        )

    empirical_orders = []
    for first, second in zip(pair_errors[:-1], pair_errors[1:]):
        e1 = float(first["max_reduced_rho_fro_error"])
        e2 = float(second["max_reduced_rho_fro_error"])
        order = None if e1 <= 0.0 or e2 <= 0.0 else math.log(e1 / e2, 2.0)
        empirical_orders.append(
            {
                "from_pairs": f"{first['coarse_points']}->{first['fine_points']} and {second['coarse_points']}->{second['fine_points']}",
                "max_error_order_base2": None if order is None else float(order),
            }
        )

    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "point_counts": [int(v) for v in point_counts],
        "runs": [
            {
                "n_points": int(run["n_points"]),
                "h": float(run["h"]),
                "runtime_summary": run["summary"],
            }
            for run in runs
        ],
        "pair_errors": pair_errors,
        "empirical_orders": empirical_orders,
    }


def main() -> None:
    point_counts = (9, 17, 33)
    out = {
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "canonical_substrate_law": "theta_prime = mu_w * (1 + q^2 + p^2 + (xi_ord - 1)^2) * sin(2 theta)",
        "point_counts": [int(v) for v in point_counts],
        "note": "Nested-grid self-convergence of the active theorem runtime; not a benchmark and not a fitted tuning procedure.",
        "appearance": run_channel(
            RouteFreeEnergyFrameChannel(channel_type="appearance", source_flavor=1, target_flavor=0),
            point_counts,
        ),
        "disappearance": run_channel(
            RouteFreeEnergyFrameChannel(channel_type="disappearance", source_flavor=1, target_flavor=1),
            point_counts,
        ),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_frozen_step_refinement_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
