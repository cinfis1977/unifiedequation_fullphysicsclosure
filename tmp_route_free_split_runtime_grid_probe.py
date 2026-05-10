from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from tmp_route_free_split_runtime_probe import h_sm_fn, substrate_rhs
from weak_route_free_bridge_adapter_v1 import RouteFreeChannel
from weak_route_free_nonautonomous_propagator_v1 import pure_flavor_density
from weak_route_free_split_runtime_v1 import propagate_route_free_split_runtime


def channel_grid_probe(channel: RouteFreeChannel, point_counts: tuple[int, ...]) -> list[dict[str, object]]:
    x0 = np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)
    rows: list[dict[str, object]] = []
    for count in point_counts:
        grid = np.linspace(0.0, 2.0, int(count))
        result = propagate_route_free_split_runtime(
            energy_gev=2.25,
            L_grid=grid,
            channel=channel,
            mu_w=2.5e-3,
            rho0=pure_flavor_density(int(channel.source_flavor)),
            x0=x0,
            substrate_rhs=substrate_rhs,
            h_sm_fn=h_sm_fn,
            diagnostic_lags=8,
        )
        active = slice(1, None)
        rows.append(
            {
                "point_count": int(count),
                "dL": float(grid[1] - grid[0]),
                "max_trace_error": float(np.max(np.abs(result.trace_history - 1.0))),
                "max_hermiticity_error": float(np.max(result.hermiticity_errors)),
                "min_density_eig": float(np.min(result.min_density_eigs)),
                "min_response_block_eig": float(np.min(result.response_block_min_eigs[active])),
                "min_force_noise_block_eig": float(np.min(result.force_noise_block_min_eigs[active])),
                "min_force_noise_lag0_eig": float(np.min(result.force_noise_lag0_min_eigs[active])),
            }
        )
    return rows


def main() -> None:
    point_counts = (17, 33, 65, 129)
    out = {
        "appearance": channel_grid_probe(
            RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0),
            point_counts,
        ),
        "disappearance": channel_grid_probe(
            RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1),
            point_counts,
        ),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_split_runtime_grid_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
