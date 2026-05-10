from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_energy_frame_sample_path_v1 import h_sm_fn, sample_x0, substrate_rhs
from weak_route_free_energy_frame_auxiliary_reproduction_v1 import (
    energy_frame_auxiliary_reproduction,
    energy_frame_auxiliary_reproduction_summary,
)
from weak_route_free_energy_frame_runtime_v1 import (
    RouteFreeEnergyFrameChannel,
    build_energy_frame_runtime_inputs,
    fixed_energy_frame_edge_ops,
)


def channel_grid_probe(channel: RouteFreeEnergyFrameChannel, point_counts: tuple[int, ...]) -> list[dict[str, object]]:
    ops = fixed_energy_frame_edge_ops(channel)
    rows: list[dict[str, object]] = []
    for count in point_counts:
        grid = np.linspace(0.0, 2.0, int(count))
        _x_hist, states, _h_systems = build_energy_frame_runtime_inputs(
            energy_gev=2.25,
            L_grid=grid,
            channel=channel,
            mu_w=2.5e-3,
            x0=sample_x0(),
            substrate_rhs=substrate_rhs,
            h_sm_fn=h_sm_fn,
        )
        result = energy_frame_auxiliary_reproduction(states, ops, L_grid=grid)
        rows.append(
            {
                "point_count": int(count),
                "dL": float(grid[1] - grid[0]),
                **energy_frame_auxiliary_reproduction_summary(result),
            }
        )
    return rows


def main() -> None:
    point_counts = (17, 33, 65)
    out = {
        "appearance": channel_grid_probe(
            RouteFreeEnergyFrameChannel(channel_type="appearance", source_flavor=1, target_flavor=0),
            point_counts,
        ),
        "disappearance": channel_grid_probe(
            RouteFreeEnergyFrameChannel(channel_type="disappearance", source_flavor=1, target_flavor=1),
            point_counts,
        ),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_energy_frame_auxiliary_reproduction_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
