from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_energy_frame_sample_path_v1 import h_sm_fn, sample_x0, substrate_rhs
from weak_route_free_energy_frame_cp_v1 import energy_frame_cp_path
from weak_route_free_energy_frame_enlarged_cp_dynamics_v1 import (
    energy_frame_enlarged_cp_object_summary,
    energy_frame_enlarged_cp_propagation_summary,
    propagate_energy_frame_enlarged_cp,
)
from weak_route_free_energy_frame_runtime_v1 import (
    RouteFreeEnergyFrameChannel,
    build_energy_frame_runtime_inputs,
    fixed_energy_frame_edge_ops,
    pure_energy_frame_flavor_density,
)


def channel_probe(channel: RouteFreeEnergyFrameChannel) -> dict[str, object]:
    grid = np.linspace(0.0, 2.0, 17)
    _x_hist, states, h_systems = build_energy_frame_runtime_inputs(
        energy_gev=2.25,
        L_grid=grid,
        channel=channel,
        mu_w=2.5e-3,
        x0=sample_x0(),
        substrate_rhs=substrate_rhs,
        h_sm_fn=h_sm_fn,
    )
    ops = fixed_energy_frame_edge_ops(channel)
    path = energy_frame_cp_path(states, ops, L_grid=grid)
    propagation = propagate_energy_frame_enlarged_cp(
        path.points,
        ops,
        h_systems,
        rho_system0=pure_energy_frame_flavor_density(int(channel.source_flavor)),
    )
    sample_indices = (0, len(propagation.objects) // 2, len(propagation.objects) - 1)
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "grid": {
            "point_count": int(grid.size),
            "dL": float(grid[1] - grid[0]),
            "L_start": float(grid[0]),
            "L_end": float(grid[-1]),
        },
        "objects": {
            str(idx): energy_frame_enlarged_cp_object_summary(propagation.objects[idx])
            for idx in sample_indices
        },
        "propagation": energy_frame_enlarged_cp_propagation_summary(propagation),
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeEnergyFrameChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeEnergyFrameChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_energy_frame_enlarged_cp_dynamics_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
