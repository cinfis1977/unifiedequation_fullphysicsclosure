from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from tmp_route_free_nonautonomous_fdt_probe import build_states
from weak_route_free_bridge_adapter_v1 import RouteFreeChannel
from weak_route_free_correction_cp_obstruction_v1 import (
    correction_cp_obstruction,
    correction_cp_obstruction_summary,
)
from weak_route_free_nonautonomous_fdt_v1 import nonautonomous_fdt_path
from weak_route_free_nonautonomous_propagator_v1 import fixed_channel_edge_ops


def channel_grid_probe(channel: RouteFreeChannel, point_counts: tuple[int, ...]) -> list[dict[str, object]]:
    ops = fixed_channel_edge_ops(channel)
    rows: list[dict[str, object]] = []
    for count in point_counts:
        grid = np.linspace(0.0, 2.0, int(count))
        states = build_states(channel, grid)
        path = nonautonomous_fdt_path(states, ops, L_grid=grid)
        obstruction = correction_cp_obstruction(path)
        rows.append(
            {
                "point_count": int(count),
                "dL": float(grid[1] - grid[0]),
                **correction_cp_obstruction_summary(obstruction),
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
    out_path = Path("out/weak_batch17_eval_20260401/route_free_correction_cp_obstruction_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
