from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from tmp_route_free_split_runtime_probe import h_sm_fn, substrate_rhs
from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_nonautonomous_fdt_v1 import nonautonomous_fdt_path, nonautonomous_fdt_summary
from weak_route_free_nonautonomous_propagator_v1 import fixed_channel_edge_ops, rk4_step_vector
from weak_route_free_runtime_hooks_v1 import RouteFreeRuntimePoint, route_free_bridge_state


def build_states(channel: RouteFreeChannel, grid: np.ndarray) -> tuple[object, ...]:
    adapter = RouteFreeWeakBridgeAdapter(channel=channel, mu_w=2.5e-3)
    x = np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)
    states: list[object] = []
    for idx, L in enumerate(grid):
        dx = np.asarray(substrate_rhs(float(L), x), dtype=float)
        h_sm = np.asarray(h_sm_fn(float(L), x, 2.25), dtype=np.complex128)
        states.append(
            route_free_bridge_state(
                adapter,
                RouteFreeRuntimePoint(
                    energy_gev=2.25,
                    L_km=float(L),
                    x=x,
                    dx_dL=dx,
                    h_sm=h_sm,
                ),
            )
        )
        if idx < grid.size - 1:
            x = rk4_step_vector(substrate_rhs, float(L), x, float(grid[idx + 1] - grid[idx]))
    return tuple(states)


def channel_grid_probe(channel: RouteFreeChannel, point_counts: tuple[int, ...]) -> list[dict[str, object]]:
    ops = fixed_channel_edge_ops(channel)
    rows: list[dict[str, object]] = []
    for count in point_counts:
        grid = np.linspace(0.0, 2.0, int(count))
        states = build_states(channel, grid)
        path = nonautonomous_fdt_path(states, ops, L_grid=grid)
        summary = nonautonomous_fdt_summary(path)
        rows.append(
            {
                "point_count": int(count),
                "dL": float(grid[1] - grid[0]),
                **summary,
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
    out_path = Path("out/weak_batch17_eval_20260401/route_free_nonautonomous_fdt_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
