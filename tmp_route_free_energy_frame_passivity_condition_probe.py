from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import weak_route_free_kernel_core_v1 as rf
from weak_route_free_energy_frame_passivity_condition_v1 import (
    energy_passivity_path,
    energy_passivity_summary,
)
from weak_route_free_energy_frame_runtime_v1 import (
    RouteFreeEnergyFrameChannel,
    build_energy_frame_runtime_inputs,
)
from weak_route_free_energy_frame_sample_path_v1 import h_sm_fn, sample_x0, substrate_rhs


def build_clean_path(
    channel: RouteFreeEnergyFrameChannel,
    grid: np.ndarray,
    *,
    dx_override: np.ndarray | None = None,
) -> tuple[tuple[rf.RouteFreeWeakKernel, ...], np.ndarray, np.ndarray]:
    x_hist, states, _h_systems = build_energy_frame_runtime_inputs(
        energy_gev=2.25,
        L_grid=grid,
        channel=channel,
        mu_w=2.5e-3,
        x0=sample_x0(),
        substrate_rhs=substrate_rhs,
        h_sm_fn=h_sm_fn,
    )
    dx_hist = np.asarray([substrate_rhs(float(L), x) for L, x in zip(grid, x_hist)], dtype=float)
    if dx_override is not None:
        dx_hist = np.asarray(dx_override, dtype=float)
    kernels = tuple(state.kernel for state in states)
    return kernels, x_hist, dx_hist


def channel_probe(channel: RouteFreeEnergyFrameChannel, point_counts: tuple[int, ...]) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for count in point_counts:
        grid = np.linspace(0.0, 2.0, int(count))
        kernels, x_hist, dx_hist = build_clean_path(channel, grid)
        path = energy_passivity_path(
            kernels=kernels,
            x_history=x_hist,
            dx_history=dx_hist,
            L_grid=grid,
            mu_w=2.5e-3,
        )
        rows.append(
            {
                "point_count": int(count),
                "dL": float(grid[1] - grid[0]),
                **energy_passivity_summary(path),
            }
        )
    return rows


def counterexample_probe(channel: RouteFreeEnergyFrameChannel) -> dict[str, object]:
    grid = np.linspace(0.0, 2.0, 17)
    kernels, x_hist, dx_hist = build_clean_path(channel, grid)
    bad_dx = np.asarray(dx_hist, dtype=float)
    bad_dx[:, 2] = -np.abs(bad_dx[:, 2])
    bad_dx[:, 3] = np.abs(bad_dx[:, 3])
    path = energy_passivity_path(
        kernels=kernels,
        x_history=x_hist,
        dx_history=bad_dx,
        L_grid=grid,
        mu_w=2.5e-3,
    )
    return energy_passivity_summary(path)


def main() -> None:
    point_counts = (17, 65, 129)
    appearance = RouteFreeEnergyFrameChannel(channel_type="appearance", source_flavor=1, target_flavor=0)
    disappearance = RouteFreeEnergyFrameChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)
    out = {
        "appearance_sample_path": channel_probe(appearance, point_counts),
        "disappearance_sample_path": channel_probe(disappearance, point_counts),
        "appearance_counterexample_velocity": counterexample_probe(appearance),
        "disappearance_counterexample_velocity": counterexample_probe(disappearance),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_energy_frame_passivity_condition_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
