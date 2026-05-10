from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_active_theorem_path_v1 import (
    RouteFreeEnergyFrameChannel,
    assert_active_theorem_path_clean,
    propagate_route_free_energy_frame_runtime,
    pure_energy_frame_flavor_density,
    route_free_energy_frame_runtime_summary,
)
from weak_route_free_energy_frame_passivity_condition_v1 import (
    energy_passivity_path,
    energy_passivity_summary,
)
from weak_route_free_energy_frame_runtime_v1 import build_energy_frame_runtime_inputs
from weak_route_free_energy_frame_sample_path_v1 import h_sm_fn, sample_x0
from weak_route_free_intrinsic_substrate_dynamics_v1 import (
    RouteFreeIntrinsicSubstrateParams,
    intrinsic_admissibility_grid,
    intrinsic_substrate_rhs,
)


def substrate_rhs_for_probe(L: float, x: np.ndarray) -> np.ndarray:
    return intrinsic_substrate_rhs(float(L), x, RouteFreeIntrinsicSubstrateParams())


def channel_passivity_probe(channel: RouteFreeEnergyFrameChannel) -> dict[str, object]:
    grid = np.linspace(0.0, 2.0, 33)
    x_hist, states, _h_systems = build_energy_frame_runtime_inputs(
        energy_gev=2.25,
        L_grid=grid,
        channel=channel,
        mu_w=2.5e-3,
        x0=sample_x0(),
        substrate_rhs=substrate_rhs_for_probe,
        h_sm_fn=h_sm_fn,
    )
    dx_hist = np.asarray([substrate_rhs_for_probe(float(L), x) for L, x in zip(grid, x_hist)], dtype=float)
    path = energy_passivity_path(
        kernels=tuple(state.kernel for state in states),
        x_history=x_hist,
        dx_history=dx_hist,
        L_grid=grid,
        mu_w=2.5e-3,
    )
    return energy_passivity_summary(path)


def channel_runtime_probe(channel: RouteFreeEnergyFrameChannel) -> dict[str, object]:
    grid = np.linspace(0.0, 2.0, 9)
    result = propagate_route_free_energy_frame_runtime(
        energy_gev=2.25,
        L_grid=grid,
        channel=channel,
        mu_w=2.5e-3,
        rho0=pure_energy_frame_flavor_density(int(channel.source_flavor)),
        x0=sample_x0(),
        substrate_rhs=substrate_rhs_for_probe,
        h_sm_fn=h_sm_fn,
    )
    return route_free_energy_frame_runtime_summary(result)


def main() -> None:
    appearance = RouteFreeEnergyFrameChannel(channel_type="appearance", source_flavor=1, target_flavor=0)
    disappearance = RouteFreeEnergyFrameChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)
    params = RouteFreeIntrinsicSubstrateParams()
    out = {
        "source_audit": assert_active_theorem_path_clean(Path.cwd()),
        "intrinsic_admissibility_grid": intrinsic_admissibility_grid(
            q_values=np.linspace(-0.5, 0.5, 7),
            p_values=np.linspace(-0.5, 0.5, 7),
            phi_values=np.linspace(-1.4, 1.4, 15),
            chi_values=np.linspace(-1.4, 1.4, 15),
            xi_values=np.linspace(0.5, 1.5, 5),
            params=params,
        ),
        "appearance_passivity_path": channel_passivity_probe(appearance),
        "disappearance_passivity_path": channel_passivity_probe(disappearance),
        "appearance_runtime": channel_runtime_probe(appearance),
        "disappearance_runtime": channel_runtime_probe(disappearance),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_intrinsic_substrate_dynamics_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
