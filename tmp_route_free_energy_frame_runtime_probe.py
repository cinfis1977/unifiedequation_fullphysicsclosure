from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_energy_frame_sample_path_v1 import h_sm_fn, sample_x0, substrate_rhs
from weak_route_free_energy_frame_runtime_v1 import (
    RouteFreeEnergyFrameChannel,
    pure_energy_frame_flavor_density,
    propagate_route_free_energy_frame_runtime,
    route_free_energy_frame_runtime_summary,
)


def channel_probe(channel: RouteFreeEnergyFrameChannel) -> dict[str, object]:
    grid = np.linspace(0.0, 2.0, 17)
    result = propagate_route_free_energy_frame_runtime(
        energy_gev=2.25,
        L_grid=grid,
        channel=channel,
        mu_w=2.5e-3,
        rho0=pure_energy_frame_flavor_density(int(channel.source_flavor)),
        x0=sample_x0(),
        substrate_rhs=substrate_rhs,
        h_sm_fn=h_sm_fn,
    )
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        **route_free_energy_frame_runtime_summary(result),
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeEnergyFrameChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeEnergyFrameChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_energy_frame_runtime_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
