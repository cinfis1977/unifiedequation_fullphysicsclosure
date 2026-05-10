from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_active_theorem_path_v1 import (
    RouteFreeEnergyFrameChannel,
    assert_active_theorem_path_clean,
    propagate_intrinsic_route_free_energy_frame_runtime,
    pure_energy_frame_flavor_density,
    route_free_energy_frame_runtime_summary,
)
from weak_route_free_energy_frame_sample_path_v1 import h_sm_fn, sample_x0


def channel_probe(channel: RouteFreeEnergyFrameChannel) -> dict[str, object]:
    grid = np.linspace(0.0, 2.0, 9)
    result = propagate_intrinsic_route_free_energy_frame_runtime(
        energy_gev=2.25,
        L_grid=grid,
        channel=channel,
        mu_w=2.5e-3,
        rho0=pure_energy_frame_flavor_density(int(channel.source_flavor)),
        x0=sample_x0(),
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
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "canonical_substrate_law": "theta_prime = mu_w * (1 + q^2 + p^2 + (xi_ord - 1)^2) * sin(2 theta)",
        "source_audit": assert_active_theorem_path_clean(Path.cwd()),
        "appearance": channel_probe(
            RouteFreeEnergyFrameChannel(channel_type="appearance", source_flavor=1, target_flavor=0)
        ),
        "disappearance": channel_probe(
            RouteFreeEnergyFrameChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)
        ),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_active_theorem_path_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
