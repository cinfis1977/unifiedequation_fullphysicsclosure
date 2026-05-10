from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_fdt_identity_v1 import fdt_identity_history, fdt_identity_summary
from weak_route_free_nonautonomous_propagator_v1 import fixed_channel_edge_ops
from weak_route_free_runtime_hooks_v1 import RouteFreeRuntimePoint, route_free_bridge_state


def h_sm_sample() -> np.ndarray:
    return np.asarray(
        [
            [0.20, 0.03 + 0.02j, -0.01 + 0.015j],
            [0.03 - 0.02j, -0.06, 0.025 - 0.012j],
            [-0.01 - 0.015j, 0.025 + 0.012j, -0.14],
        ],
        dtype=np.complex128,
    )


def channel_probe(channel: RouteFreeChannel) -> dict[str, object]:
    point = RouteFreeRuntimePoint(
        energy_gev=2.25,
        L_km=0.0,
        x=np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float),
        dx_dL=np.asarray([0.01, -0.02, 0.03, -0.04, 0.05], dtype=float),
        h_sm=h_sm_sample(),
    )
    adapter = RouteFreeWeakBridgeAdapter(channel=channel, mu_w=2.5e-3)
    state = route_free_bridge_state(adapter, point)
    ops = fixed_channel_edge_ops(channel)
    identity = fdt_identity_history(state, ops, dL=0.25, max_lags=8)
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "operator_count": len(ops),
        "summary": fdt_identity_summary(identity),
        "shapes": {
            "input_modes": list(identity.input_modes.shape),
            "output_modes": list(identity.output_modes.shape),
            "poisson_matrix": list(identity.poisson_matrix.shape),
            "physical_covariance": list(identity.physical_covariance.shape),
        },
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_fdt_identity_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
