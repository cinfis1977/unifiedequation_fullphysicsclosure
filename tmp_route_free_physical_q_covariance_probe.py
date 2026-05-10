from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_nonautonomous_propagator_v1 import fixed_channel_edge_ops
from weak_route_free_physical_q_covariance_v1 import (
    physical_force_noise_history,
    physical_noise_history_summary,
)
from weak_route_free_response_noise_split_v1 import response_noise_history, response_noise_separation_summary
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


def hermitian_part(a: np.ndarray) -> np.ndarray:
    return 0.5 * (a + a.conj().T)


def spectrum_summary(a: np.ndarray) -> dict[str, float]:
    vals = np.linalg.eigvalsh(hermitian_part(a))
    return {
        "min_eig": float(np.min(vals).real),
        "max_eig": float(np.max(vals).real),
        "norm": float(np.linalg.norm(a)),
        "hermiticity_error": float(np.linalg.norm(a - a.conj().T)),
    }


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

    identity_history = response_noise_history(state, ops, dL=0.25, max_lags=8)
    identity_summary = response_noise_separation_summary(identity_history)["force_noise"]
    physical_history = physical_force_noise_history(state, ops, dL=0.25, max_lags=8)
    physical_summary = physical_noise_history_summary(physical_history)
    physical = physical_history.physical_covariance

    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "operator_count": len(ops),
        "physical_q_covariance": {
            "energy_matrix": spectrum_summary(physical.energy_matrix),
            "covariance": spectrum_summary(physical.covariance),
            "contractive_covariance": spectrum_summary(physical_history.contractive_covariance),
            "langevin_noise": spectrum_summary(physical.langevin_noise),
            "expected_langevin_noise": spectrum_summary(physical.expected_langevin_noise),
            "langevin_noise_expected_residual": float(
                np.linalg.norm(physical.langevin_noise - physical.expected_langevin_noise)
            ),
        },
        "force_noise_comparison": {
            "identity_contract_covariance": identity_summary,
            "physical_energy_covariance": physical_summary,
            "lag0_physical_over_identity_norm": float(
                np.linalg.norm(physical_history.force_noise_bins[0])
                / max(float(identity_summary["lag0_norm"]), 1.0e-300)
            ),
        },
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_physical_q_covariance_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
