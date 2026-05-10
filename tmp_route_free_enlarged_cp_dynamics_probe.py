from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from tmp_route_free_response_noise_split_probe import h_sm_sample
from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_enlarged_cp_dynamics_v1 import (
    enlarged_cp_diagnostic_summary,
    enlarged_cp_object,
    exact_liouvillian_step,
    joint_density,
    partial_trace_auxiliary,
)
from weak_route_free_nonautonomous_propagator_v1 import fixed_channel_edge_ops, pure_flavor_density
from weak_route_free_runtime_hooks_v1 import RouteFreeRuntimePoint, route_free_bridge_state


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
    h_system = np.asarray(point.h_sm + state.h_geo, dtype=np.complex128)
    obj = enlarged_cp_object(state, ops, h_system=h_system)
    rho0 = joint_density(pure_flavor_density(int(channel.source_flavor)), obj.auxiliary_density)
    rho1 = exact_liouvillian_step(rho0, obj.liouvillian, dL=0.125)
    rho_reduced = partial_trace_auxiliary(rho1, system_dim=3, auxiliary_dim=obj.h_auxiliary.shape[0])
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "operator_count": len(ops),
        "object": enlarged_cp_diagnostic_summary(obj),
        "joint_step": {
            "initial_trace": float(np.trace(rho0).real),
            "final_trace_real": float(np.trace(rho1).real),
            "final_trace_imag": float(np.trace(rho1).imag),
            "trace_error": float(abs(np.trace(rho1) - 1.0)),
            "hermiticity_error": float(np.linalg.norm(rho1 - rho1.conj().T)),
            "min_joint_eig": float(np.min(np.linalg.eigvalsh(0.5 * (rho1 + rho1.conj().T))).real),
        },
        "reduced_system": {
            "trace_real": float(np.trace(rho_reduced).real),
            "trace_imag": float(np.trace(rho_reduced).imag),
            "hermiticity_error": float(np.linalg.norm(rho_reduced - rho_reduced.conj().T)),
            "min_eig": float(np.min(np.linalg.eigvalsh(0.5 * (rho_reduced + rho_reduced.conj().T))).real),
            "diag": [float(v.real) for v in np.diag(rho_reduced)],
        },
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_enlarged_cp_dynamics_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
