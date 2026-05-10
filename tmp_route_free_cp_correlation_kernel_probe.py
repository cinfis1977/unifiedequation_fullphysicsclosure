from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_cp_correlation_kernel_v1 import cp_correlation_bin, min_block_toeplitz_eig
from weak_route_free_cp_dilation_v1 import contractive_history_system_from_kernel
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


def edge_mode_matrix(ops: tuple[np.ndarray, ...]) -> np.ndarray:
    import weak_route_free_kernel_v1 as rf

    if not ops:
        return np.zeros((rf.EDGE_DIM, 0), dtype=np.complex128)
    return np.column_stack([rf.edge_lift(op) for op in ops]).astype(np.complex128)


def hermitian_part(a: np.ndarray) -> np.ndarray:
    return 0.5 * (a + a.conj().T)


def lag_summary(coeffs: list[np.ndarray]) -> dict[str, object]:
    return {
        "lag_count": len(coeffs),
        "lag0_min_eig": float(np.min(np.linalg.eigvalsh(hermitian_part(coeffs[0]))).real),
        "lag0_norm": float(np.linalg.norm(coeffs[0])),
        "lag8_norm": float(np.linalg.norm(coeffs[-1])),
        "block_toeplitz_min_eig": min_block_toeplitz_eig(coeffs),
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
    contractive = contractive_history_system_from_kernel(state.kernel)
    fixed_ops = fixed_channel_edge_ops(channel)
    v = edge_mode_matrix(fixed_ops)
    input_modes = contractive.input_map @ v
    output_modes_dag = (v.conj().T @ contractive.output_map).conj().T
    input_coeffs = [cp_correlation_bin(contractive, input_modes, dL=0.25, lag_index=lag) for lag in range(9)]
    output_coeffs = [cp_correlation_bin(contractive, output_modes_dag, dL=0.25, lag_index=lag) for lag in range(9)]
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "operator_count": len(fixed_ops),
        "input_port_correlation": lag_summary(input_coeffs),
        "output_port_correlation": lag_summary(output_coeffs),
        "scale_comparison": {
            "input_port_norm": float(np.linalg.norm(input_modes)),
            "output_port_dag_norm": float(np.linalg.norm(output_modes_dag)),
            "lag0_input_over_output_norm": float(
                np.linalg.norm(input_coeffs[0]) / max(np.linalg.norm(output_coeffs[0]), 1.0e-300)
            ),
        },
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_cp_correlation_kernel_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
