from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_cp_dilation_v1 import (
    contractive_history_system_from_kernel,
    edge_memory_bin_from_system,
)
from weak_route_free_exact_history_kernel_v1 import q_sector_history_system
from weak_route_free_runtime_hooks_v1 import RouteFreeRuntimePoint, route_free_bridge_state


def herm_err(a: np.ndarray) -> float:
    return float(np.linalg.norm(a - a.conj().T))


def min_eig(a: np.ndarray) -> float:
    h = 0.5 * (a + a.conj().T)
    return float(np.min(np.linalg.eigvalsh(h)).real)


def max_eig(a: np.ndarray) -> float:
    h = 0.5 * (a + a.conj().T)
    return float(np.max(np.linalg.eigvalsh(h)).real)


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
    original = q_sector_history_system(state.kernel)
    contractive = contractive_history_system_from_kernel(state.kernel)
    lyap_resid = original.generator.conj().T @ contractive.metric + contractive.metric @ original.generator + np.eye(
        original.generator.shape[0],
        dtype=np.complex128,
    )
    contractive_resid = contractive.generator + contractive.generator.conj().T + contractive.damping_matrix
    kernel_diffs = []
    for lag in range(9):
        orig_bin = edge_memory_bin_from_system(original, dL=0.25, lag_index=lag)
        trans_bin = edge_memory_bin_from_system(contractive, dL=0.25, lag_index=lag)
        kernel_diffs.append(float(np.linalg.norm(orig_bin - trans_bin)))
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "metric": {
            "shape": list(contractive.metric.shape),
            "hermiticity_error": herm_err(contractive.metric),
            "min_eig": min_eig(contractive.metric),
            "condition_number": float(np.linalg.cond(contractive.metric)),
            "lyapunov_residual_norm": float(np.linalg.norm(lyap_resid)),
        },
        "contractive_generator": {
            "shape": list(contractive.generator.shape),
            "spectral_abscissa": float(np.max(np.linalg.eigvals(contractive.generator).real)),
            "hermitian_part_max_eig": max_eig(contractive.generator + contractive.generator.conj().T),
            "damping_min_eig": min_eig(contractive.damping_matrix),
            "damping_hermiticity_error": herm_err(contractive.damping_matrix),
            "contractive_residual_norm": float(np.linalg.norm(contractive_resid)),
        },
        "auxiliary_gksl": {
            "h_aux_hermiticity_error": herm_err(contractive.h_aux),
            "auxiliary_hamiltonian_shape": list(contractive.auxiliary_hamiltonian.shape),
            "auxiliary_hamiltonian_hermiticity_error": herm_err(contractive.auxiliary_hamiltonian),
            "collapse_count": len(contractive.collapse_ops),
            "collapse_shapes": [list(op.shape) for op in contractive.collapse_ops],
            "collapse_reconstructed_damping_error": float(
                np.linalg.norm(
                    sum((op[0, 1:].conj()[:, None] @ op[0, 1:][None, :]) for op in contractive.collapse_ops)
                    - contractive.damping_matrix
                )
            )
            if contractive.collapse_ops
            else float(np.linalg.norm(contractive.damping_matrix)),
        },
        "kernel_invariance": {
            "max_edge_bin_diff_lag0_8": float(max(kernel_diffs)),
            "edge_bin_diffs": kernel_diffs,
        },
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_cp_dilation_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
