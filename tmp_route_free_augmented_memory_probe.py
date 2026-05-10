from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_augmented_memory_v1 import (
    exact_constant_input_memory_step,
    lindblad_cross_dissipator,
    rk4_step_augmented_density_memory,
    route_free_augmented_memory_tail,
    zero_route_free_augmented_memory,
)
from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_exact_history_kernel_v1 import edge_memory_bin, edge_mode_matrix
from weak_route_free_runtime_hooks_v1 import RouteFreeRuntimePoint, route_free_bridge_state


def herm_err(a: np.ndarray) -> float:
    return float(np.linalg.norm(a - a.conj().T))


def pure_flavor_density(index: int) -> np.ndarray:
    rho = np.zeros((3, 3), dtype=np.complex128)
    rho[int(index), int(index)] = 1.0
    return rho


def constant_input_bin_tail(state, rho: np.ndarray, *, dL: float, steps: int) -> np.ndarray:
    ops = tuple(np.asarray(op, dtype=np.complex128) for op in state.lindblad_ops)
    v = edge_mode_matrix(ops)
    out = np.zeros((3, 3), dtype=np.complex128)
    for lag in range(int(steps)):
        coeff = v.conj().T @ edge_memory_bin(state.kernel, dL=float(dL), lag_index=lag) @ v
        for i, op_i in enumerate(ops):
            for j, op_j in enumerate(ops):
                out = out + coeff[i, j] * lindblad_cross_dissipator(rho, op_i, op_j)
    return out


def channel_probe(channel: RouteFreeChannel) -> dict[str, object]:
    h_sm = np.asarray(
        [
            [0.20, 0.03 + 0.02j, -0.01 + 0.015j],
            [0.03 - 0.02j, -0.06, 0.025 - 0.012j],
            [-0.01 - 0.015j, 0.025 + 0.012j, -0.14],
        ],
        dtype=np.complex128,
    )
    point = RouteFreeRuntimePoint(
        energy_gev=2.25,
        L_km=10.0,
        x=np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float),
        dx_dL=np.asarray([0.01, -0.02, 0.03, -0.04, 0.05], dtype=float),
        h_sm=h_sm,
    )
    adapter = RouteFreeWeakBridgeAdapter(channel=channel, mu_w=2.5e-3)
    state = route_free_bridge_state(adapter, point)
    rho = pure_flavor_density(int(channel.source_flavor))
    memory = zero_route_free_augmented_memory(state)
    dL = 0.25
    steps = 8
    for _ in range(steps):
        memory = exact_constant_input_memory_step(memory, rho, dL=dL)
    tail_aug = route_free_augmented_memory_tail(memory)
    tail_bins = constant_input_bin_tail(state, rho, dL=dL, steps=steps)
    diff = tail_aug - tail_bins
    rho_next, memory_next = rk4_step_augmented_density_memory(rho, state.h_geo, zero_route_free_augmented_memory(state), dL=dL)
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "state": {
            "h_geo_norm": float(np.linalg.norm(state.h_geo)),
            "lindblad_count": len(state.lindblad_ops),
        },
        "memory": {
            "aux_shape": list(memory.aux.shape),
            "input_modes_shape": list(memory.input_modes.shape),
            "output_modes_shape": list(memory.output_modes.shape),
            "constant_input_steps": steps,
            "constant_input_dL": dL,
            "tail_aug_norm": float(np.linalg.norm(tail_aug)),
            "tail_bins_norm": float(np.linalg.norm(tail_bins)),
            "tail_diff_norm": float(np.linalg.norm(diff)),
            "tail_relative_error": float(np.linalg.norm(diff) / max(np.linalg.norm(tail_bins), 1.0e-30)),
            "tail_aug_hermiticity_error": herm_err(tail_aug),
            "tail_bins_hermiticity_error": herm_err(tail_bins),
            "tail_aug_trace_abs": float(abs(np.trace(tail_aug))),
        },
        "rk4_smoke": {
            "rho_next_shape": list(rho_next.shape),
            "rho_next_hermiticity_error": herm_err(rho_next),
            "rho_next_trace": [float(np.trace(rho_next).real), float(np.trace(rho_next).imag)],
            "memory_next_aux_norm": float(np.linalg.norm(memory_next.aux)),
        },
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_augmented_memory_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
