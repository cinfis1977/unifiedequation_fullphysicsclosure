from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_lamb_shift_v1 import (
    decompose_memory_coefficient_bin,
    dissipative_action_from_matrix,
    lamb_shift_action,
)
from weak_route_free_runtime_hooks_v1 import RouteFreeRuntimePoint, route_free_bridge_state
from weak_route_free_split_augmented_memory_v1 import (
    exact_constant_input_split_memory_step,
    route_free_split_augmented_tails,
    zero_route_free_split_augmented_memory,
)


def herm_err(a: np.ndarray) -> float:
    return float(np.linalg.norm(a - a.conj().T))


def pure_flavor_density(index: int) -> np.ndarray:
    rho = np.zeros((3, 3), dtype=np.complex128)
    rho[int(index), int(index)] = 1.0
    return rho


def reference_decomposed_tails(state, rho: np.ndarray, *, dL: float, steps: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    ops = tuple(np.asarray(op, dtype=np.complex128) for op in state.lindblad_ops)
    dissipative = np.zeros((3, 3), dtype=np.complex128)
    lamb = np.zeros((3, 3), dtype=np.complex128)
    for lag in range(int(steps)):
        dec = decompose_memory_coefficient_bin(state, dL=float(dL), lag_index=lag)
        dissipative = dissipative + dissipative_action_from_matrix(rho, dec.dissipative_matrix, ops)
        lamb = lamb + lamb_shift_action(rho, dec.lamb_shift_operator)
    return dissipative, lamb, dissipative + lamb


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
    dL = 0.25
    steps = 8
    memory = zero_route_free_split_augmented_memory(state)
    for _ in range(steps):
        memory = exact_constant_input_split_memory_step(memory, rho, dL=dL)
    split_d, split_l, split_total = route_free_split_augmented_tails(memory)
    ref_d, ref_l, ref_total = reference_decomposed_tails(state, rho, dL=dL, steps=steps)
    diff_d = split_d - ref_d
    diff_l = split_l - ref_l
    diff_total = split_total - ref_total
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "state": {
            "h_geo_norm": float(np.linalg.norm(state.h_geo)),
            "lindblad_count": len(state.lindblad_ops),
        },
        "memory": {
            "direct_dissipative_aux_shape": list(memory.direct_dissipative_aux.shape),
            "adjoint_dissipative_aux_shape": list(memory.adjoint_dissipative_aux.shape),
            "direct_lamb_aux_shape": list(memory.direct_lamb_aux.shape),
            "adjoint_lamb_aux_shape": list(memory.adjoint_lamb_aux.shape),
            "constant_input_steps": steps,
            "constant_input_dL": dL,
        },
        "comparison": {
            "split_dissipative_norm": float(np.linalg.norm(split_d)),
            "reference_dissipative_norm": float(np.linalg.norm(ref_d)),
            "dissipative_diff_norm": float(np.linalg.norm(diff_d)),
            "dissipative_relative_error": float(np.linalg.norm(diff_d) / max(np.linalg.norm(ref_d), 1.0e-30)),
            "split_lamb_norm": float(np.linalg.norm(split_l)),
            "reference_lamb_norm": float(np.linalg.norm(ref_l)),
            "lamb_diff_norm": float(np.linalg.norm(diff_l)),
            "lamb_relative_error": float(np.linalg.norm(diff_l) / max(np.linalg.norm(ref_l), 1.0e-30)),
            "split_total_norm": float(np.linalg.norm(split_total)),
            "reference_total_norm": float(np.linalg.norm(ref_total)),
            "total_diff_norm": float(np.linalg.norm(diff_total)),
            "total_relative_error": float(np.linalg.norm(diff_total) / max(np.linalg.norm(ref_total), 1.0e-30)),
        },
        "generator_invariants": {
            "split_dissipative_hermiticity_error": herm_err(split_d),
            "split_lamb_hermiticity_error": herm_err(split_l),
            "split_total_hermiticity_error": herm_err(split_total),
            "split_dissipative_trace_abs": float(abs(np.trace(split_d))),
            "split_lamb_trace_abs": float(abs(np.trace(split_l))),
            "split_total_trace_abs": float(abs(np.trace(split_total))),
        },
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_split_augmented_memory_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
