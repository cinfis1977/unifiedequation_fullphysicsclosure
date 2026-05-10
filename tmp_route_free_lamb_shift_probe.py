from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_lamb_shift_v1 import (
    decompose_memory_coefficient_bin,
    decomposed_memory_action,
    dissipative_action_from_matrix,
    lamb_shift_action,
    route_free_dissipative_lamb_shift_history,
)
from weak_route_free_runtime_hooks_v1 import RouteFreeRuntimePoint, route_free_bridge_state


def herm_err(a: np.ndarray) -> float:
    return float(np.linalg.norm(a - a.conj().T))


def pure_flavor_density(index: int) -> np.ndarray:
    rho = np.zeros((3, 3), dtype=np.complex128)
    rho[int(index), int(index)] = 1.0
    return rho


def matrix_min_eig(a: np.ndarray) -> float:
    h = 0.5 * (a + a.conj().T)
    return float(np.min(np.linalg.eigvalsh(h)).real)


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
    ops = tuple(np.asarray(op, dtype=np.complex128) for op in state.lindblad_ops)
    rho = pure_flavor_density(int(channel.source_flavor))
    dissipative_weights, lamb_shift_ops, history_ops = route_free_dissipative_lamb_shift_history(
        state,
        dL=0.25,
        max_lags=8,
    )

    per_lag: list[dict[str, object]] = []
    dL = 0.25
    for lag in range(9):
        dec = decompose_memory_coefficient_bin(state, dL=dL, lag_index=lag)
        dissipative = dissipative_action_from_matrix(rho, dec.dissipative_matrix, ops)
        lamb = lamb_shift_action(rho, dec.lamb_shift_operator)
        total = decomposed_memory_action(rho, dec, ops)
        per_lag.append(
            {
                "lag": lag,
                "coefficient_norm": float(np.linalg.norm(dec.coefficient)),
                "coefficient_nonhermiticity": herm_err(dec.coefficient),
                "dissipative_matrix_norm": float(np.linalg.norm(dec.dissipative_matrix)),
                "dissipative_matrix_min_eig": matrix_min_eig(dec.dissipative_matrix),
                "lamb_shift_matrix_norm": float(np.linalg.norm(dec.lamb_shift_matrix)),
                "lamb_shift_operator_norm": float(np.linalg.norm(dec.lamb_shift_operator)),
                "lamb_shift_operator_hermiticity_error": herm_err(dec.lamb_shift_operator),
                "lamb_shift_operator_trace_abs": float(abs(np.trace(dec.lamb_shift_operator))),
                "dissipative_action_hermiticity_error": herm_err(dissipative),
                "dissipative_action_trace_abs": float(abs(np.trace(dissipative))),
                "lamb_shift_action_hermiticity_error": herm_err(lamb),
                "lamb_shift_action_trace_abs": float(abs(np.trace(lamb))),
                "decomposed_action_hermiticity_error": herm_err(total),
                "decomposed_action_trace_abs": float(abs(np.trace(total))),
            }
        )
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "operator_count": len(ops),
        "history_shapes": {
            "dissipative_weights": list(dissipative_weights.shape),
            "lamb_shift_operator_count": len(lamb_shift_ops),
            "history_operator_count": len(history_ops),
        },
        "history_norms": {
            "dissipative_weights_norm": float(np.linalg.norm(dissipative_weights)),
            "lamb_shift_operator_norm_sum": float(np.sum([np.linalg.norm(op) for op in lamb_shift_ops])),
            "lamb_shift_operator_max_hermiticity_error": float(max(herm_err(op) for op in lamb_shift_ops)),
            "lamb_shift_operator_max_trace_abs": float(max(abs(np.trace(op)) for op in lamb_shift_ops)),
        },
        "per_lag": per_lag,
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_lamb_shift_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
