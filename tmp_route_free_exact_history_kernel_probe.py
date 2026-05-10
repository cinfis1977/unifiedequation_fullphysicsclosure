from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_exact_history_kernel_v1 import (
    q_sector_history_system,
    route_free_exact_history_lag_budget,
)
from weak_route_free_runtime_hooks_v1 import (
    RouteFreeRuntimePoint,
    route_free_bridge_state,
    route_free_q_sector_raw_operator_exact_history,
)


def herm_err(a: np.ndarray) -> float:
    return float(np.linalg.norm(a - a.conj().T))


def min_eig_herm_stack(weights: np.ndarray) -> float:
    if weights.size == 0 or weights.shape[0] == 0:
        return 0.0
    vals = []
    for lag in range(weights.shape[0]):
        vals.append(float(np.min(np.linalg.eigvalsh(0.5 * (weights[lag] + weights[lag].conj().T))).real))
    return float(min(vals))


def lag_norms(weights: np.ndarray) -> list[float]:
    return [float(np.linalg.norm(weights[lag], ord=2)) for lag in range(weights.shape[0])]


def tail_summary(weights: np.ndarray) -> dict[str, object]:
    norms = lag_norms(weights)
    if not norms:
        return {
            "lag_count": 0,
            "first": 0.0,
            "peak": 0.0,
            "peak_lag": 0,
            "last": 0.0,
            "sum": 0.0,
        }
    peak_lag = int(np.argmax(norms))
    return {
        "lag_count": len(norms),
        "first": float(norms[0]),
        "peak": float(norms[peak_lag]),
        "peak_lag": peak_lag,
        "last": float(norms[-1]),
        "sum": float(np.sum(norms)),
    }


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
    system = q_sector_history_system(state.kernel)
    gamma, weights, ops = route_free_q_sector_raw_operator_exact_history(adapter, point, dL=0.25, max_lags=8)
    _gamma_long, weights_long, _ops_long = route_free_q_sector_raw_operator_exact_history(adapter, point, dL=0.25, max_lags=256)
    generator_eigs = np.linalg.eigvals(system.generator)
    norms = lag_norms(weights)
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "state": {
            "transport_norm": float(np.linalg.norm(state.transport)),
            "covariance_norm": float(np.linalg.norm(state.covariance)),
            "h_geo_norm": float(np.linalg.norm(state.h_geo)),
            "lindblad_count": len(state.lindblad_ops),
        },
        "q_sector_system": {
            "generator_shape": list(system.generator.shape),
            "input_shape": list(system.input_map.shape),
            "output_shape": list(system.output_map.shape),
            "generator_spectral_abscissa": float(np.max(generator_eigs.real)),
        },
        "history": {
            "gamma_shape": list(gamma.shape),
            "weights_shape": list(weights.shape),
            "op_count": len(ops),
            "gamma_norm": float(np.linalg.norm(gamma)),
            "weights_norm": float(np.linalg.norm(weights)),
            "max_weight_hermiticity_error": float(max(herm_err(weights[i]) for i in range(weights.shape[0]))),
            "min_lag_eigenvalue": min_eig_herm_stack(weights),
            "lag_norms": norms,
            "lag_budget_min2_max8_tail1e_10": route_free_exact_history_lag_budget(
                weights,
                min_lags=2,
                max_lags=8,
                tail_tol=1.0e-10,
            ),
            "lag_budget_min32_max256_tail1e_10": route_free_exact_history_lag_budget(
                weights_long,
                min_lags=32,
                max_lags=256,
                tail_tol=1.0e-10,
            ),
            "long_tail_summary": tail_summary(weights_long),
            "op_norms": [float(np.linalg.norm(op)) for op in ops],
        },
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_exact_history_kernel_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
