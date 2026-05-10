from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_runtime_hooks_v1 import (
    RouteFreeRuntimePoint,
    route_free_fixed_flavor_connection,
    route_free_h_geo,
    route_free_instantaneous_raw_operator_history,
)


def herm_err(a: np.ndarray) -> float:
    return float(np.linalg.norm(a - a.conj().T))


def main() -> None:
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
    adapter = RouteFreeWeakBridgeAdapter(
        channel=RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0),
        mu_w=2.5e-3,
    )
    h_geo = route_free_h_geo(adapter, point)
    gamma, weights, ops = route_free_instantaneous_raw_operator_history(adapter, point, max_lags=8)
    conn = route_free_fixed_flavor_connection()
    out = {
        "h_geo": {
            "shape": list(h_geo.shape),
            "hermiticity_error": herm_err(h_geo),
            "trace_abs": float(abs(np.trace(h_geo))),
            "norm": float(np.linalg.norm(h_geo)),
        },
        "memory": {
            "gamma_shape": list(gamma.shape),
            "weights_shape": list(weights.shape),
            "op_count": len(ops),
            "gamma_hermiticity_error": herm_err(gamma),
            "weights_norm": float(np.linalg.norm(weights)),
            "op_norms": [float(np.linalg.norm(op)) for op in ops],
        },
        "connection": {
            "shape": list(conn.shape),
            "norm": float(np.linalg.norm(conn)),
        },
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_runtime_hooks_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
