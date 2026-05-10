from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter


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
    x = np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)
    dx = np.asarray([0.01, -0.02, 0.03, -0.04, 0.05], dtype=float)
    app = RouteFreeWeakBridgeAdapter(
        channel=RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0),
        mu_w=2.5e-3,
    ).build_state(energy_gev=2.25, x=x, dx_dL=dx, h_sm=h_sm)
    dis = RouteFreeWeakBridgeAdapter(
        channel=RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1),
        mu_w=2.5e-3,
    ).build_state(energy_gev=2.25, x=x, dx_dL=dx, h_sm=h_sm)
    out = {
        "appearance": {
            "h_geo_norm": float(np.linalg.norm(app.h_geo)),
            "h_geo_hermiticity_error": herm_err(app.h_geo),
            "h_geo_trace_abs": float(abs(np.trace(app.h_geo))),
            "lindblad_count": len(app.lindblad_ops),
            "rate_min": float(min(app.lindblad_rates)) if app.lindblad_rates else 0.0,
            "op_norms": [float(np.linalg.norm(op)) for op in app.lindblad_ops],
        },
        "disappearance": {
            "h_geo_norm": float(np.linalg.norm(dis.h_geo)),
            "h_geo_hermiticity_error": herm_err(dis.h_geo),
            "h_geo_trace_abs": float(abs(np.trace(dis.h_geo))),
            "lindblad_count": len(dis.lindblad_ops),
            "rate_min": float(min(dis.lindblad_rates)) if dis.lindblad_rates else 0.0,
            "op_norms": [float(np.linalg.norm(op)) for op in dis.lindblad_ops],
        },
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_adapter_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
