from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_intrinsic_substrate_dynamics_v1 import RouteFreeIntrinsicSubstrateParams
from weak_route_free_intrinsic_substrate_variational_v1 import variational_identity_grid


def main() -> None:
    params = RouteFreeIntrinsicSubstrateParams()
    out = {
        "variational_grid": variational_identity_grid(
            q_values=np.linspace(-0.5, 0.5, 7),
            p_values=np.linspace(-0.5, 0.5, 7),
            phi_values=np.linspace(-1.4, 1.4, 15),
            chi_values=np.linspace(-1.4, 1.4, 15),
            xi_values=np.linspace(0.5, 1.5, 5),
            params=params,
        )
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_intrinsic_substrate_variational_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
