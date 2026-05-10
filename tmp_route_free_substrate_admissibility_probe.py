from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_substrate_admissibility_v1 import (
    WeakLegacyLockCoefficients,
    legacy_admissibility_grid,
    legacy_admissibility_summary,
)


def main() -> None:
    coeffs = WeakLegacyLockCoefficients()
    local_points = legacy_admissibility_grid(
        q_values=np.linspace(-0.2, 0.2, 9),
        p_values=np.linspace(-0.2, 0.2, 9),
        phi_values=np.linspace(-0.8, 0.8, 17),
        chi_values=np.linspace(-0.8, 0.8, 17),
        coeffs=coeffs,
    )
    positive_lock_points = legacy_admissibility_grid(
        q_values=np.linspace(0.0, 0.2, 5),
        p_values=np.linspace(0.0, 0.2, 5),
        phi_values=np.linspace(0.0, 0.8, 9),
        chi_values=np.linspace(0.0, 0.8, 9),
        coeffs=coeffs,
    )
    out = {
        "coefficients": coeffs.__dict__,
        "legacy_rhs_equations": {
            "dphi_dL": "omega_lock + c_q*q + c_p*p",
            "dchi_dL": "delta_k_eb + c_phi*sin(phi_lock) + c_chi*q",
        },
        "unrestricted_local_domain": legacy_admissibility_summary(local_points),
        "positive_lock_domain": legacy_admissibility_summary(positive_lock_points),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_substrate_admissibility_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
