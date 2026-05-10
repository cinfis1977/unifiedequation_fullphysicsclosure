from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from weak_route_free_active_theorem_path_v1 import (
    RouteFreeEnergyFrameChannel,
    propagate_intrinsic_route_free_energy_frame_runtime,
    pure_energy_frame_flavor_density,
    route_free_energy_frame_runtime_summary,
)
from weak_route_free_energy_frame_sample_path_v1 import h_sm_fn, sample_x0


def _frob_norm(a: np.ndarray) -> float:
    return float(np.linalg.norm(np.asarray(a, dtype=np.complex128), ord="fro"))


def _safe_bound(t_span: float, k_lip: float, h_mesh: float, m_norm: float) -> dict[str, float | str]:
    if t_span <= 0.0 or k_lip < 0.0 or h_mesh <= 0.0 or m_norm < 0.0:
        raise ValueError("invalid bound inputs")
    if k_lip == 0.0:
        return {"bound": 0.0, "log_bound": float("-inf"), "status": "finite"}
    log_prefactor = math.log(0.5 * t_span * k_lip * h_mesh)
    log_bound = log_prefactor + 2.0 * m_norm * t_span
    if log_bound > 700.0:
        return {"bound": float("inf"), "log_bound": float(log_bound), "status": "overflow"}
    return {"bound": float(math.exp(log_bound)), "log_bound": float(log_bound), "status": "finite"}


def frozen_bound_for_channel(channel: RouteFreeEnergyFrameChannel) -> dict[str, object]:
    grid = np.linspace(0.0, 2.0, 17)
    result = propagate_intrinsic_route_free_energy_frame_runtime(
        energy_gev=2.25,
        L_grid=grid,
        channel=channel,
        mu_w=2.5e-3,
        rho0=pure_energy_frame_flavor_density(int(channel.source_flavor)),
        x0=sample_x0(),
        h_sm_fn=h_sm_fn,
    )
    liouvillians = tuple(np.asarray(obj.liouvillian, dtype=np.complex128) for obj in result.propagation.objects)
    norms = np.asarray([_frob_norm(liouv) for liouv in liouvillians], dtype=np.float64)
    steps = np.diff(grid)
    lipschitz_samples = np.asarray(
        [
            _frob_norm(liouvillians[idx + 1] - liouvillians[idx]) / float(steps[idx])
            for idx in range(len(steps))
        ],
        dtype=np.float64,
    )
    t_span = float(grid[-1] - grid[0])
    h_mesh = float(np.max(steps))
    m_norm = float(np.max(norms))
    k_lip = float(np.max(lipschitz_samples))
    bound = _safe_bound(t_span, k_lip, h_mesh, m_norm)
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "norm": "Frobenius norm of the vectorized Liouvillian matrix",
        "point_count": int(grid.size),
        "step_count": int(grid.size - 1),
        "L_start": float(grid[0]),
        "L_end": float(grid[-1]),
        "T": t_span,
        "h": h_mesh,
        "M_estimate": m_norm,
        "K_estimate": k_lip,
        "liouvillian_dim": int(liouvillians[0].shape[0]),
        "liouvillian_norm_min": float(np.min(norms)),
        "liouvillian_norm_max": float(np.max(norms)),
        "lipschitz_sample_min": float(np.min(lipschitz_samples)),
        "lipschitz_sample_max": float(np.max(lipschitz_samples)),
        "global_error_bound": bound,
        "runtime_summary": route_free_energy_frame_runtime_summary(result),
    }


def main() -> None:
    out = {
        "theorem": "||Phi - Phi_h|| <= 0.5 * T * K * h * exp(2*M*T)",
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "canonical_substrate_law": "theta_prime = mu_w * (1 + q^2 + p^2 + (xi_ord - 1)^2) * sin(2 theta)",
        "norm_note": "M and K are finite-grid estimates in Frobenius matrix norm; they are diagnostics for the active sample path, not benchmark tuning constants.",
        "appearance": frozen_bound_for_channel(
            RouteFreeEnergyFrameChannel(channel_type="appearance", source_flavor=1, target_flavor=0)
        ),
        "disappearance": frozen_bound_for_channel(
            RouteFreeEnergyFrameChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)
        ),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_frozen_step_bound_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
