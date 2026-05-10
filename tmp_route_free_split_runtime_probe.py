from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel
from weak_route_free_nonautonomous_propagator_v1 import pure_flavor_density
from weak_route_free_split_runtime_v1 import propagate_route_free_split_runtime


def substrate_rhs(_L: float, x: np.ndarray) -> np.ndarray:
    drive = np.asarray([0.006, -0.004, 0.003, -0.002, 0.001], dtype=float)
    restoring = np.asarray([0.02, 0.015, 0.01, 0.012, 0.008], dtype=float)
    center = np.asarray([0.04, -0.02, 0.2, -0.1, 0.95], dtype=float)
    return drive - restoring * (np.asarray(x, dtype=float) - center)


def h_sm_fn(L: float, _x: np.ndarray, _energy_gev: float) -> np.ndarray:
    base = np.asarray(
        [
            [0.20, 0.03 + 0.02j, -0.01 + 0.015j],
            [0.03 - 0.02j, -0.06, 0.025 - 0.012j],
            [-0.01 - 0.015j, 0.025 + 0.012j, -0.14],
        ],
        dtype=np.complex128,
    )
    shape = np.asarray(
        [
            [0.01, -0.004 + 0.003j, 0.002 - 0.001j],
            [-0.004 - 0.003j, -0.006, 0.003 + 0.002j],
            [0.002 + 0.001j, 0.003 - 0.002j, -0.004],
        ],
        dtype=np.complex128,
    )
    return base + np.sin(0.7 * float(L)) * shape


def channel_probe(channel: RouteFreeChannel) -> dict[str, object]:
    grid = np.linspace(0.0, 2.0, 17)
    x0 = np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)
    result = propagate_route_free_split_runtime(
        energy_gev=2.25,
        L_grid=grid,
        channel=channel,
        mu_w=2.5e-3,
        rho0=pure_flavor_density(int(channel.source_flavor)),
        x0=x0,
        substrate_rhs=substrate_rhs,
        h_sm_fn=h_sm_fn,
        diagnostic_lags=8,
    )
    final_rho = result.rho_history[-1]
    active = slice(1, None)
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "grid": {
            "point_count": int(result.L_grid.size),
            "L_start": float(result.L_grid[0]),
            "L_end": float(result.L_grid[-1]),
        },
        "density": {
            "final_trace_real": float(np.trace(final_rho).real),
            "final_trace_imag": float(np.trace(final_rho).imag),
            "max_trace_error": float(np.max(np.abs(result.trace_history - 1.0))),
            "max_hermiticity_error": float(np.max(result.hermiticity_errors)),
            "min_density_eig": float(np.min(result.min_density_eigs)),
            "final_diag": [float(v.real) for v in np.diag(final_rho)],
        },
        "substrate": {
            "x_start": [float(v) for v in result.x_history[0]],
            "x_end": [float(v) for v in result.x_history[-1]],
        },
        "route_free_split_terms": {
            "max_h_geo_norm": float(np.max(result.h_geo_norms)),
            "max_response_hamiltonian_norm": float(np.max(result.response_hamiltonian_norms)),
            "max_force_noise_coeff_norm": float(np.max(result.force_noise_coeff_norms)),
            "min_response_block_eig": float(np.min(result.response_block_min_eigs[active])),
            "min_force_noise_block_eig": float(np.min(result.force_noise_block_min_eigs[active])),
            "min_force_noise_lag0_eig": float(np.min(result.force_noise_lag0_min_eigs[active])),
        },
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_split_runtime_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
