from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_exact_history_kernel_v1 import edge_memory_bin, edge_mode_matrix
from weak_route_free_nonautonomous_propagator_v1 import fixed_channel_edge_ops, rk4_step_vector
from weak_route_free_runtime_hooks_v1 import RouteFreeRuntimePoint, route_free_bridge_state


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


def hermitian_part(a: np.ndarray) -> np.ndarray:
    return 0.5 * (a + a.conj().T)


def min_eig(a: np.ndarray) -> float:
    return float(np.min(np.linalg.eigvalsh(hermitian_part(a))).real)


def channel_probe(channel: RouteFreeChannel) -> dict[str, object]:
    energy = 2.25
    mu_w = 2.5e-3
    grid = np.linspace(0.0, 2.0, 17)
    x = np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)
    adapter = RouteFreeWeakBridgeAdapter(channel=channel, mu_w=mu_w)
    fixed_ops = fixed_channel_edge_ops(channel)
    fixed_v = edge_mode_matrix(fixed_ops)
    worst = {
        "L": 0.0,
        "lag": 0,
        "min_eig": 0.0,
        "matrix_norm": 0.0,
    }
    records = []
    for idx in range(grid.size - 1):
        L = float(grid[idx])
        dL = float(grid[idx + 1] - grid[idx])
        dx = substrate_rhs(L, x)
        h_sm = h_sm_fn(L, x, energy)
        state = route_free_bridge_state(
            adapter,
            RouteFreeRuntimePoint(energy_gev=energy, L_km=L, x=x, dx_dL=dx, h_sm=h_sm),
        )
        lag_records = []
        for lag in range(9):
            coeff = fixed_v.conj().T @ edge_memory_bin(state.kernel, dL=dL, lag_index=lag) @ fixed_v
            h_coeff = hermitian_part(coeff)
            eig = min_eig(h_coeff)
            rec = {
                "lag": lag,
                "min_eig": eig,
                "matrix_norm": float(np.linalg.norm(h_coeff)),
            }
            lag_records.append(rec)
            if eig < float(worst["min_eig"]):
                worst = {
                    "L": L,
                    "lag": lag,
                    "min_eig": eig,
                    "matrix_norm": float(np.linalg.norm(h_coeff)),
                }
        records.append(
            {
                "idx": idx,
                "L": L,
                "dL": dL,
                "lag_min_eigs": [float(item["min_eig"]) for item in lag_records],
            }
        )
        x = rk4_step_vector(substrate_rhs, L, x, dL)
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "operator_count": len(fixed_ops),
        "worst_fixed_basis_kossakowski": worst,
        "first_record": records[0],
        "last_record": records[-1],
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_fixed_basis_kossakowski_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
