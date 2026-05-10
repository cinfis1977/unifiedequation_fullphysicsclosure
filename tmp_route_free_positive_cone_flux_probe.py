from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_nonautonomous_propagator_v1 import fixed_channel_edge_ops, pure_flavor_density, rk4_step_vector
from weak_route_free_runtime_hooks_v1 import RouteFreeRuntimePoint, route_free_bridge_state
from weak_route_free_split_augmented_memory_v1 import (
    rk4_step_split_augmented_density_memory,
    route_free_split_augmented_density_rhs,
    route_free_split_augmented_memory_with_ops,
    route_free_split_augmented_tails,
)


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


def hermitize(a: np.ndarray) -> np.ndarray:
    return 0.5 * (a + a.conj().T)


def min_eigen_flux(rho: np.ndarray, drho: np.ndarray) -> dict[str, float]:
    vals, vecs = np.linalg.eigh(hermitize(rho))
    idx = int(np.argmin(vals.real))
    v = vecs[:, idx]
    flux = np.vdot(v, drho @ v)
    return {
        "min_eigenvalue": float(vals[idx].real),
        "min_eigenvector_flux_real": float(flux.real),
        "min_eigenvector_flux_imag": float(flux.imag),
    }


def initial_boundary_flux(rho: np.ndarray, drho: np.ndarray, *, tol: float = 1.0e-10) -> dict[str, object]:
    vals, vecs = np.linalg.eigh(hermitize(rho))
    fluxes = []
    for idx, val in enumerate(vals.real):
        if float(val) <= tol:
            v = vecs[:, idx]
            flux = np.vdot(v, drho @ v)
            fluxes.append(
                {
                    "eigenvalue": float(val),
                    "flux_real": float(flux.real),
                    "flux_imag": float(flux.imag),
                }
            )
    return {
        "null_count": len(fluxes),
        "min_null_flux_real": float(min((entry["flux_real"] for entry in fluxes), default=0.0)),
        "fluxes": fluxes,
    }


def channel_probe(channel: RouteFreeChannel) -> dict[str, object]:
    energy = 2.25
    mu_w = 2.5e-3
    grid = np.linspace(0.0, 2.0, 65)
    x = np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)
    rho = pure_flavor_density(int(channel.source_flavor))
    adapter = RouteFreeWeakBridgeAdapter(channel=channel, mu_w=mu_w)
    edge_ops = fixed_channel_edge_ops(channel)
    memory = None
    records = []
    initial_flux = None
    for idx in range(grid.size - 1):
        L = float(grid[idx])
        dL = float(grid[idx + 1] - grid[idx])
        dx = substrate_rhs(L, x)
        h_sm = h_sm_fn(L, x, energy)
        point = RouteFreeRuntimePoint(energy_gev=energy, L_km=L, x=x, dx_dL=dx, h_sm=h_sm)
        state = route_free_bridge_state(adapter, point)
        memory = route_free_split_augmented_memory_with_ops(state, edge_ops, previous=memory)
        h_total = h_sm + state.h_geo
        drho = route_free_split_augmented_density_rhs(rho, h_total, memory)
        dissipative, lamb, total = route_free_split_augmented_tails(memory)
        if idx == 0:
            initial_flux = initial_boundary_flux(rho, drho)
        flux = min_eigen_flux(rho, drho)
        records.append(
            {
                "idx": int(idx),
                "L": L,
                **flux,
                "tail_norm": float(np.linalg.norm(total)),
                "dissipative_tail_norm": float(np.linalg.norm(dissipative)),
                "lamb_tail_norm": float(np.linalg.norm(lamb)),
            }
        )
        rho, memory = rk4_step_split_augmented_density_memory(rho, h_total, memory, dL=dL)
        x = rk4_step_vector(substrate_rhs, L, x, dL)
    min_flux = min(records, key=lambda item: float(item["min_eigenvector_flux_real"]))
    min_eig = min(records, key=lambda item: float(item["min_eigenvalue"]))
    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "initial_boundary_flux": initial_flux,
        "worst_min_eigenvector_flux": min_flux,
        "worst_min_eigenvalue_record": min_eig,
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_positive_cone_flux_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
