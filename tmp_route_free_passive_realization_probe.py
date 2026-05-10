from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from weak_route_free_bridge_adapter_v1 import RouteFreeChannel, RouteFreeWeakBridgeAdapter
from weak_route_free_cp_dilation_v1 import contractive_history_system_from_kernel
from weak_route_free_nonautonomous_propagator_v1 import fixed_channel_edge_ops
from weak_route_free_runtime_hooks_v1 import RouteFreeRuntimePoint, route_free_bridge_state


def h_sm_sample() -> np.ndarray:
    return np.asarray(
        [
            [0.20, 0.03 + 0.02j, -0.01 + 0.015j],
            [0.03 - 0.02j, -0.06, 0.025 - 0.012j],
            [-0.01 - 0.015j, 0.025 + 0.012j, -0.14],
        ],
        dtype=np.complex128,
    )


def edge_mode_matrix(ops: tuple[np.ndarray, ...]) -> np.ndarray:
    import weak_route_free_kernel_v1 as rf

    if not ops:
        return np.zeros((rf.EDGE_DIM, 0), dtype=np.complex128)
    return np.column_stack([rf.edge_lift(op) for op in ops]).astype(np.complex128)


def hermitian_part(a: np.ndarray) -> np.ndarray:
    return 0.5 * (a + a.conj().T)


def min_block_toeplitz_eig(coeffs: list[np.ndarray]) -> float:
    n_lag = len(coeffs)
    n_mode = coeffs[0].shape[0]
    block = np.zeros((n_lag * n_mode, n_lag * n_mode), dtype=np.complex128)
    for r in range(n_lag):
        for c in range(n_lag):
            lag = abs(r - c)
            val = coeffs[lag]
            if r >= c:
                block[r * n_mode : (r + 1) * n_mode, c * n_mode : (c + 1) * n_mode] = val
            else:
                block[r * n_mode : (r + 1) * n_mode, c * n_mode : (c + 1) * n_mode] = val.conj().T
    return float(np.min(np.linalg.eigvalsh(hermitian_part(block))).real)


def channel_probe(channel: RouteFreeChannel) -> dict[str, object]:
    point = RouteFreeRuntimePoint(
        energy_gev=2.25,
        L_km=0.0,
        x=np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float),
        dx_dL=np.asarray([0.01, -0.02, 0.03, -0.04, 0.05], dtype=float),
        h_sm=h_sm_sample(),
    )
    adapter = RouteFreeWeakBridgeAdapter(channel=channel, mu_w=2.5e-3)
    state = route_free_bridge_state(adapter, point)
    contractive = contractive_history_system_from_kernel(state.kernel)
    fixed_ops = fixed_channel_edge_ops(channel)
    v = edge_mode_matrix(fixed_ops)
    input_modes = contractive.input_map @ v
    output_modes = v.conj().T @ contractive.output_map
    passive_target = input_modes.conj().T
    mismatch = output_modes - passive_target

    # Best left mixing S in output ~= S input^dagger. This is diagnostic only:
    # a nonzero residual means the current port variables are not passive-realized.
    best_s = output_modes @ np.linalg.pinv(passive_target)
    mixed = best_s @ passive_target
    mixed_residual = output_modes - mixed

    coeffs = []
    for lag in range(9):
        step = 0.25
        lo = float(lag) * step
        hi = float(lag + 1) * step
        from weak_route_free_cp_dilation_v1 import edge_memory_bin_from_system

        coeffs.append(v.conj().T @ edge_memory_bin_from_system(contractive, dL=step, lag_index=lag) @ v)
        _ = lo, hi

    return {
        "channel": channel.channel_type,
        "source_flavor": int(channel.source_flavor),
        "target_flavor": int(channel.target_flavor),
        "operator_count": len(fixed_ops),
        "port_shapes": {
            "input_modes": list(input_modes.shape),
            "output_modes": list(output_modes.shape),
        },
        "passive_adjoint_test": {
            "input_norm": float(np.linalg.norm(input_modes)),
            "output_norm": float(np.linalg.norm(output_modes)),
            "mismatch_norm": float(np.linalg.norm(mismatch)),
            "relative_mismatch": float(np.linalg.norm(mismatch) / max(np.linalg.norm(output_modes), 1.0e-30)),
        },
        "best_left_mixing": {
            "S_shape": list(best_s.shape),
            "S_norm": float(np.linalg.norm(best_s)),
            "S_contraction_defect": float(
                max(
                    np.max(np.linalg.eigvalsh(hermitian_part(best_s.conj().T @ best_s - np.eye(best_s.shape[1])))).real,
                    0.0,
                )
            ),
            "residual_norm": float(np.linalg.norm(mixed_residual)),
            "relative_residual": float(np.linalg.norm(mixed_residual) / max(np.linalg.norm(output_modes), 1.0e-30)),
        },
        "kernel_positive_definiteness": {
            "block_toeplitz_lag9_min_eig": min_block_toeplitz_eig(coeffs),
            "lag0_min_eig": float(np.min(np.linalg.eigvalsh(hermitian_part(coeffs[0]))).real),
        },
    }


def main() -> None:
    out = {
        "appearance": channel_probe(RouteFreeChannel(channel_type="appearance", source_flavor=1, target_flavor=0)),
        "disappearance": channel_probe(RouteFreeChannel(channel_type="disappearance", source_flavor=1, target_flavor=1)),
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_passive_realization_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
