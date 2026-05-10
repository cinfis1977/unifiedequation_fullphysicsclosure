from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np

from tmp_route_free_broad_validation_adapter import _load_json
from tmp_route_free_damping_matrix_modulus_probe import channel_points_and_objects
from tmp_route_free_t2k_validation_adapter import PMNSParams, _assert_gate_passed
from tmp_route_free_trace_norm_operator_modulus_probe import ROOT, _default_x0, _op_norm


def _nuclear_norm(a: np.ndarray) -> float:
    return float(np.linalg.norm(np.asarray(a, dtype=np.complex128), ord="nuc"))


def _entry_l1_norm(a: np.ndarray) -> float:
    return float(np.sum(np.abs(np.asarray(a, dtype=np.complex128))))


def _lowering_basis(aux_dim: int) -> tuple[np.ndarray, ...]:
    basis: list[np.ndarray] = []
    for idx in range(1, int(aux_dim)):
        op = np.zeros((int(aux_dim), int(aux_dim)), dtype=np.complex128)
        op[0, idx] = 1.0
        basis.append(op)
    return tuple(basis)


def _kossakowski_aux_dissipator_superoperator(damping: np.ndarray) -> np.ndarray:
    d = np.asarray(damping, dtype=np.complex128)
    q_dim = int(d.shape[0])
    aux_dim = q_dim + 1
    basis = _lowering_basis(aux_dim)
    eye = np.eye(aux_dim, dtype=np.complex128)
    out = np.zeros((aux_dim * aux_dim, aux_dim * aux_dim), dtype=np.complex128)
    for a, op_a in enumerate(basis):
        for b, op_b in enumerate(basis):
            coeff = d[a, b]
            if coeff == 0.0:
                continue
            bdag_a = op_b.conj().T @ op_a
            out = out + coeff * np.kron(op_b.conj(), op_a)
            out = out - 0.5 * coeff * np.kron(eye, bdag_a)
            out = out - 0.5 * coeff * np.kron(bdag_a.T, eye)
    return np.asarray(out, dtype=np.complex128)


def _pair_bounds(left_damping: np.ndarray, right_damping: np.ndarray) -> dict[str, float]:
    delta = np.asarray(right_damping - left_damping, dtype=np.complex128)
    q_dim = int(delta.shape[0])
    aux_delta = _kossakowski_aux_dissipator_superoperator(right_damping) - _kossakowski_aux_dissipator_superoperator(
        left_damping
    )
    op_norm = _op_norm(delta)
    nuclear = _nuclear_norm(delta)
    entry_l1 = _entry_l1_norm(delta)
    return {
        "damping_delta_op_norm": float(op_norm),
        "damping_delta_fro_norm": float(np.linalg.norm(delta, ord="fro")),
        "damping_delta_nuclear_norm": float(nuclear),
        "damping_delta_entry_l1_norm": float(entry_l1),
        "q_dim": float(q_dim),
        "trace_norm_bound_from_nuclear": float(2.0 * nuclear),
        "trace_norm_bound_from_rank_op": float(2.0 * q_dim * op_norm),
        "trace_norm_bound_from_entry_l1": float(2.0 * entry_l1),
        "aux_vectorized_dissipator_delta_spectral_norm": float(_op_norm(aux_delta)),
    }


def _step_bound(k: float, h: float) -> float:
    return float(0.5 * float(k) * float(h) * float(h))


def channel_kossakowski_audit(
    *,
    pack: dict[str, Any],
    pack_label: str,
    channel: dict[str, Any],
    base_params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> dict[str, Any]:
    grid, energy_points, _objects = channel_points_and_objects(
        pack=pack,
        channel=channel,
        base_params=base_params,
        points=int(points),
        mu_w=float(mu_w),
        x0=x0,
    )
    rows: list[dict[str, Any]] = []
    k_keys = (
        "trace_norm_bound_from_nuclear",
        "trace_norm_bound_from_rank_op",
        "trace_norm_bound_from_entry_l1",
        "aux_vectorized_dissipator_delta_spectral_norm",
    )
    max_k = {key: 0.0 for key in k_keys}
    global_bounds = {key: 0.0 for key in k_keys}
    ratios: list[float] = []
    for coarse_idx in range(int(points) - 1):
        left_idx = 2 * coarse_idx
        mid_idx = left_idx + 1
        right_idx = left_idx + 2
        h = float(grid[right_idx] - grid[left_idx])
        half_h = 0.5 * h
        lm = _pair_bounds(energy_points[left_idx].damping_matrix, energy_points[mid_idx].damping_matrix)
        mr = _pair_bounds(energy_points[mid_idx].damping_matrix, energy_points[right_idx].damping_matrix)
        step_k = {
            key: float(max(lm[key], mr[key]) / max(half_h, 1.0e-300))
            for key in k_keys
        }
        step_bounds = {key: _step_bound(value, h) for key, value in step_k.items()}
        for key, value in step_k.items():
            max_k[key] = float(max(max_k[key], value))
            global_bounds[key] = float(global_bounds[key] + step_bounds[key])
        ratios.extend(
            [
                lm["trace_norm_bound_from_nuclear"] / max(lm["aux_vectorized_dissipator_delta_spectral_norm"], 1.0e-300),
                mr["trace_norm_bound_from_nuclear"] / max(mr["aux_vectorized_dissipator_delta_spectral_norm"], 1.0e-300),
            ]
        )
        rows.append(
            {
                "step_index": int(coarse_idx),
                "L_left": float(grid[left_idx]),
                "L_mid": float(grid[mid_idx]),
                "L_right": float(grid[right_idx]),
                "h": h,
                "left_mid": lm,
                "mid_right": mr,
                "sampled_K": step_k,
                "local_cp_contractive_bounds": step_bounds,
            }
        )
    return {
        "pack_label": pack_label,
        "channel_name": str(channel["name"]),
        "channel_type": str(channel["type"]),
        "is_antinu": bool(channel.get("is_antinu", False)),
        "runtime_points": int(points),
        "midpoint_sample_points": int(grid.size),
        "mesh_h_max": float(max(row["h"] for row in rows)),
        "max_sampled_K": max_k,
        "global_cp_contractive_bounds": global_bounds,
        "max_nuclear_bound_over_aux_spectral_delta": float(max(ratios)),
        "step_rows": rows,
    }


def evaluate_pack(
    *,
    pack_path: Path,
    pack_label: str,
    base_params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> dict[str, Any]:
    pack = _load_json(pack_path)
    channels = {
        str(channel["name"]): channel_kossakowski_audit(
            pack=pack,
            pack_label=pack_label,
            channel=channel,
            base_params=base_params,
            points=int(points),
            mu_w=float(mu_w),
            x0=x0,
        )
        for channel in pack.get("channels", [])
    }
    return {
        "pack_label": pack_label,
        "pack_path": str(pack_path.relative_to(ROOT)),
        "meta": pack.get("meta", {}),
        "channel_count": int(len(channels)),
        "channels": channels,
    }


def _summary(channels: list[dict[str, Any]]) -> dict[str, Any]:
    keys = (
        "trace_norm_bound_from_nuclear",
        "trace_norm_bound_from_rank_op",
        "trace_norm_bound_from_entry_l1",
        "aux_vectorized_dissipator_delta_spectral_norm",
    )
    return {
        "channel_count": int(len(channels)),
        "max_sampled_K": {
            key: float(max(channel["max_sampled_K"][key] for channel in channels))
            for key in keys
        },
        "max_global_cp_contractive_bounds": {
            key: float(max(channel["global_cp_contractive_bounds"][key] for channel in channels))
            for key in keys
        },
        "max_nuclear_bound_over_aux_spectral_delta": float(
            max(channel["max_nuclear_bound_over_aux_spectral_delta"] for channel in channels)
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Diagnostic Kossakowski/damping-matrix dissipator bound probe."
    )
    parser.add_argument("--nova_pack", default="nova_channels_official_merged_v1.json")
    parser.add_argument("--minos_pack", default="minos_channels_hybrid_v1.json")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--points", type=int, default=33)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_kossakowski_dissipator_bound_33_py314_fastpc.json",
    )
    args = parser.parse_args()

    gate = _assert_gate_passed()
    base_params = PMNSParams()
    x0 = _default_x0()
    packs = {
        "NOvA": evaluate_pack(
            pack_path=(ROOT / args.nova_pack).resolve(),
            pack_label="NOvA",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
        "MINOS": evaluate_pack(
            pack_path=(ROOT / args.minos_pack).resolve(),
            pack_label="MINOS",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
        "T2K": evaluate_pack(
            pack_path=(ROOT / args.t2k_pack).resolve(),
            pack_label="T2K",
            base_params=base_params,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        ),
    }
    channels = [channel for pack in packs.values() for channel in pack["channels"].values()]
    out = {
        "current_label": "route-free Kossakowski dissipator bound probe, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "diagnostic_only": True,
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "active_path_change": "none",
        "theorem_form": {
            "fixed_lowering_basis": "A_a = |0><a| on the auxiliary excited sector",
            "dissipator": "D_C(rho)=sum_ab C_ab(A_a rho A_b^dag - 0.5{A_b^dag A_a,rho})",
            "nuclear_bound": "||D_C-D_D||_{1->1} <= 2 ||C-D||_*",
            "rank_op_bound": "||D_C-D_D||_{1->1} <= 2 q ||C-D||_op",
            "entry_l1_bound": "||D_C-D_D||_{1->1} <= 2 sum_ab |C_ab-D_ab|",
            "limitation": "K_i is midpoint-sampled; interval enclosure is still required for closure.",
        },
        "settings": {
            "points": int(args.points),
            "midpoint_sample_points_per_channel": int(2 * (int(args.points) - 1) + 1),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
        },
        "summary": _summary(channels),
        "packs": packs,
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps(out["summary"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
