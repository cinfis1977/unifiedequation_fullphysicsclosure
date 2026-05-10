from __future__ import annotations

import argparse
import json
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

import weak_route_free_kernel_core_v1 as rf
from tmp_route_free_broad_validation_adapter import (
    _channel_electron_fraction,
    _channel_matter_density,
    _load_json,
    _pack_baseline,
)
from tmp_route_free_combined_kossakowski_step_bound_probe import _pair_component_bounds
from tmp_route_free_t2k_validation_adapter import PMNSParams, _assert_gate_passed, pmns_hamiltonian_per_km, representative_energy
from tmp_route_free_trace_norm_operator_modulus_probe import ROOT, _default_x0, _op_norm
from weak_route_free_active_theorem_path_v1 import (
    RouteFreeEnergyFrameChannel,
    RouteFreeIntrinsicSubstrateParams,
    fixed_energy_frame_edge_ops,
    intrinsic_substrate_rhs,
)
from weak_route_free_energy_frame_cp_v1 import RouteFreeEnergyFramePoint, energy_frame_points
from weak_route_free_energy_frame_enlarged_cp_dynamics_v1 import energy_frame_enlarged_cp_object
from weak_route_free_energy_frame_runtime_v1 import build_energy_frame_runtime_inputs
from weak_route_free_exact_history_kernel_v1 import edge_mode_matrix, q_sector_history_system
from weak_route_free_physical_q_covariance_v1 import q_energy_covariance, q_energy_matrix


COMPONENTS: tuple[str, ...] = (
    "system_hamiltonian",
    "auxiliary_hamiltonian",
    "interaction_hamiltonian",
    "kossakowski_dissipator_nuclear",
    "total",
)


def _c128(a: object) -> np.ndarray:
    return np.asarray(a, dtype=np.complex128)


def _hermitize(a: np.ndarray) -> np.ndarray:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def _channel_params(pack: dict[str, Any], channel: dict[str, Any], base_params: PMNSParams) -> PMNSParams:
    return replace(
        base_params,
        matter_density=_channel_matter_density(pack, channel, base_params.matter_density),
        electron_fraction=_channel_electron_fraction(pack, channel, base_params.electron_fraction),
    )


def analytic_energy_sqrt_inverse_derivative(
    x: np.ndarray,
    dx_dL: np.ndarray,
    *,
    mu_w: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    x_arr = np.asarray(x, dtype=float).reshape(-1)
    dx = np.asarray(dx_dL, dtype=float).reshape(-1)
    phi = float(x_arr[2])
    chi = float(x_arr[3])
    dphi = float(dx[2])
    dchi = float(dx[3])
    mu = float(mu_w)
    e_diag = np.asarray(
        [
            2.0 * mu,
            2.0 * mu,
            mu * (1.0 + np.cos(phi) ** 2),
            mu * (1.0 + np.cos(chi) ** 2),
            2.0 * mu,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
        ],
        dtype=float,
    )
    de_diag = np.zeros_like(e_diag)
    de_diag[2] = -mu * np.sin(2.0 * phi) * dphi
    de_diag[3] = -mu * np.sin(2.0 * chi) * dchi
    sqrt_diag = np.sqrt(e_diag)
    inv_sqrt_diag = 1.0 / sqrt_diag
    deriv_diag = 0.5 * de_diag / sqrt_diag
    return (
        np.diag(sqrt_diag).astype(np.complex128),
        np.diag(inv_sqrt_diag).astype(np.complex128),
        np.diag(deriv_diag).astype(np.complex128),
    )


def analytic_energy_frame_points(
    states: tuple[Any, ...],
    ops: tuple[np.ndarray, ...],
    *,
    L_grid: np.ndarray,
    x_history: np.ndarray,
    dx_history: np.ndarray,
    mu_w: float,
) -> tuple[RouteFreeEnergyFramePoint, ...]:
    grid = np.asarray(L_grid, dtype=float).reshape(-1)
    v = edge_mode_matrix(tuple(_c128(op) for op in ops))
    points: list[RouteFreeEnergyFramePoint] = []
    for idx, (state, L) in enumerate(zip(states, grid)):
        original = q_sector_history_system(state.kernel)
        energy = q_energy_matrix(state)
        sqrt_e, inv_sqrt_e, sqrt_deriv = analytic_energy_sqrt_inverse_derivative(
            np.asarray(x_history[idx], dtype=float),
            np.asarray(dx_history[idx], dtype=float),
            mu_w=float(mu_w),
        )
        sqrt_consistency = float(np.linalg.norm(sqrt_e @ sqrt_e - energy))
        if sqrt_consistency > 1.0e-10:
            raise RuntimeError(f"analytic sqrt energy mismatch at idx={idx}: {sqrt_consistency}")
        original_output = _c128(v.conj().T @ original.output_map)
        original_covariance = _c128(q_energy_covariance(state))
        bare = _c128(sqrt_e @ original.generator @ inv_sqrt_e)
        energy_output = _c128(v.conj().T @ original.output_map @ inv_sqrt_e)
        gauge = _c128(sqrt_deriv @ inv_sqrt_e)
        full = _c128(bare + gauge)
        h_aux = _hermitize(0.5j * (full - full.conj().T))
        damping = _hermitize(-(full + full.conj().T))
        damping_eigs = np.linalg.eigvalsh(damping).real
        spectral = np.linalg.eigvals(full)
        points.append(
            RouteFreeEnergyFramePoint(
                L=float(L),
                original_generator=_c128(original.generator),
                original_output_modes=original_output,
                original_covariance=original_covariance,
                energy_metric=_c128(energy),
                sqrt_energy=_c128(sqrt_e),
                inv_sqrt_energy=_c128(inv_sqrt_e),
                bare_energy_generator=bare,
                energy_gauge=gauge,
                full_energy_generator=full,
                energy_output_modes=energy_output,
                h_aux=_c128(h_aux),
                damping_matrix=_c128(damping),
                damping_min_eig=float(np.min(damping_eigs)),
                damping_max_eig=float(np.max(damping_eigs)),
                spectral_abscissa=float(np.max(spectral.real)),
                collapse_count=0,
                collapse_reconstruction_error=float("nan"),
            )
        )
    return tuple(points)


def _component_bound_summary(points: tuple[RouteFreeEnergyFramePoint, ...], objects: tuple[Any, ...]) -> dict[str, float]:
    out = {key: 0.0 for key in COMPONENTS}
    for left_point, right_point, left_obj, right_obj in zip(points[:-1], points[1:], objects[:-1], objects[1:]):
        h = float(right_point.L - left_point.L)
        if h <= 0.0:
            raise ValueError("points must be increasing")
        pair = _pair_component_bounds(left_point, right_point, left_obj, right_obj)
        for key in COMPONENTS:
            out[key] += 0.5 * float(pair[key]) * h
    return {key: float(value) for key, value in out.items()}


def _channel_analysis(
    *,
    pack: dict[str, Any],
    pack_label: str,
    channel: dict[str, Any],
    base_params: PMNSParams,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> dict[str, Any]:
    channel_type = str(channel["type"])
    baseline_km = float(channel.get("baseline_km", _pack_baseline(pack, 295.0)))
    is_antinu = bool(channel.get("is_antinu", False))
    params = _channel_params(pack, channel, base_params)
    energy = representative_energy(channel)
    rf_channel = RouteFreeEnergyFrameChannel(
        channel_type=channel_type,
        source_flavor=1,
        target_flavor=0 if channel_type == "appearance" else 1,
    )

    def h_sm_fn(_L: float, _x: np.ndarray, e_gev: float) -> np.ndarray:
        return pmns_hamiltonian_per_km(float(e_gev), params, is_antinu=is_antinu)

    substrate_params = RouteFreeIntrinsicSubstrateParams()

    def substrate_rhs(L: float, x: np.ndarray) -> np.ndarray:
        return intrinsic_substrate_rhs(float(L), x, substrate_params)

    grid = np.linspace(0.0, baseline_km, int(points), dtype=float)
    x_hist, states, h_systems = build_energy_frame_runtime_inputs(
        energy_gev=float(energy),
        L_grid=grid,
        channel=rf_channel,
        mu_w=float(mu_w),
        x0=x0,
        substrate_rhs=substrate_rhs,
        h_sm_fn=h_sm_fn,
    )
    dx_hist = np.asarray([substrate_rhs(float(L), x) for L, x in zip(grid, x_hist)], dtype=float)
    ops = fixed_energy_frame_edge_ops(rf_channel)
    finite_points = energy_frame_points(states, ops, L_grid=grid)
    analytic_points = analytic_energy_frame_points(
        states,
        ops,
        L_grid=grid,
        x_history=x_hist,
        dx_history=dx_hist,
        mu_w=float(mu_w),
    )
    finite_objects = tuple(
        energy_frame_enlarged_cp_object(point, ops, h_system=h_system)
        for point, h_system in zip(finite_points, h_systems)
    )
    analytic_objects = tuple(
        energy_frame_enlarged_cp_object(point, ops, h_system=h_system)
        for point, h_system in zip(analytic_points, h_systems)
    )
    gauge_deltas = np.asarray(
        [
            np.linalg.norm(a.energy_gauge - f.energy_gauge, ord=2)
            for f, a in zip(finite_points, analytic_points)
        ],
        dtype=float,
    )
    damping_deltas = np.asarray(
        [
            np.linalg.norm(a.damping_matrix - f.damping_matrix, ord="nuc")
            for f, a in zip(finite_points, analytic_points)
        ],
        dtype=float,
    )
    finite_bounds = _component_bound_summary(finite_points, finite_objects)
    analytic_bounds = _component_bound_summary(analytic_points, analytic_objects)
    return {
        "pack_label": pack_label,
        "channel_name": str(channel["name"]),
        "channel_type": channel_type,
        "is_antinu": is_antinu,
        "baseline_km": baseline_km,
        "energy_gev": float(energy),
        "points": int(points),
        "max_energy_gauge_op_delta_finite_vs_analytic": float(np.max(gauge_deltas)),
        "max_damping_nuclear_delta_finite_vs_analytic": float(np.max(damping_deltas)),
        "finite_min_damping_eig": float(min(point.damping_min_eig for point in finite_points)),
        "analytic_min_damping_eig": float(min(point.damping_min_eig for point in analytic_points)),
        "finite_global_bound_by_component": finite_bounds,
        "analytic_global_bound_by_component": analytic_bounds,
        "analytic_over_finite_total_bound_ratio": float(
            analytic_bounds["total"] / max(finite_bounds["total"], 1.0e-300)
        ),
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
        str(channel["name"]): _channel_analysis(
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
        "channel_count": int(len(channels)),
        "channels": channels,
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Diagnostic analytic energy-frame connection probe."
    )
    parser.add_argument("--nova_pack", default="nova_channels_official_merged_v1.json")
    parser.add_argument("--minos_pack", default="minos_channels_hybrid_v1.json")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--points", type=int, default=129)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_analytic_energy_connection_129_py314_fastpc.json",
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
        "current_label": "route-free analytic energy-frame connection probe, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "diagnostic_only": True,
        "active_path_change": "none",
        "theorem_note": "The Q energy metric is diagonal in the active model, so d(E_Q^{1/2})/dL can be computed analytically from phi_lock and chi_eb instead of finite-differenced on the runtime grid.",
        "settings": {
            "points": int(args.points),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
        },
        "summary": {
            "channel_count": int(len(channels)),
            "max_energy_gauge_op_delta_finite_vs_analytic": float(
                max(channel["max_energy_gauge_op_delta_finite_vs_analytic"] for channel in channels)
            ),
            "max_damping_nuclear_delta_finite_vs_analytic": float(
                max(channel["max_damping_nuclear_delta_finite_vs_analytic"] for channel in channels)
            ),
            "min_analytic_damping_eig": float(min(channel["analytic_min_damping_eig"] for channel in channels)),
            "max_analytic_over_finite_total_bound_ratio": float(
                max(channel["analytic_over_finite_total_bound_ratio"] for channel in channels)
            ),
            "max_analytic_total_bound": float(
                max(channel["analytic_global_bound_by_component"]["total"] for channel in channels)
            ),
            "max_finite_total_bound": float(
                max(channel["finite_global_bound_by_component"]["total"] for channel in channels)
            ),
        },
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
