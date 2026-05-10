from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from weak_route_free_active_theorem_path_v1 import (
    RouteFreeEnergyFrameChannel,
    propagate_intrinsic_route_free_energy_frame_runtime,
    pure_energy_frame_flavor_density,
    route_free_energy_frame_runtime_summary,
)


ROOT = Path(__file__).resolve().parent
OUT_DIR = ROOT / "out" / "weak_batch17_eval_20260401"


@dataclass(frozen=True)
class PMNSParams:
    theta12_deg: float = 33.44
    theta13_deg: float = 8.57
    theta23_deg: float = 47.8695852386334
    delta_cp_rad: float = -1.5
    dm21: float = 7.53e-5
    dm31: float = 2.50e-3
    matter_density: float = 2.6
    electron_fraction: float = 0.5


def _load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _assert_gate_passed() -> dict[str, Any]:
    gate_path = OUT_DIR / "route_free_closure_gate_probe.json"
    if not gate_path.exists():
        raise RuntimeError("closure gate artifact missing; run tmp_route_free_closure_gate_probe.py first")
    gate = _load_json(gate_path)
    if not bool(gate.get("gate_pass", False)):
        raise RuntimeError(f"closure gate did not pass: {gate.get('failures')}")
    if bool(gate.get("benchmark_ran", True)):
        raise RuntimeError("closure gate indicates benchmark_ran=true; refusing validation adapter")
    return gate


def _pmns_matrix(theta12: float, theta13: float, theta23: float, delta: float) -> np.ndarray:
    c12, s12 = math.cos(theta12), math.sin(theta12)
    c13, s13 = math.cos(theta13), math.sin(theta13)
    c23, s23 = math.cos(theta23), math.sin(theta23)
    e_minus = complex(math.cos(-delta), math.sin(-delta))
    e_plus = complex(math.cos(delta), math.sin(delta))
    return np.asarray(
        [
            [c12 * c13, s12 * c13, s13 * e_minus],
            [-s12 * c23 - c12 * s23 * s13 * e_plus, c12 * c23 - s12 * s23 * s13 * e_plus, s23 * c13],
            [s12 * s23 - c12 * c23 * s13 * e_plus, -c12 * s23 - s12 * c23 * s13 * e_plus, c23 * c13],
        ],
        dtype=np.complex128,
    )


def pmns_hamiltonian_per_km(energy_gev: float, params: PMNSParams, *, is_antinu: bool) -> np.ndarray:
    theta12 = math.radians(params.theta12_deg)
    theta13 = math.radians(params.theta13_deg)
    theta23 = math.radians(params.theta23_deg)
    u = _pmns_matrix(theta12, theta13, theta23, params.delta_cp_rad)
    if is_antinu:
        u = np.conjugate(u)
    masses = np.diag([0.0, params.dm21, params.dm31]).astype(np.complex128)
    h_mass = u @ masses @ u.conj().T
    # Matter potential as an equivalent mass-squared term.  The Ye factor is
    # explicit so antineutrino sign reversal is transparent.
    a_matter = 7.56e-5 * params.matter_density * params.electron_fraction * float(energy_gev)
    if is_antinu:
        a_matter = -a_matter
    h_mass = h_mass + np.diag([a_matter, 0.0, 0.0]).astype(np.complex128)
    h = (1.267 / max(float(energy_gev), 1.0e-12)) * h_mass
    h = 0.5 * (h + h.conj().T)
    return h - np.trace(h) / 3.0 * np.eye(3, dtype=np.complex128)


def sm_probability(energy_gev: float, baseline_km: float, params: PMNSParams, *, channel_type: str, is_antinu: bool) -> float:
    h = pmns_hamiltonian_per_km(float(energy_gev), params, is_antinu=bool(is_antinu))
    vals, vecs = np.linalg.eigh(h)
    u_prop = vecs @ np.diag(np.exp(-1j * vals * float(baseline_km))) @ vecs.conj().T
    source = 1
    target = 0 if channel_type == "appearance" else 1
    amp = u_prop[target, source]
    return float(np.clip(abs(amp) ** 2, 0.0, 1.0))


def route_free_probability(
    energy_gev: float,
    baseline_km: float,
    params: PMNSParams,
    *,
    channel_type: str,
    is_antinu: bool,
    points: int,
    mu_w: float,
    x0: np.ndarray,
) -> tuple[float, dict[str, Any]]:
    channel = RouteFreeEnergyFrameChannel(
        channel_type=str(channel_type),
        source_flavor=1,
        target_flavor=0 if channel_type == "appearance" else 1,
    )

    def h_sm_fn(_L: float, _x: np.ndarray, e_gev: float) -> np.ndarray:
        return pmns_hamiltonian_per_km(float(e_gev), params, is_antinu=bool(is_antinu))

    grid = np.linspace(0.0, float(baseline_km), int(points), dtype=float)
    result = propagate_intrinsic_route_free_energy_frame_runtime(
        energy_gev=float(energy_gev),
        L_grid=grid,
        channel=channel,
        mu_w=float(mu_w),
        rho0=pure_energy_frame_flavor_density(1),
        x0=np.asarray(x0, dtype=float),
        h_sm_fn=h_sm_fn,
    )
    return float(result.target_probability_history[-1]), route_free_energy_frame_runtime_summary(result)


def representative_energy(channel: dict[str, Any]) -> float:
    bins = channel["bins"]
    e = np.asarray(bins["E_ctr"], dtype=float)
    w = np.asarray(bins["N_sig_sm"], dtype=float)
    if np.sum(w) <= 0.0:
        return float(np.mean(e))
    return float(np.sum(e * w) / np.sum(w))


def poisson_chi2(obs: float, pred: float) -> float:
    o = float(obs)
    p = max(float(pred), 1.0e-12)
    if o <= 0.0:
        return float(2.0 * p)
    return float(2.0 * (p - o + o * math.log(o / p)))


def profile_arrays(profiles: dict[str, Any], key: str) -> tuple[np.ndarray, np.ndarray]:
    profs = profiles["profiles"] if "profiles" in profiles else profiles
    prof = profs[key]
    x = np.asarray(prof.get("centers") or prof.get("x") or prof.get("bins"), dtype=float)
    if "dchi2" in prof:
        y = np.asarray(prof["dchi2"], dtype=float)
    else:
        chi2 = np.asarray(prof["chi2"], dtype=float)
        y = chi2 - float(np.min(chi2))
    return x, y - float(np.min(y))


def interp_profile(profiles: dict[str, Any], key: str, value: float) -> float:
    x, y = profile_arrays(profiles, key)
    return float(np.interp(float(value), x, y, left=y[0], right=y[-1]))


def t2k_penalty(profiles: dict[str, Any], *, s2th23: float, dm2: float, dcp: float) -> float:
    return float(
        interp_profile(profiles, "h1D_th23chi2_wRC_NH", s2th23)
        + interp_profile(profiles, "h1D_dm2chi2_wRC_NH", dm2)
        + interp_profile(profiles, "h1D_dCPchi2_wRC_NH", dcp)
    )


def fit_effective_point(
    targets: dict[str, dict[str, float]],
    profiles: dict[str, Any],
    base_params: PMNSParams,
) -> dict[str, Any]:
    s2_grid, _ = profile_arrays(profiles, "h1D_th23chi2_wRC_NH")
    dm2_grid, _ = profile_arrays(profiles, "h1D_dm2chi2_wRC_NH")
    dcp_grid, _ = profile_arrays(profiles, "h1D_dCPchi2_wRC_NH")
    # Keep the validation adapter light.  This is a projection diagnostic, not a fit loop.
    s2_scan = np.linspace(float(np.min(s2_grid)), float(np.max(s2_grid)), 41)
    dm2_scan = np.linspace(float(np.min(dm2_grid)), float(np.max(dm2_grid)), 61)
    best_dis = {"loss": float("inf"), "s2th23": float(base_params.theta23_deg), "dm2": abs(base_params.dm31)}
    dis_targets = [v for v in targets.values() if v["channel_type"] == "disappearance"]
    for s2 in s2_scan:
        theta23_deg = math.degrees(math.asin(math.sqrt(float(np.clip(s2, 0.0, 1.0)))))
        for dm2 in dm2_scan:
            trial = PMNSParams(
                theta12_deg=base_params.theta12_deg,
                theta13_deg=base_params.theta13_deg,
                theta23_deg=theta23_deg,
                delta_cp_rad=base_params.delta_cp_rad,
                dm21=base_params.dm21,
                dm31=float(dm2),
                matter_density=base_params.matter_density,
                electron_fraction=base_params.electron_fraction,
            )
            loss = 0.0
            for item in dis_targets:
                pred = sm_probability(
                    item["energy_gev"],
                    item["baseline_km"],
                    trial,
                    channel_type="disappearance",
                    is_antinu=bool(item["is_antinu"]),
                )
                loss += (pred - item["p_route_free"]) ** 2
            if loss < best_dis["loss"]:
                best_dis = {"loss": float(loss), "s2th23": float(s2), "dm2": float(dm2), "theta23_deg": float(theta23_deg)}

    app_targets = [v for v in targets.values() if v["channel_type"] == "appearance"]
    best_app = {"loss": float("inf"), "dcp": base_params.delta_cp_rad}
    theta23_deg = float(best_dis["theta23_deg"])
    for dcp in dcp_grid:
        trial = PMNSParams(
            theta12_deg=base_params.theta12_deg,
            theta13_deg=base_params.theta13_deg,
            theta23_deg=theta23_deg,
            delta_cp_rad=float(dcp),
            dm21=base_params.dm21,
            dm31=float(best_dis["dm2"]),
            matter_density=base_params.matter_density,
            electron_fraction=base_params.electron_fraction,
        )
        loss = 0.0
        for item in app_targets:
            pred = sm_probability(
                item["energy_gev"],
                item["baseline_km"],
                trial,
                channel_type="appearance",
                is_antinu=bool(item["is_antinu"]),
            )
            loss += (pred - item["p_route_free"]) ** 2
        if loss < best_app["loss"]:
            best_app = {"loss": float(loss), "dcp": float(dcp), "dcp_deg": float(math.degrees(float(dcp)))}

    projected_penalty = t2k_penalty(
        profiles,
        s2th23=float(best_dis["s2th23"]),
        dm2=float(best_dis["dm2"]),
        dcp=float(best_app["dcp"]),
    )
    nominal_s2 = math.sin(math.radians(base_params.theta23_deg)) ** 2
    nominal_penalty = t2k_penalty(
        profiles,
        s2th23=float(nominal_s2),
        dm2=abs(float(base_params.dm31)),
        dcp=float(base_params.delta_cp_rad),
    )
    return {
        "nominal": {
            "s2th23": float(nominal_s2),
            "dm2": abs(float(base_params.dm31)),
            "dcp_rad": float(base_params.delta_cp_rad),
            "dcp_deg": float(math.degrees(base_params.delta_cp_rad)),
            "penalty": float(nominal_penalty),
        },
        "projected": {
            "s2th23": float(best_dis["s2th23"]),
            "theta23_deg": float(best_dis["theta23_deg"]),
            "dm2": float(best_dis["dm2"]),
            "dcp_rad": float(best_app["dcp"]),
            "dcp_deg": float(best_app["dcp_deg"]),
            "penalty": float(projected_penalty),
        },
        "loss": {
            "disappearance": float(best_dis["loss"]),
            "appearance": float(best_app["loss"]),
        },
        "penalty_improvement_vs_nominal": float(nominal_penalty - projected_penalty),
        "projection_grids": {
            "s2th23_points": int(len(s2_scan)),
            "dm2_points": int(len(dm2_scan)),
            "dcp_points": int(len(dcp_grid)),
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Legacy-free route-free T2K validation adapter.")
    parser.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    parser.add_argument("--profiles", default="t2k_release_extract/t2k_frequentist_profiles.json")
    parser.add_argument("--points", type=int, default=5)
    parser.add_argument("--mu_w", type=float, default=2.5e-3)
    parser.add_argument("--out_json", default="out/weak_batch17_eval_20260401/route_free_t2k_validation_adapter.json")
    args = parser.parse_args()

    gate = _assert_gate_passed()
    pack = _load_json((ROOT / args.t2k_pack).resolve())
    profiles = _load_json((ROOT / args.profiles).resolve())
    meta = pack.get("meta", {})
    params = PMNSParams(
        matter_density=float(meta.get("matter_density_g_cm3", 2.6)),
        electron_fraction=0.5,
    )
    x0 = np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)

    channels: dict[str, dict[str, Any]] = {}
    total_sm_chi2 = 0.0
    total_rf_chi2 = 0.0
    for ch in pack["channels"]:
        name = str(ch["name"])
        channel_type = str(ch["type"])
        baseline_km = float(ch.get("baseline_km", meta.get("baseline_km", 295.0)))
        energy = representative_energy(ch)
        is_antinu = bool(ch.get("is_antinu", False))
        p_sm = sm_probability(energy, baseline_km, params, channel_type=channel_type, is_antinu=is_antinu)
        p_rf, runtime_summary = route_free_probability(
            energy,
            baseline_km,
            params,
            channel_type=channel_type,
            is_antinu=is_antinu,
            points=int(args.points),
            mu_w=float(args.mu_w),
            x0=x0,
        )
        bins = ch["bins"]
        obs_total = float(np.sum(np.asarray(bins["N_obs"], dtype=float)))
        sm_total = float(np.sum(np.asarray(bins["N_sig_sm"], dtype=float) + np.asarray(bins.get("N_bkg_sm", []), dtype=float)))
        ratio = float(p_rf / max(p_sm, 1.0e-12))
        rf_total = float(max(sm_total * ratio, 1.0e-12))
        chi2_sm = poisson_chi2(obs_total, sm_total)
        chi2_rf = poisson_chi2(obs_total, rf_total)
        total_sm_chi2 += chi2_sm
        total_rf_chi2 += chi2_rf
        channels[name] = {
            "channel_type": channel_type,
            "is_antinu": is_antinu,
            "baseline_km": baseline_km,
            "energy_gev": float(energy),
            "p_sm": float(p_sm),
            "p_route_free": float(p_rf),
            "probability_ratio_route_free_over_sm": ratio,
            "obs_total": obs_total,
            "sm_total_from_pack": sm_total,
            "route_free_total_proxy": rf_total,
            "chi2_sm_total_proxy": float(chi2_sm),
            "chi2_route_free_total_proxy": float(chi2_rf),
            "dchi2_total_proxy_sm_minus_route_free": float(chi2_sm - chi2_rf),
            "runtime_summary": runtime_summary,
        }

    projection = fit_effective_point(channels, profiles, params)
    out = {
        "current_label": "route-free T2K validation adapter, representative-energy proxy",
        "full_physics_closure": False,
        "benchmark_result": "validation_proxy_only",
        "closure_gate_pass": bool(gate.get("gate_pass", False)),
        "legacy_free_model_path": True,
        "uses_legacy_weak_runner": False,
        "canonical_entrypoint": "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime",
        "data_limitations": [
            "t2k_channels_real_approx.json is a non-official digitized approximate pack",
            "representative-energy totals are a proxy, not full binned T2K likelihood",
            "substrate initial state is the accepted active theorem sample boundary, not experiment-derived",
        ],
        "settings": {
            "points": int(args.points),
            "mu_w": float(args.mu_w),
            "x0": [float(v) for v in x0.tolist()],
            "pmns": {
                "theta12_deg": params.theta12_deg,
                "theta13_deg": params.theta13_deg,
                "theta23_deg": params.theta23_deg,
                "delta_cp_rad": params.delta_cp_rad,
                "dm21": params.dm21,
                "dm31": params.dm31,
                "matter_density": params.matter_density,
                "electron_fraction": params.electron_fraction,
            },
        },
        "channels": channels,
        "representative_total_proxy": {
            "chi2_sm": float(total_sm_chi2),
            "chi2_route_free": float(total_rf_chi2),
            "dchi2_sm_minus_route_free": float(total_sm_chi2 - total_rf_chi2),
            "route_free_better_than_sm": bool(total_rf_chi2 < total_sm_chi2),
        },
        "effective_t2k_penalty_projection": projection,
    }
    out["combined_proxy"] = {
        "count_proxy_dchi2": out["representative_total_proxy"]["dchi2_sm_minus_route_free"],
        "t2k_penalty_improvement": projection["penalty_improvement_vs_nominal"],
        "combined_improvement_proxy": float(
            out["representative_total_proxy"]["dchi2_sm_minus_route_free"]
            + projection["penalty_improvement_vs_nominal"]
        ),
        "route_free_better_than_sm_proxy": bool(
            (
                out["representative_total_proxy"]["dchi2_sm_minus_route_free"]
                + projection["penalty_improvement_vs_nominal"]
            )
            > 0.0
        ),
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps(out["combined_proxy"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
