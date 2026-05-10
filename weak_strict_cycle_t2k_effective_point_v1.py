from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np

from weak_clean_math_hook_v1 import clean_config_from_profile
from weak_clean_observable_engine_v1 import (
    channel_geometry_from_pack,
    clean_observable_profile_and_bridge_for_geometry,
)
from weak_closure_native_pack_runner_v2 import _propagate_at_energy
from weak_full_closure_core_v1_DROPIN import (
    MatterProfile,
    OscillationParameters,
    closure_environment_from_observable_profile,
    initial_substrate_from_observable_profile,
    observable_profile_from_mapping,
)


ROOT = Path(__file__).resolve().parent


@dataclass(frozen=True)
class ChannelState:
    name: str
    channel_type: str
    is_antinu: bool
    baseline_km: float
    matter_density: float
    electron_fraction: float
    cfg_geo: object
    env_geo: object
    x0: object


def _oscillation_parameters(
    *,
    theta12_deg: float,
    theta13_deg: float,
    theta23_deg: float,
    delta_cp_rad: float,
    dm21_eV2: float,
    dm31_eV2: float,
) -> OscillationParameters:
    return OscillationParameters(
        theta12=math.radians(float(theta12_deg)),
        theta13=math.radians(float(theta13_deg)),
        theta23=math.radians(float(theta23_deg)),
        delta_cp=float(delta_cp_rad),
        dm21=float(dm21_eV2),
        dm31=float(dm31_eV2),
    )


def _matter_for_channel(pack: dict, channel: dict, rho_override: float, ye_override: float) -> tuple[float, float]:
    matter_dict = channel.get("matter", {}) if isinstance(channel.get("matter"), dict) else {}
    matter_density = float(rho_override) if float(rho_override) > 0.0 else float(
        matter_dict.get(
            "density_gcm3",
            pack.get("meta", {}).get("matter_density_g_cm3", pack.get("meta", {}).get("matter_default", {}).get("density_gcm3", 2.6)),
        )
    )
    ye = float(matter_dict.get("Ye", ye_override))
    return matter_density, ye


def _build_strict_cycle_channel_state(
    *,
    pack: dict,
    channel: dict,
    dm31_ref_eV2: float,
    rho_override: float,
    ye_override: float,
    transport_mode: str,
) -> ChannelState:
    matter_density, ye = _matter_for_channel(pack, channel, rho_override, ye_override)
    geometry = channel_geometry_from_pack(pack, channel)
    profile_map, _, exact_bridge = clean_observable_profile_and_bridge_for_geometry(
        geometry,
        dm31_ref_eV2=float(dm31_ref_eV2),
        matter_density_gcc=float(matter_density),
        electron_fraction=float(ye),
        transport_mode=str(transport_mode),
    )
    profile = observable_profile_from_mapping(profile_map)
    matter = MatterProfile(density_gcc=matter_density, electron_fraction=ye)
    cfg_geo = clean_config_from_profile(
        profile,
        osc=_oscillation_parameters(
            theta12_deg=33.44,
            theta13_deg=8.57,
            theta23_deg=47.8695852386334,
            delta_cp_rad=-1.5,
            dm21_eV2=7.53e-5,
            dm31_eV2=float(dm31_ref_eV2),
        ),
        matter=matter,
        baseline_km=float(channel.get("baseline_km", pack.get("meta", {}).get("baseline_km", 0.0))),
        exact_bridge=exact_bridge,
    )
    env_geo = closure_environment_from_observable_profile(
        profile,
        baseline_km=float(channel.get("baseline_km", pack.get("meta", {}).get("baseline_km", 0.0))),
    )
    x0 = initial_substrate_from_observable_profile(profile)
    return ChannelState(
        name=str(channel["name"]),
        channel_type=str(channel["type"]),
        is_antinu=bool(channel.get("is_antinu", False)),
        baseline_km=float(channel.get("baseline_km", pack.get("meta", {}).get("baseline_km", 0.0))),
        matter_density=float(matter_density),
        electron_fraction=float(ye),
        cfg_geo=cfg_geo,
        env_geo=env_geo,
        x0=x0,
    )


def _build_effective_sm_channel_state(
    *,
    pack: dict,
    channel: dict,
    theta23_deg: float,
    delta_cp_rad: float,
    dm31_eV2: float,
    dm21_eV2: float,
    theta12_deg: float,
    theta13_deg: float,
    rho_override: float,
    ye_override: float,
) -> ChannelState:
    matter_density, ye = _matter_for_channel(pack, channel, rho_override, ye_override)
    empty_profile = observable_profile_from_mapping({})
    matter = MatterProfile(density_gcc=matter_density, electron_fraction=ye)
    osc = _oscillation_parameters(
        theta12_deg=theta12_deg,
        theta13_deg=theta13_deg,
        theta23_deg=theta23_deg,
        delta_cp_rad=delta_cp_rad,
        dm21_eV2=dm21_eV2,
        dm31_eV2=dm31_eV2,
    )
    cfg_geo = clean_config_from_profile(
        empty_profile,
        osc=osc,
        matter=matter,
        baseline_km=float(channel.get("baseline_km", pack.get("meta", {}).get("baseline_km", 0.0))),
        exact_bridge=None,
    )
    env_geo = closure_environment_from_observable_profile(
        empty_profile,
        baseline_km=float(channel.get("baseline_km", pack.get("meta", {}).get("baseline_km", 0.0))),
    )
    x0 = initial_substrate_from_observable_profile(empty_profile)
    return ChannelState(
        name=str(channel["name"]),
        channel_type=str(channel["type"]),
        is_antinu=bool(channel.get("is_antinu", False)),
        baseline_km=float(channel.get("baseline_km", pack.get("meta", {}).get("baseline_km", 0.0))),
        matter_density=float(matter_density),
        electron_fraction=float(ye),
        cfg_geo=cfg_geo,
        env_geo=env_geo,
        x0=x0,
    )


def _model_probability(channel: ChannelState, energy_gev: float, *, steps: int) -> float:
    _, p_geo = _propagate_at_energy(
        energy_gev=float(energy_gev),
        L_km=float(channel.baseline_km),
        channel_type=channel.channel_type,
        cfg_geo=channel.cfg_geo,
        cfg_sm=channel.cfg_geo,
        env_geo=channel.env_geo,
        x0=channel.x0,
        steps=int(steps),
    )
    return float(p_geo)


def _find_disappearance_seed_energy(channel: ChannelState, *, steps: int) -> tuple[float, float]:
    lo = 0.35
    hi = 1.65
    energies = np.linspace(lo, hi, 21, dtype=float)
    probs = np.asarray([_model_probability(channel, float(e), steps=steps) for e in energies], dtype=float)
    idx = int(np.argmin(probs))
    return float(energies[idx]), float(probs[idx])


def _theta23_from_seed_probability(*, pmin: float, theta13_deg: float, preferred_s2: float = 0.55) -> tuple[float, float]:
    amp = float(np.clip(1.0 - pmin, 0.0, 1.0))
    disc = max(1.0 - amp, 0.0)
    sqrt_disc = math.sqrt(disc)
    y_hi = 0.5 * (1.0 + sqrt_disc)
    y_lo = 0.5 * (1.0 - sqrt_disc)
    c13sq = math.cos(math.radians(theta13_deg)) ** 2
    s2_candidates = [float(np.clip(y_hi / max(c13sq, 1e-12), 0.0, 1.0)), float(np.clip(y_lo / max(c13sq, 1e-12), 0.0, 1.0))]
    best_s2 = min(s2_candidates, key=lambda s2: abs(s2 - preferred_s2))
    return float(best_s2), float(math.degrees(math.asin(math.sqrt(best_s2))))


def _appearance_misfit(
    *,
    pack: dict,
    app_channels: list[dict],
    energies: np.ndarray,
    theta23_deg: float,
    dm31_eV2: float,
    delta_cp_rad: float,
    theta12_deg: float,
    theta13_deg: float,
    dm21_eV2: float,
    rho_override: float,
    ye_override: float,
    model_cache: dict[tuple[str, float], float],
    steps: int,
) -> float:
    total = 0.0
    for ch in app_channels:
        name = str(ch["name"])
        state = _build_effective_sm_channel_state(
            pack=pack,
            channel=ch,
            theta23_deg=theta23_deg,
            delta_cp_rad=delta_cp_rad,
            dm31_eV2=dm31_eV2,
            dm21_eV2=dm21_eV2,
            theta12_deg=theta12_deg,
            theta13_deg=theta13_deg,
            rho_override=rho_override,
            ye_override=ye_override,
        )
        for e in energies:
            p_model = model_cache[(name, float(e))]
            p_eff = _model_probability(state, float(e), steps=steps)
            total += (p_eff - p_model) ** 2
    return float(total)


def _appearance_response_coeffs(
    *,
    pack: dict,
    channel: dict,
    energy_gev: float,
    theta23_deg: float,
    dm31_eV2: float,
    theta12_deg: float,
    theta13_deg: float,
    dm21_eV2: float,
    rho_override: float,
    ye_override: float,
    steps: int,
) -> tuple[float, float, float]:
    def p_at(delta_rad: float) -> float:
        state = _build_effective_sm_channel_state(
            pack=pack,
            channel=channel,
            theta23_deg=theta23_deg,
            delta_cp_rad=delta_rad,
            dm31_eV2=dm31_eV2,
            dm21_eV2=dm21_eV2,
            theta12_deg=theta12_deg,
            theta13_deg=theta13_deg,
            rho_override=rho_override,
            ye_override=ye_override,
        )
        return _model_probability(state, float(energy_gev), steps=steps)

    p0 = p_at(0.0)
    ppi2 = p_at(0.5 * math.pi)
    ppi = p_at(math.pi)
    a = 0.5 * (p0 + ppi)
    b = 0.5 * (p0 - ppi)
    c = ppi2 - a
    return float(a), float(b), float(c)


def _geometry_flat_deviation(
    *,
    pack: dict,
    channels: list[dict],
    dm31_ref_eV2: float,
    theta12_deg: float,
    theta13_deg: float,
    theta23_deg: float,
    delta_cp_rad: float,
    dm21_eV2: float,
    rho_override: float,
    ye_override: float,
    transport_mode: str,
    steps: int,
) -> tuple[float, dict[str, float]]:
    out: dict[str, float] = {}
    max_abs = 0.0
    for ch in channels:
        model_state = _build_strict_cycle_channel_state(
            pack=pack,
            channel=ch,
            dm31_ref_eV2=dm31_ref_eV2,
            rho_override=rho_override,
            ye_override=ye_override,
            transport_mode=transport_mode,
        )
        sm_state = _build_effective_sm_channel_state(
            pack=pack,
            channel=ch,
            theta23_deg=theta23_deg,
            delta_cp_rad=delta_cp_rad,
            dm31_eV2=dm31_ref_eV2,
            dm21_eV2=dm21_eV2,
            theta12_deg=theta12_deg,
            theta13_deg=theta13_deg,
            rho_override=rho_override,
            ye_override=ye_override,
        )
        energy = 0.60 if str(ch["type"]) == "appearance" else 0.60
        p_sm = _model_probability(sm_state, float(energy), steps=steps)
        p_geo = _model_probability(model_state, float(energy), steps=steps)
        delta = float(p_geo - p_sm)
        out[str(ch["name"])] = delta
        max_abs = max(max_abs, abs(delta))
    return float(max_abs), out


def _nearest_t2k_profile_minima(profiles: dict) -> dict[str, float]:
    out: dict[str, float] = {}
    for which, key in (("s2th23", "h1D_th23chi2_wRC_NH"), ("dm2", "h1D_dm2chi2_wRC_NH"), ("dcp", "h1D_dCPchi2_wRC_NH")):
        prof = profiles["profiles"][key] if "profiles" in profiles else profiles[key]
        xs = prof["centers"]
        ys = prof["dchi2"] if "dchi2" in prof else prof["chi2"]
        idx = int(np.argmin(np.asarray(ys, dtype=float)))
        out[which] = float(xs[idx])
    return out


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Project the strict-cycle weak model onto an effective T2K PMNS point without fitting to T2K observed counts."
    )
    ap.add_argument("--t2k_pack", default="t2k_channels_real_approx.json")
    ap.add_argument("--profiles", default="t2k_release_extract\\t2k_frequentist_profiles.json")
    ap.add_argument("--dm31_ref_eV2", type=float, default=2.50e-3)
    ap.add_argument("--theta12_deg", type=float, default=33.44)
    ap.add_argument("--theta13_deg", type=float, default=8.57)
    ap.add_argument("--theta23_deg", type=float, default=47.8695852386334)
    ap.add_argument("--delta_cp_deg", type=float, default=-85.94366926962348)
    ap.add_argument("--dm21_eV2", type=float, default=7.53e-5)
    ap.add_argument("--rho", type=float, default=0.0)
    ap.add_argument("--Ye", type=float, default=0.5)
    ap.add_argument("--transport_mode", choices=["strict_cycle"], default="strict_cycle")
    ap.add_argument("--steps", type=int, default=16)
    ap.add_argument("--out_json", default="")
    args = ap.parse_args()

    pack_path = Path(args.t2k_pack)
    profiles_path = Path(args.profiles)
    if not pack_path.is_absolute():
        pack_path = ROOT / pack_path
    if not profiles_path.is_absolute():
        profiles_path = ROOT / profiles_path
    with pack_path.open("r", encoding="utf-8") as f:
        pack = json.load(f)
    with profiles_path.open("r", encoding="utf-8") as f:
        profiles = json.load(f)

    channels = list(pack["channels"])
    dis_channels = [ch for ch in channels if str(ch["type"]) == "disappearance"]
    app_channels = [ch for ch in channels if str(ch["type"]) == "appearance"]
    if len(dis_channels) < 2 or len(app_channels) < 2:
        raise ValueError("T2K approximate pack must contain both appearance and disappearance neutrino/antineutrino channels.")

    current_delta_cp_rad = float(math.radians(args.delta_cp_deg))
    model_states = {
        str(ch["name"]): _build_strict_cycle_channel_state(
            pack=pack,
            channel=ch,
            dm31_ref_eV2=float(args.dm31_ref_eV2),
            rho_override=float(args.rho),
            ye_override=float(args.Ye),
            transport_mode=str(args.transport_mode),
        )
        for ch in channels
    }

    flat_max_dev, flat_devs = _geometry_flat_deviation(
        pack=pack,
        channels=channels,
        dm31_ref_eV2=float(args.dm31_ref_eV2),
        theta12_deg=float(args.theta12_deg),
        theta13_deg=float(args.theta13_deg),
        theta23_deg=float(args.theta23_deg),
        delta_cp_rad=float(current_delta_cp_rad),
        dm21_eV2=float(args.dm21_eV2),
        rho_override=float(args.rho),
        ye_override=float(args.Ye),
        transport_mode=str(args.transport_mode),
        steps=int(args.steps),
    )

    if flat_max_dev < 1.0e-4:
        minima = _nearest_t2k_profile_minima(profiles)
        out = {
            "method": "strict_cycle_internal_projection",
            "transport_mode": args.transport_mode,
            "status": "geometry_flat_limit",
            "geometry_flat_max_abs_deltaP": float(flat_max_dev),
            "geometry_flat_channel_deltaP": flat_devs,
            "projected": {
                "hierarchy": "NH" if float(args.dm31_ref_eV2) >= 0.0 else "IH",
                "rc": "wRC",
                "theta23_deg": float(args.theta23_deg),
                "s2th23": float(math.sin(math.radians(args.theta23_deg)) ** 2),
                "dm2": float(abs(args.dm31_ref_eV2)),
                "dcp_rad": float(current_delta_cp_rad),
                "dcp_deg": float(args.delta_cp_deg),
            },
            "misfit": {
                "disappearance": 0.0,
                "appearance": 0.0,
            },
            "projection_grid": {
                "used_projection": False,
                "reason": "strict_cycle_t2k_geometry_is_sm_flat_at_current_point",
            },
            "t2k_profile_minima": minima,
        }
        print(json.dumps(out, indent=2))
        if args.out_json:
            out_path = Path(args.out_json)
            if not out_path.is_absolute():
                out_path = ROOT / out_path
            out_path.parent.mkdir(parents=True, exist_ok=True)
            out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
        return 0

    seed_energy, seed_prob = _find_disappearance_seed_energy(model_states["T2K_dis_FHC"], steps=int(args.steps))
    baseline_km = float(model_states["T2K_dis_FHC"].baseline_km)
    dm31_seed = float((math.pi * seed_energy) / (2.0 * 1.267 * baseline_km))
    dm31_seed = math.copysign(dm31_seed, float(args.dm31_ref_eV2))
    seed_s2th23, best_theta23 = _theta23_from_seed_probability(
        pmin=seed_prob,
        theta13_deg=float(args.theta13_deg),
    )
    best_dm31 = float(dm31_seed)
    best_dis_misfit = 0.0

    app_energies = np.asarray([float(np.clip(seed_energy, 0.20, 1.20))], dtype=float)

    app_model_cache: dict[str, float] = {}
    for ch in app_channels:
        st = model_states[str(ch["name"])]
        app_model_cache[st.name] = _model_probability(st, float(app_energies[0]), steps=int(args.steps))

    coeffs = {
        str(ch["name"]): _appearance_response_coeffs(
            pack=pack,
            channel=ch,
            energy_gev=float(app_energies[0]),
            theta23_deg=float(best_theta23),
            dm31_eV2=float(best_dm31),
            theta12_deg=float(args.theta12_deg),
            theta13_deg=float(args.theta13_deg),
            dm21_eV2=float(args.dm21_eV2),
            rho_override=float(args.rho),
            ye_override=float(args.Ye),
            steps=int(args.steps),
        )
        for ch in app_channels
    }

    dcp_grid = np.linspace(-math.pi, math.pi, 361, dtype=float)
    best_dcp = float(dcp_grid[0])
    best_app_misfit = float("inf")
    for dcp_rad in dcp_grid:
        misfit = 0.0
        for ch in app_channels:
            name = str(ch["name"])
            a, b, c = coeffs[name]
            p_eff = a + b * math.cos(float(dcp_rad)) + c * math.sin(float(dcp_rad))
            misfit += (p_eff - app_model_cache[name]) ** 2
        if misfit < best_app_misfit:
            best_app_misfit = float(misfit)
            best_dcp = float(dcp_rad)

    minima = _nearest_t2k_profile_minima(profiles)
    out = {
        "method": "strict_cycle_internal_projection",
        "transport_mode": args.transport_mode,
        "status": "projected_from_model_geometry",
        "geometry_flat_max_abs_deltaP": float(flat_max_dev),
        "geometry_flat_channel_deltaP": flat_devs,
        "seed_energy_gev": float(seed_energy),
        "seed_survival_prob": float(seed_prob),
        "seed_dm31_eV2": float(dm31_seed),
        "projected": {
            "hierarchy": "NH" if best_dm31 >= 0.0 else "IH",
            "rc": "wRC",
            "theta23_deg": float(best_theta23),
            "s2th23": float(seed_s2th23),
            "dm2": float(abs(best_dm31)),
            "dcp_rad": float(best_dcp),
            "dcp_deg": float(math.degrees(best_dcp)),
        },
        "misfit": {
            "disappearance": float(best_dis_misfit),
            "appearance": float(best_app_misfit),
        },
        "projection_grid": {
            "app_energies_gev": [float(x) for x in app_energies.tolist()],
            "theta23_from_seed_survival": True,
            "dm31_from_seed_minimum": True,
            "dcp_scan_points": int(len(dcp_grid)),
        },
        "t2k_profile_minima": minima,
    }

    print(json.dumps(out, indent=2))
    if args.out_json:
        out_path = Path(args.out_json)
        if not out_path.is_absolute():
            out_path = ROOT / out_path
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
