from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np

from weak_clean_exact_bridge_v1 import ExactBridgeSnapshot, WeakCleanExactBridge, build_clean_exact_bridge
from weak_clean_physical_topology_v1 import (
    CleanChannelGeometry,
    RouteMode,
    channel_geometry_from_pack,
)


@dataclass(frozen=True)
class CleanObservableDiagnostics:
    phase31_ref: float
    route_modes: list[dict[str, float | str]]
    sigma2: tuple[float, float, float]
    delta_modes: tuple[float, float, float]
    lambda_modes: tuple[float, float, float]
    omega_even_modes: tuple[float, float, float]
    omega_odd_modes: tuple[float, float, float]
    phi_gate_modes: tuple[float, float, float]
    gamma3_ref: float
    gamma8_ref: float


def clean_observable_profile_and_bridge_for_geometry(
    geometry: CleanChannelGeometry,
    *,
    dm31_ref_eV2: float,
    matter_density_gcc: float = 2.6,
    electron_fraction: float = 0.5,
    transport_mode: str = "strict_cycle",
    k_common_scale: float = 1.0,
    aux_v2_scale: float = 1.0,
) -> tuple[dict[str, float], CleanObservableDiagnostics, WeakCleanExactBridge]:
    bridge = build_clean_exact_bridge(
        geometry,
        dm31_ref_eV2=float(dm31_ref_eV2),
        matter_density_gcc=float(matter_density_gcc),
        electron_fraction=float(electron_fraction),
        transport_mode=str(transport_mode),
        k_common_scale=float(k_common_scale),
        aux_v2_scale=float(aux_v2_scale),
    )
    snapshot: ExactBridgeSnapshot = bridge.reference_snapshot_fast() if hasattr(bridge, "reference_snapshot_fast") else bridge.reference_snapshot()
    mu_w = max(abs(float(dm31_ref_eV2)), 1e-8)
    sigma_norm = max(float(np.mean(snapshot.sigma2)), 1.0)
    obs_scale = mu_w / sigma_norm
    phase31_ref = 1.267 * abs(float(dm31_ref_eV2)) * max(float(geometry.baseline_km), 1.0) / max(float(geometry.mean_E), 1e-6)
    route_modes = bridge._route_modes(max(float(geometry.mean_E), 0.2), type("_Ref", (), {"q": 0.0, "p": 0.0, "phi_lock": 0.0, "chi_eb": 0.0, "xi_ord": 1.0})())

    delta_mean = float(obs_scale * np.mean(snapshot.delta_modes))
    lambda_mean = float(obs_scale * np.mean(snapshot.lambda_modes))
    omega_even = float(obs_scale * np.mean(snapshot.omega_even_modes))
    omega_odd = float(obs_scale * np.mean(snapshot.omega_odd_modes))
    phi_gate = float(obs_scale * np.mean(snapshot.phi_gate_modes))
    delta_var = float(snapshot.gamma3)
    lambda_var = float(snapshot.gamma8)

    profile = {
        "delta_mean": float(delta_mean),
        "delta_var": float(delta_var),
        "lambda_mean": float(lambda_mean),
        "lambda_var": float(lambda_var),
        "omega_even": float(omega_even),
        "omega_odd": float(omega_odd),
        "phi_gate": float(phi_gate),
        "drive_frequency": float(snapshot.drive_frequency),
        "drive_phase": float(snapshot.drive_phase),
        "drive_width_km": float(snapshot.drive_width_km),
        "drive_center_km": -1.0,
        "xi_target": float(snapshot.xi_target),
        "q0": float(snapshot.q0),
        "p0": float(snapshot.p0),
        "phi0": float(snapshot.phi0),
        "chi0": float(snapshot.chi0),
        "xi0": float(snapshot.xi0),
    }

    diagnostics = CleanObservableDiagnostics(
        phase31_ref=float(phase31_ref),
        route_modes=[asdict(m) for m in route_modes],
        sigma2=tuple(float(x) for x in snapshot.sigma2),
        delta_modes=tuple(float(x) for x in snapshot.delta_modes),
        lambda_modes=tuple(float(x) for x in snapshot.lambda_modes),
        omega_even_modes=tuple(float(x) for x in snapshot.omega_even_modes),
        omega_odd_modes=tuple(float(x) for x in snapshot.omega_odd_modes),
        phi_gate_modes=tuple(float(x) for x in snapshot.phi_gate_modes),
        gamma3_ref=float(snapshot.gamma3),
        gamma8_ref=float(snapshot.gamma8),
    )
    return profile, diagnostics, bridge


def clean_observable_profile_for_geometry(
    geometry: CleanChannelGeometry,
    *,
    dm31_ref_eV2: float,
    matter_density_gcc: float = 2.6,
    electron_fraction: float = 0.5,
    transport_mode: str = "strict_cycle",
    k_common_scale: float = 1.0,
    aux_v2_scale: float = 1.0,
) -> tuple[dict[str, float], CleanObservableDiagnostics]:
    profile, diagnostics, _ = clean_observable_profile_and_bridge_for_geometry(
        geometry,
        dm31_ref_eV2=dm31_ref_eV2,
        matter_density_gcc=matter_density_gcc,
        electron_fraction=electron_fraction,
        transport_mode=transport_mode,
        k_common_scale=k_common_scale,
        aux_v2_scale=aux_v2_scale,
    )
    return profile, diagnostics


__all__ = [
    "CleanObservableDiagnostics",
    "CleanChannelGeometry",
    "RouteMode",
    "channel_geometry_from_pack",
    "clean_observable_profile_and_bridge_for_geometry",
    "clean_observable_profile_for_geometry",
]
