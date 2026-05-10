from __future__ import annotations

from typing import Any

from weak_full_closure_core_v1_DROPIN import (
    MatterProfile,
    OscillationParameters,
    WeakClosureConfig,
    WeakObservableProfile,
)


def clean_config_from_profile(
    profile: WeakObservableProfile,
    *,
    osc: OscillationParameters,
    matter: MatterProfile,
    baseline_km: float,
    exact_bridge: Any | None = None,
) -> WeakClosureConfig:
    omega0 = max(abs(float(profile.drive_frequency)), 1e-6)
    width = max(float(profile.drive_width_km), 1.0)
    gamma_delta = max(float(profile.delta_var), 0.0)
    gamma_lambda = max(float(profile.lambda_var), 0.0)

    return WeakClosureConfig(
        osc=osc,
        matter=matter,
        zeta=gamma_delta + gamma_lambda,
        omega0=omega0,
        drive_amplitude=float(profile.phi_gate),
        omega_lock=omega0,
        delta_k_eb=float(profile.delta_mean + 0.50 * profile.omega_even),
        c_q=float(profile.delta_mean),
        c_p=0.25 * float(profile.delta_mean),
        c_phi=float(profile.omega_even),
        c_chi=float(profile.omega_odd),
        c_xi=0.30 * float(profile.lambda_mean),
        ell_ord=width,
        g2=float(profile.omega_odd),
        g3=0.60 * float(profile.delta_mean),
        g5=float(profile.phi_gate),
        g7=0.45 * float(profile.lambda_mean),
        g8=0.30 * float(profile.delta_mean + profile.omega_even),
        gamma3_0=gamma_delta,
        gamma8_0=gamma_lambda,
        gamma3_p2=0.0,
        gamma3_xi=0.0,
        gamma8_chi2=0.0,
        a2_conn=0.20 * float(profile.phi_gate),
        a5_conn=0.20 * float(profile.omega_odd),
        a8_conn=0.15 * float(profile.lambda_mean),
        exact_bridge=exact_bridge,
        project_every_step=True,
        density_mode="non_markovian_raw_operator_exact_history",
    )


__all__ = [
    "clean_config_from_profile",
]
