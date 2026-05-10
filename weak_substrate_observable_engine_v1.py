from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Any

import numpy as np


@dataclass(frozen=True)
class ChannelSpectralMetricsLike:
    channel: str
    channel_type: str
    baseline_km: float
    is_antinu: bool
    mean_E: float
    std_E: float
    frac_width: float
    skewness: float
    resolution_frac: float
    support_lo: float
    support_hi: float
    total_weight: float
    source_mode: str


@dataclass(frozen=True)
class RouteMode:
    name: str
    weight: float
    delay: float
    lock: float
    gate_phase: float
    holo_phase: float
    orientation: float


@dataclass(frozen=True)
class SubstrateObservableDiagnostics:
    phase31: float
    dephasing_load: float
    asymmetry: float
    coherence: float
    lock_reference: float
    route_modes: list[dict[str, float | str]]


def _clip(x: float, lo: float, hi: float) -> float:
    return float(min(max(float(x), float(lo)), float(hi)))


def _normalize(weights: np.ndarray) -> np.ndarray:
    weights = np.asarray(weights, dtype=float)
    s = float(np.sum(weights))
    if s <= 0.0:
        raise ValueError("route weights must sum to a positive value")
    return weights / s


def _build_route_modes(
    metrics: ChannelSpectralMetricsLike,
    *,
    dm31_ref_eV2: float,
) -> tuple[list[RouteMode], dict[str, float]]:
    L = max(float(metrics.baseline_km), 1.0)
    mean_E = max(float(metrics.mean_E), 1e-6)
    frac_width = max(float(metrics.frac_width), 0.0)
    resolution = max(float(metrics.resolution_frac), 0.0)
    skew = float(metrics.skewness)

    phase31 = 1.267 * abs(float(dm31_ref_eV2)) * L / mean_E
    phase_amp = math.tanh(max(phase31, 0.0))
    dephasing_load = frac_width + 0.75 * resolution
    asymmetry = math.tanh(skew / 2.0)
    coherence = math.exp(-(0.85 * frac_width + 1.10 * resolution))
    anti_sign = -1.0 if bool(metrics.is_antinu) else 1.0

    if str(metrics.channel_type) == "appearance":
        raw = np.array(
            [
                1.25 * coherence + 0.25 * max(asymmetry, 0.0),
                0.80 * (1.0 - 0.4 * coherence),
                0.45 + 0.55 * dephasing_load,
            ],
            dtype=float,
        )
    else:
        raw = np.array(
            [
                0.90 * coherence,
                0.85 + 0.30 * coherence,
                0.60 + 0.85 * dephasing_load,
            ],
            dtype=float,
        )
    weights = _normalize(np.maximum(raw, 1e-9))

    base_gate = 0.08 + 0.30 * min(abs(asymmetry), 1.0) + 0.22 * min(resolution, 1.0)
    lock_ref = _clip(coherence * (1.0 - 0.15 * min(dephasing_load, 1.0)), 0.15, 1.0)
    holo_amp = phase_amp * (0.10 + 0.22 * min(abs(asymmetry), 1.0) + 0.08 * min(frac_width, 1.0))

    delays = np.array(
        [
            -0.28 * phase_amp * (0.45 + 0.60 * frac_width),
            +0.06 * phase_amp * (0.20 + resolution),
            +0.36 * phase_amp * (0.35 + frac_width + 0.6 * resolution),
        ],
        dtype=float,
    )
    locks = np.array(
        [
            _clip(lock_ref + 0.18 * coherence, 0.0, 1.2),
            _clip(lock_ref - 0.08 * dephasing_load, 0.0, 1.2),
            _clip(lock_ref - 0.28 * dephasing_load - 0.10 * abs(asymmetry), 0.0, 1.2),
        ],
        dtype=float,
    )
    gate_phases = np.array(
        [
            anti_sign * base_gate * (0.65 + 0.15 * phase_amp),
            anti_sign * base_gate * 0.35 * asymmetry,
            anti_sign * base_gate * (0.90 + 0.20 * resolution),
        ],
        dtype=float,
    )
    holo_phases = np.array(
        [
            anti_sign * holo_amp,
            anti_sign * 0.35 * holo_amp * asymmetry,
            -anti_sign * 0.85 * holo_amp,
        ],
        dtype=float,
    )
    orientations = np.array([+1.0, 0.0, -1.0], dtype=float)
    names = ["edge_coherent", "mixed_bridge", "bulk_return"]

    modes = [
        RouteMode(
            name=str(names[i]),
            weight=float(weights[i]),
            delay=float(delays[i]),
            lock=float(locks[i]),
            gate_phase=float(gate_phases[i]),
            holo_phase=float(holo_phases[i]),
            orientation=float(orientations[i]),
        )
        for i in range(3)
    ]
    meta = {
        "phase31": float(phase31),
        "dephasing_load": float(dephasing_load),
        "asymmetry": float(asymmetry),
        "coherence": float(coherence),
        "lock_reference": float(lock_ref),
    }
    return modes, meta


def substrate_observable_profile_from_metrics(
    metrics: ChannelSpectralMetricsLike,
    *,
    dm31_ref_eV2: float,
) -> tuple[dict[str, float], SubstrateObservableDiagnostics]:
    modes, meta = _build_route_modes(metrics, dm31_ref_eV2=dm31_ref_eV2)

    w = np.asarray([m.weight for m in modes], dtype=float)
    delays = np.asarray([m.delay for m in modes], dtype=float)
    locks = np.asarray([m.lock for m in modes], dtype=float)
    lock_mismatch = np.asarray([max(1.0 - m.lock, 0.0) for m in modes], dtype=float)
    complex_holo = np.asarray(
        [m.weight * np.exp(1j * (m.holo_phase + m.gate_phase)) for m in modes],
        dtype=np.complex128,
    )
    edge_bulk_split = 0.5 * (delays[0] - delays[2])
    signed_delay_mean = float(np.sum(w * delays))
    delay_var = float(np.sum(w * (delays - np.sum(w * delays)) ** 2))
    lock_var = float(np.sum(w * (lock_mismatch - np.sum(w * lock_mismatch)) ** 2))
    lock_coherence = float(np.sum(w * locks))
    lock_support = float(2.0 * lock_coherence - 1.0)
    edge_lock_adv = float(w[0] * locks[0] - w[2] * locks[2])

    phase_amp = math.tanh(max(float(meta["phase31"]), 0.0))
    dephasing_load = float(meta["dephasing_load"])
    coherence = float(meta["coherence"])
    asymmetry = float(meta["asymmetry"])
    anti_sign = -1.0 if bool(metrics.is_antinu) else 1.0
    gate_strength = float(np.sum(w * np.abs([m.gate_phase for m in modes])))
    oriented_im = float(np.imag(np.sum(complex_holo)))
    oriented_re = float(np.real(np.sum(complex_holo)))

    # Delta is a signed common-mode timing bias, not a universal negative drive.
    # The coherent piece should follow the weighted route-delay mean and be
    # suppressed when coherence is poor; route-spread stays in delta_var.
    delay_norm = max(abs(edge_bulk_split), abs(signed_delay_mean), 1.0e-6)
    timing_bias = signed_delay_mean / delay_norm
    timing_coherence = max(coherence * (1.0 - 0.35 * min(dephasing_load, 1.0)), 0.05)
    delta_mean = 2.4e-4 * phase_amp * timing_bias * timing_coherence
    residual_timing_jitter = max(delay_var - 0.10 * edge_bulk_split * edge_bulk_split, 0.0)
    gate_lock_shield = 1.0 + 3.5 * gate_strength + 1.5 * max(lock_support, 0.0)
    base_floor = 1.8e-5
    # In disappearance channels, a strong mixed_bridge mode means edge and bulk
    # routes are read in a correlated survival topology, so route-to-route timing
    # jitter should be partially shielded rather than fully dumped into dephasing.
    if str(metrics.channel_type) == "disappearance":
        mixed_corr = _clip(w[1] * locks[1] * (0.6 + 0.4 * coherence), 0.0, 1.0)
        survival_phase_lock = _clip(
            mixed_corr * phase_amp * (0.7 + 0.3 * max(lock_support, 0.0)),
            0.0,
            1.0,
        )
        residual_timing_jitter = max(
            residual_timing_jitter - 0.14 * survival_phase_lock * edge_bulk_split * edge_bulk_split,
            0.0,
        )
        base_floor = base_floor / (1.0 + 1.8 * survival_phase_lock)
        survival_shield = 1.0 + 2.2 * mixed_corr + 4.0 * survival_phase_lock
    else:
        edge_dom = _clip(w[0] - w[2], 0.0, 1.0)
        appearance_phase_lock = _clip(
            edge_dom * locks[0] * (0.75 + 0.25 * coherence) * (1.0 - 0.45 * abs(asymmetry)),
            0.0,
            1.0,
        )
        residual_timing_jitter = max(
            residual_timing_jitter - 0.08 * appearance_phase_lock * edge_bulk_split * edge_bulk_split,
            0.0,
        )
        base_floor = base_floor / (1.0 + 1.2 * appearance_phase_lock)
        survival_shield = 1.0 + 1.6 * appearance_phase_lock
    if bool(metrics.is_antinu):
        # For antineutrino channels the oriented/gate phases reverse sign coherently.
        # When route-family phases remain aligned under the sign flip, part of what
        # looked like timing jitter should stay coherent instead of becoming pure
        # dephasing.
        anti_phase_alignment = _clip(abs(np.sum(complex_holo)), 0.0, 1.0)
        anti_lock = _clip(np.sum(w * locks), 0.0, 1.0)
        anti_shield = 1.0 + 1.0 * anti_phase_alignment + 0.8 * anti_lock * anti_phase_alignment
        residual_timing_jitter = residual_timing_jitter / anti_shield
        base_floor = base_floor / (1.0 + 0.6 * anti_phase_alignment)
    else:
        # FHC channels share a forward-focused route topology. When edge_coherent
        # and mixed_bridge stay jointly locked and the oriented sum remains
        # constructive, more of the timing spread should be read as common-mode
        # forward slippage rather than pure dephasing.
        fhc_forward_focus = _clip(
            (w[0] * locks[0] + 0.75 * w[1] * locks[1] - 0.25 * w[2] * (1.0 - locks[2]))
            * (0.70 + 0.30 * coherence),
            0.0,
            1.0,
        )
        fhc_constructive = _clip(max(oriented_re, 0.0), 0.0, 1.0)
        fhc_common_mode = _clip(fhc_forward_focus * (0.65 + 0.35 * fhc_constructive), 0.0, 1.0)
        residual_timing_jitter = max(
            residual_timing_jitter - 0.06 * fhc_common_mode * edge_bulk_split * edge_bulk_split,
            0.0,
        )
        base_floor = base_floor / (1.0 + 0.75 * fhc_common_mode)
    delta_var = base_floor + 1.4e-4 * residual_timing_jitter / (gate_lock_shield * survival_shield) + 8.0e-6 * max(1.0 - coherence, 0.0)
    lambda_support_raw = 1.8e-4 * (0.65 * lock_support + 0.35 * edge_lock_adv) * (0.8 + 0.6 * gate_strength)
    # Coherent lambda is only a positive lock-support contribution.
    # Order loss stays in lambda_var / downstream dephasing, not in a negative coherent mean.
    lambda_mean = max(lambda_support_raw, 0.0)
    lambda_var = 1.5e-5 + 1.6e-4 * max(lock_var - 0.15 * edge_lock_adv * edge_lock_adv, 0.0)

    app_scale = 1.0 if str(metrics.channel_type) == "appearance" else 0.55
    omega_even = 2.6e-4 * app_scale * phase_amp * oriented_re
    omega_odd = 1.6e-4 * anti_sign * app_scale * phase_amp * oriented_im
    phi_gate = 1.4e-4 * (0.55 + gate_strength) * (1.0 + 0.3 * abs(asymmetry)) * (1.0 + 0.35 * max(lock_support, 0.0))

    drive_frequency = math.pi / max(float(metrics.baseline_km), 1.0)
    drive_phase = math.atan2(oriented_im, oriented_re + 1e-12)
    drive_width_km = _clip(
        0.18 * float(metrics.baseline_km) * (1.0 + 0.25 * dephasing_load) / max(0.55 + coherence, 1e-6),
        35.0,
        220.0,
    )
    phi0 = _clip(0.08 * math.sin(drive_phase) * phase_amp, -0.15, 0.15)
    chi0 = _clip(0.05 * asymmetry * (0.4 + phase_amp), -0.12, 0.12)
    xi0 = _clip(1.0 + 0.18 * lock_support - 0.12 * dephasing_load, 0.80, 1.05)

    profile = {
        "delta_mean": float(delta_mean),
        "delta_var": float(delta_var),
        "lambda_mean": float(lambda_mean),
        "lambda_var": float(lambda_var),
        "omega_even": float(omega_even),
        "omega_odd": float(omega_odd),
        "phi_gate": float(phi_gate),
        "drive_frequency": float(drive_frequency),
        "drive_phase": float(drive_phase),
        "drive_width_km": float(drive_width_km),
        "drive_center_km": -1.0,
        "xi_target": 1.0,
        "q0": 0.0,
        "p0": 0.0,
        "phi0": float(phi0),
        "chi0": float(chi0),
        "xi0": float(xi0),
    }
    diagnostics = SubstrateObservableDiagnostics(
        phase31=float(meta["phase31"]),
        dephasing_load=dephasing_load,
        asymmetry=asymmetry,
        coherence=coherence,
        lock_reference=float(meta["lock_reference"]),
        route_modes=[asdict(m) for m in modes],
    )
    return profile, diagnostics


__all__ = [
    "ChannelSpectralMetricsLike",
    "RouteMode",
    "SubstrateObservableDiagnostics",
    "substrate_observable_profile_from_metrics",
]
