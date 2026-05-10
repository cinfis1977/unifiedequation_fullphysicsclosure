from __future__ import annotations

"""Closure-native analytic weak rate-kernel presets.

This module is the first explicit step beyond pack-derived `N_sig_sm` shapes.
It builds experiment/channel-dependent flux x sigma x efficiency x smearing
models from transparent analytic presets.

Important boundary:
- The spectral shape is closure-native and pack-independent.
- If the caller chooses `global_pack_total` normalization, only one global
  scale factor is borrowed from the pack total signal. No per-bin pack shape is
  reused.
"""

from dataclasses import dataclass
import math
from typing import Any

import numpy as np


@dataclass(frozen=True)
class ClosureNativeRatePreset:
    flux_peak_gev: float
    flux_sigma_gev: float
    xsec_scale: float
    xsec_power: float
    eff_const: float
    smear_sigma_gev: float
    exposure_preset: float
    provenance: str


def _gaussian(x: np.ndarray, mu: float, sigma: float) -> np.ndarray:
    sig = max(float(sigma), 1e-9)
    z = (np.asarray(x, dtype=float) - float(mu)) / sig
    return np.exp(-0.5 * z * z)


def _build_true_bins(E_lo: np.ndarray, E_hi: np.ndarray, subbins_per_reco: int) -> tuple[np.ndarray, np.ndarray]:
    true_lo: list[float] = []
    true_hi: list[float] = []
    n_sub = max(int(subbins_per_reco), 2)
    for lo, hi in zip(np.asarray(E_lo, dtype=float), np.asarray(E_hi, dtype=float)):
        edges = np.linspace(float(lo), float(hi), n_sub + 1, dtype=float)
        for j in range(n_sub):
            true_lo.append(float(edges[j]))
            true_hi.append(float(edges[j + 1]))
    return np.asarray(true_lo, dtype=float), np.asarray(true_hi, dtype=float)


def _make_dense_smearing(E_true_ctr: np.ndarray, E_rec_ctr: np.ndarray, sigma_gev: float) -> np.ndarray:
    sig = max(float(sigma_gev), 1e-6)
    n_true = len(E_true_ctr)
    n_rec = len(E_rec_ctr)
    M = np.zeros((n_rec, n_true), dtype=float)
    for j, et in enumerate(np.asarray(E_true_ctr, dtype=float)):
        w = np.exp(-0.5 * ((np.asarray(E_rec_ctr, dtype=float) - float(et)) / sig) ** 2)
        s = float(np.sum(w))
        M[:, j] = w / max(s, 1e-12)
    return M


def infer_closure_native_rate_preset(
    *,
    channel_name: str,
    channel_type: str,
    baseline_km: float,
    E_lo: np.ndarray,
    E_hi: np.ndarray,
) -> ClosureNativeRatePreset:
    name = str(channel_name).lower()
    ctype = str(channel_type).lower()
    e_lo = np.asarray(E_lo, dtype=float)
    e_hi = np.asarray(E_hi, dtype=float)
    e_ctr = 0.5 * (e_lo + e_hi)
    e_min = float(np.min(e_lo))
    e_max = float(np.max(e_hi))
    e_span = max(e_max - e_min, 1e-6)
    e_med = float(np.median(e_ctr))

    if "nova" in name and ctype == "appearance":
        return ClosureNativeRatePreset(
            flux_peak_gev=2.0,
            flux_sigma_gev=0.35,
            xsec_scale=1.6,
            xsec_power=1.0,
            eff_const=0.70,
            smear_sigma_gev=0.18,
            exposure_preset=1.0e5,
            provenance="paper_notes:NOvA_app synthetic weak dataset preset",
        )

    if "minos" in name and ctype == "disappearance":
        return ClosureNativeRatePreset(
            flux_peak_gev=3.2,
            flux_sigma_gev=1.7,
            xsec_scale=1.2,
            xsec_power=1.0,
            eff_const=0.88,
            smear_sigma_gev=0.45,
            exposure_preset=8.0e2,
            provenance="heuristic: broad MINOS disappearance beam preset",
        )

    if ctype == "appearance":
        return ClosureNativeRatePreset(
            flux_peak_gev=e_med,
            flux_sigma_gev=max(0.18 * e_span, 0.12),
            xsec_scale=1.4,
            xsec_power=1.0,
            eff_const=0.72,
            smear_sigma_gev=max(0.08 * e_span, 0.08),
            exposure_preset=2.0e3 if baseline_km > 500.0 else 8.0e4,
            provenance="generic appearance closure-native preset",
        )

    return ClosureNativeRatePreset(
        flux_peak_gev=max(e_med, 0.8),
        flux_sigma_gev=max(0.28 * e_span, 0.25),
        xsec_scale=1.1,
        xsec_power=1.0,
        eff_const=0.88,
        smear_sigma_gev=max(0.10 * e_span, 0.12),
        exposure_preset=8.0e2 if baseline_km > 500.0 else 2.0e5,
        provenance="generic disappearance closure-native preset",
    )


def build_closure_native_rate_kernel(
    *,
    channel_name: str,
    channel_type: str,
    baseline_km: float,
    E_lo: np.ndarray,
    E_hi: np.ndarray,
    reco_E_ctr: np.ndarray | None = None,
    true_subbins_per_reco: int = 7,
) -> tuple[dict[str, Any], ClosureNativeRatePreset]:
    preset = infer_closure_native_rate_preset(
        channel_name=channel_name,
        channel_type=channel_type,
        baseline_km=baseline_km,
        E_lo=E_lo,
        E_hi=E_hi,
    )

    e_lo = np.asarray(E_lo, dtype=float)
    e_hi = np.asarray(E_hi, dtype=float)
    e_rec = 0.5 * (e_lo + e_hi) if reco_E_ctr is None else np.asarray(reco_E_ctr, dtype=float)

    true_lo, true_hi = _build_true_bins(e_lo, e_hi, int(true_subbins_per_reco))
    true_ctr = 0.5 * (true_lo + true_hi)
    true_width = np.maximum(true_hi - true_lo, 1e-12)

    flux_raw = _gaussian(true_ctr, preset.flux_peak_gev, preset.flux_sigma_gev)
    flux_norm = float(np.sum(flux_raw * true_width))
    flux_density = flux_raw / max(flux_norm, 1e-12)

    sigma_true = preset.xsec_scale * np.power(np.clip(true_ctr, 0.05, None), preset.xsec_power)
    eff_true = np.full_like(true_ctr, preset.eff_const, dtype=float)
    smear = _make_dense_smearing(true_ctr, e_rec, preset.smear_sigma_gev)

    kernel = {
        "exposure": float(preset.exposure_preset),
        "n_steps": max(96, 16 * int(true_subbins_per_reco)),
        "tabular_coverage": "strict",
        "true_bins": {
            "E_lo": true_lo.tolist(),
            "E_hi": true_hi.tolist(),
        },
        "smear_rec_by_true": smear.tolist(),
        "flux_model": {
            "kind": "tabular",
            "E_lo": true_lo.tolist(),
            "E_hi": true_hi.tolist(),
            "y": flux_density.tolist(),
        },
        "sigma_model": {
            "kind": "tabular",
            "E_lo": true_lo.tolist(),
            "E_hi": true_hi.tolist(),
            "y": sigma_true.tolist(),
        },
        "eff_model": {
            "kind": "tabular",
            "E_lo": true_lo.tolist(),
            "E_hi": true_hi.tolist(),
            "y": eff_true.tolist(),
        },
        "closure_native_metadata": {
            "source": "weak_closure_native_rate_model_v1",
            "provenance": preset.provenance,
            "channel_name": str(channel_name),
            "channel_type": str(channel_type),
            "baseline_km": float(baseline_km),
            "true_subbins_per_reco": int(true_subbins_per_reco),
        },
    }
    return kernel, preset
