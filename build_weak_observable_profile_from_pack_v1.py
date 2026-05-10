from __future__ import annotations

import argparse
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
import sys
from typing import Any

import numpy as np


def _ensure_mastereq_on_path() -> None:
    root = Path(__file__).resolve().parent
    integration_root = root / "integration_artifacts"
    if str(integration_root) not in sys.path:
        sys.path.insert(0, str(integration_root))


_ensure_mastereq_on_path()

from mastereq.weak_rate_kernel import (  # noqa: E402
    COOSmearing,
    DenseSmearing,
    eff_fn,
    flux_fn,
    integrate_bin_trapz,
    parse_rate_kernel,
    sigma_fn,
)
from mastereq.weak_rate_model import compute_sig_sm_from_pack_rate_model  # noqa: E402


@dataclass(frozen=True)
class ChannelSpectralMetrics:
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


def _channel_baseline_km(pack: dict[str, Any], channel: dict[str, Any]) -> float:
    return float(channel.get("baseline_km", pack.get("meta", {}).get("baseline_km", 0.0)))


def _true_spectrum_from_rate_kernel(channel: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, float, str, float]:
    reco_bin_count = len(channel.get("bins", {}).get("E_lo", []))
    rk = parse_rate_kernel(channel, reco_bin_count=reco_bin_count)
    if rk is None:
        raise ValueError("channel has no explicit rate_kernel")

    f_flux = flux_fn(rk.flux_model)
    f_sigma = sigma_fn(rk.sigma_model)
    f_eff = eff_fn(rk.eff_model)
    E_lo = np.asarray(rk.true_E_lo, dtype=float)
    E_hi = np.asarray(rk.true_E_hi, dtype=float)
    E_ctr = 0.5 * (E_lo + E_hi)
    weights = np.zeros_like(E_ctr, dtype=float)
    for i in range(len(E_ctr)):
        weights[i] = float(rk.exposure) * integrate_bin_trapz(
            lambda E: f_flux(E) * f_sigma(E) * f_eff(E),
            float(E_lo[i]),
            float(E_hi[i]),
            n=int(rk.n_steps),
        )
    resolution_frac = _resolution_fraction_from_smearing(
        smear=rk.smear,
        true_E_ctr=E_ctr,
        reco_E_ctr=0.5
        * (
            np.asarray(channel["bins"]["E_lo"], dtype=float)
            + np.asarray(channel["bins"]["E_hi"], dtype=float)
        ),
        weights=weights,
    )
    return E_ctr, weights, resolution_frac, "rate_kernel_true", float(np.sum(weights))


def _resolution_fraction_from_smearing(
    *,
    smear: DenseSmearing | COOSmearing,
    true_E_ctr: np.ndarray,
    reco_E_ctr: np.ndarray,
    weights: np.ndarray,
) -> float:
    true_E_ctr = np.asarray(true_E_ctr, dtype=float)
    reco_E_ctr = np.asarray(reco_E_ctr, dtype=float)
    weights = np.asarray(weights, dtype=float)
    wsum = float(np.sum(weights))
    if wsum <= 0.0:
        return 0.0
    w = weights / wsum

    if isinstance(smear, DenseSmearing):
        S = np.asarray(smear.S, dtype=float)
        var = np.sum(S * (reco_E_ctr[:, None] - true_E_ctr[None, :]) ** 2, axis=0)
    elif isinstance(smear, COOSmearing):
        var = np.zeros_like(true_E_ctr, dtype=float)
        for row, col, val in zip(smear.row_idx, smear.col_idx, smear.val):
            diff = float(reco_E_ctr[int(row)] - true_E_ctr[int(col)])
            var[int(col)] += float(val) * diff * diff
    else:
        return 0.0

    rms = float(np.sqrt(np.sum(w * np.maximum(var, 0.0))))
    mean_E = float(np.sum(w * true_E_ctr))
    if mean_E <= 0.0:
        return 0.0
    return rms / mean_E


def _spectrum_from_explicit_signal(channel: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, float, str, float]:
    bins = channel.get("bins", {})
    E_lo = np.asarray(bins.get("E_lo", []), dtype=float)
    E_hi = np.asarray(bins.get("E_hi", []), dtype=float)
    if E_lo.size < 1 or E_lo.shape != E_hi.shape:
        raise ValueError("channel bins missing E_lo/E_hi")
    E_ctr = 0.5 * (E_lo + E_hi)

    if "N_sig_noosc" in bins:
        weights = np.asarray(bins["N_sig_noosc"], dtype=float)
        return E_ctr, weights, 0.0, "bins.N_sig_noosc", float(np.sum(weights))
    if "N_noosc" in bins:
        weights = np.asarray(bins["N_noosc"], dtype=float)
        return E_ctr, weights, 0.0, "bins.N_noosc", float(np.sum(weights))

    try:
        weights = compute_sig_sm_from_pack_rate_model(channel=channel, E_lo=E_lo, E_hi=E_hi)
    except ValueError as exc:
        raise ValueError("channel has no explicit signal source for observable build") from exc
    return E_ctr, np.asarray(weights, dtype=float), 0.0, "channel.rate_model", float(np.sum(weights))


def _channel_spectral_metrics(pack: dict[str, Any], channel: dict[str, Any]) -> ChannelSpectralMetrics:
    if channel.get("rate_kernel") is not None:
        E_ctr, weights, resolution_frac, source_mode, total_weight = _true_spectrum_from_rate_kernel(channel)
    else:
        E_ctr, weights, resolution_frac, source_mode, total_weight = _spectrum_from_explicit_signal(channel)

    weights = np.asarray(weights, dtype=float)
    E_ctr = np.asarray(E_ctr, dtype=float)
    if weights.shape != E_ctr.shape:
        raise ValueError(f"weight grid mismatch for channel {channel.get('name', '?')}")
    weights = np.maximum(weights, 0.0)
    if float(np.sum(weights)) <= 0.0:
        raise ValueError(f"non-positive signal support for channel {channel.get('name', '?')}")

    w = weights / float(np.sum(weights))
    mean_E = float(np.sum(w * E_ctr))
    centered = E_ctr - mean_E
    var_E = float(np.sum(w * centered * centered))
    std_E = float(np.sqrt(max(var_E, 0.0)))
    frac_width = std_E / mean_E if mean_E > 0.0 else 0.0
    if std_E > 0.0:
        skew = float(np.sum(w * (centered / std_E) ** 3))
    else:
        skew = 0.0

    return ChannelSpectralMetrics(
        channel=str(channel["name"]),
        channel_type=str(channel["type"]),
        baseline_km=_channel_baseline_km(pack, channel),
        is_antinu=bool(channel.get("is_antinu", False)),
        mean_E=mean_E,
        std_E=std_E,
        frac_width=frac_width,
        skewness=skew,
        resolution_frac=float(resolution_frac),
        support_lo=float(np.min(E_ctr)),
        support_hi=float(np.max(E_ctr)),
        total_weight=float(total_weight),
        source_mode=source_mode,
    )


def _clip(x: float, lo: float, hi: float) -> float:
    return float(min(max(x, lo), hi))


def _profile_from_metrics(m: ChannelSpectralMetrics, *, dm31_ref_eV2: float) -> dict[str, float]:
    phase31 = 1.267 * abs(float(dm31_ref_eV2)) * float(m.baseline_km) / max(float(m.mean_E), 1e-9)
    phase_amp = math.tanh(max(phase31, 0.0))
    anti_sign = -1.0 if m.is_antinu else 1.0
    app_boost = 1.0 if m.channel_type == "appearance" else 0.7
    skew_mag = min(abs(float(m.skewness)), 1.5)
    frac_width = max(float(m.frac_width), 0.0)
    resolution = max(float(m.resolution_frac), 0.0)

    delta_mean = -4.0e-4 * app_boost * phase_amp * (0.75 + 0.5 * frac_width)
    delta_var = 4.0e-5 + 1.6e-4 * (frac_width * frac_width + 0.5 * resolution * resolution)
    lambda_mean = 2.5e-4 / (1.0 + 2.5 * frac_width + resolution)
    lambda_var = 3.0e-5 + 1.2e-4 * (frac_width + resolution)
    omega_even = 3.5e-4 * phase_amp * (1.0 + 0.2 * app_boost)
    omega_odd = anti_sign * 2.2e-4 * phase_amp * (0.35 + skew_mag)
    phi_gate = 1.0e-4 + 1.8e-4 * skew_mag + 1.2e-4 * resolution
    drive_frequency = math.pi / max(float(m.baseline_km), 1.0)
    drive_phase = 0.5 * math.pi * float(np.sign(m.skewness))
    drive_width_km = _clip(0.14 * float(m.baseline_km) * (1.0 + 0.5 * frac_width + resolution), 40.0, 180.0)
    phi0 = 0.08 * anti_sign * phase_amp
    chi0 = 0.04 * math.tanh(float(m.skewness))
    xi0 = _clip(1.0 - 0.2 * frac_width - 0.1 * resolution, 0.85, 1.05)

    return {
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


def _mean_profile(profiles: list[dict[str, float]]) -> dict[str, float]:
    if not profiles:
        return {}
    keys = sorted({k for p in profiles for k in p})
    out: dict[str, float] = {}
    for key in keys:
        vals = [float(p[key]) for p in profiles if key in p]
        out[key] = float(np.mean(vals))
    return out


def build_profile_book(*, pack_paths: list[Path], dm31_ref_eV2: float) -> tuple[dict[str, Any], dict[str, Any]]:
    channel_profiles: dict[str, dict[str, float]] = {}
    channel_metrics: dict[str, dict[str, Any]] = {}
    type_buckets: dict[str, list[dict[str, float]]] = {}
    all_profiles: list[dict[str, float]] = []
    source_packs: list[str] = []

    for pack_path in pack_paths:
        with pack_path.open("r", encoding="utf-8") as f:
            pack = json.load(f)
        source_packs.append(str(pack_path))
        for channel in pack.get("channels", []):
            metrics = _channel_spectral_metrics(pack, channel)
            profile = _profile_from_metrics(metrics, dm31_ref_eV2=dm31_ref_eV2)
            channel_profiles[metrics.channel] = profile
            channel_metrics[metrics.channel] = asdict(metrics)
            type_buckets.setdefault(metrics.channel_type, []).append(profile)
            all_profiles.append(profile)

    profile_book = {
        "meta": {
            "description": (
                "Data-informed observable-native weak profile built from explicit-rate or explicit-noosc pack sources. "
                "This is a spectral-moment heuristic, not a validated first-principles closure proof."
            ),
            "source_packs": source_packs,
            "dm31_ref_eV2": float(dm31_ref_eV2),
            "notes": [
                "Uses explicit rate_kernel true-spectrum moments when available.",
                "Falls back to explicit N_sig_noosc/N_noosc or channel.rate_model when rate_kernel is absent.",
                "Does not use historical weak knob translation.",
            ],
        },
        "default": _mean_profile(all_profiles),
        "types": {ctype: _mean_profile(profiles) for ctype, profiles in sorted(type_buckets.items())},
        "channels": channel_profiles,
    }
    summary = {
        "meta": profile_book["meta"],
        "channels": channel_metrics,
    }
    return profile_book, summary


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Build a data-informed weak observable profile from explicit-rate or explicit-noosc packs."
    )
    ap.add_argument(
        "--packs",
        nargs="+",
        required=True,
        help="Input pack JSON files. Channels must provide rate_kernel, N_noosc/N_sig_noosc, or rate_model.",
    )
    ap.add_argument("--out", default="weak_observable_profile_from_pack_v1.json")
    ap.add_argument("--summary", default="weak_observable_profile_from_pack_v1_summary.json")
    ap.add_argument("--dm31_ref_eV2", type=float, default=2.50e-3)
    args = ap.parse_args()

    pack_paths = [Path(p) for p in args.packs]
    profile_book, summary = build_profile_book(pack_paths=pack_paths, dm31_ref_eV2=float(args.dm31_ref_eV2))

    out_path = Path(args.out)
    summary_path = Path(args.summary)
    if out_path.parent:
        out_path.parent.mkdir(parents=True, exist_ok=True)
    if summary_path.parent:
        summary_path.parent.mkdir(parents=True, exist_ok=True)

    with out_path.open("w", encoding="utf-8") as f:
        json.dump(profile_book, f, indent=2)
    with summary_path.open("w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"[DONE] wrote {out_path}")
    print(f"[DONE] wrote {summary_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
