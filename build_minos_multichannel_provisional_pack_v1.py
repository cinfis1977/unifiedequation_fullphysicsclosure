#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np


def _ensure_repo_on_path() -> None:
    root = Path(__file__).resolve().parent
    integration_root = root / "integration_artifacts"
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    if str(integration_root) not in sys.path:
        sys.path.insert(0, str(integration_root))


_ensure_repo_on_path()

from weak_full_closure_core_v1_DROPIN import (  # noqa: E402
    MatterProfile,
    closure_environment_from_observable_profile,
    initial_substrate_from_observable_profile,
    observable_profile_from_mapping,
)
from weak_clean_math_hook_v1 import clean_config_from_profile  # noqa: E402
from weak_clean_observable_engine_v1 import (  # noqa: E402
    CleanChannelGeometry,
    clean_observable_profile_and_bridge_for_geometry,
)
from weak_closure_native_pack_runner_v2 import (  # noqa: E402
    _bin_averaged_probabilities,
    _build_oscillation_parameters,
    _build_sm_config,
)


def _infer_edges(centers: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    if centers.size < 1:
        raise ValueError("empty center grid")
    if centers.size == 1:
        w = 0.25 * max(float(centers[0]), 1.0)
        return np.asarray([max(float(centers[0]) - w, 0.0)]), np.asarray([float(centers[0]) + w])
    mids = 0.5 * (centers[:-1] + centers[1:])
    lo = np.empty_like(centers)
    hi = np.empty_like(centers)
    lo[1:] = mids
    hi[:-1] = mids
    first_w = max(mids[0] - centers[0], 1e-3)
    last_w = max(centers[-1] - mids[-1], 1e-3)
    lo[0] = max(centers[0] - first_w, 0.0)
    hi[-1] = centers[-1] + last_w
    return lo, hi


def _channel_geometry(channel_name: str, channel_type: str, is_antinu: bool, centers: np.ndarray, lo: np.ndarray, hi: np.ndarray) -> CleanChannelGeometry:
    mean_e = float(np.mean(centers))
    std_e = float(np.std(centers))
    frac_width = std_e / mean_e if mean_e > 0.0 else 0.0
    return CleanChannelGeometry(
        channel=str(channel_name),
        channel_type=str(channel_type),
        baseline_km=735.0,
        is_antinu=bool(is_antinu),
        mean_E=mean_e,
        std_E=std_e,
        frac_width=float(frac_width),
        support_lo=float(np.min(lo)),
        support_hi=float(np.max(hi)),
    )


def _provisional_n_noosc(
    *,
    geometry: CleanChannelGeometry,
    centers: np.ndarray,
    lo: np.ndarray,
    hi: np.ndarray,
    mu_sm_total: np.ndarray,
    dm31_eV2: float,
    rho: float,
    ye: float,
) -> np.ndarray:
    class _Args:
        pass

    args = _Args()
    args.theta12_deg = 33.44
    args.theta13_deg = 8.57
    args.theta23_deg = 47.8695852386334
    args.delta_cp_deg = -85.94366926962348
    args.dm21_eV2 = 7.53e-5
    args.dm31_eV2 = float(dm31_eV2)

    osc = _build_oscillation_parameters(args)
    profile_map, _, exact_bridge = clean_observable_profile_and_bridge_for_geometry(
        geometry,
        dm31_ref_eV2=float(dm31_eV2),
        matter_density_gcc=float(rho),
        electron_fraction=float(ye),
        transport_mode="strict_cycle",
    )

    profile = observable_profile_from_mapping(profile_map)
    matter = MatterProfile(density_gcc=float(rho), electron_fraction=float(ye))
    cfg_geo = clean_config_from_profile(
        profile,
        osc=osc,
        matter=matter,
        baseline_km=float(geometry.baseline_km),
        exact_bridge=exact_bridge,
    )
    cfg_sm = _build_sm_config(cfg_geo)
    empty_profile = observable_profile_from_mapping({})
    env_empty = closure_environment_from_observable_profile(empty_profile, baseline_km=float(geometry.baseline_km))
    x0_empty = initial_substrate_from_observable_profile(empty_profile)
    zeros = np.zeros_like(mu_sm_total, dtype=float)
    p_sm = np.zeros_like(mu_sm_total, dtype=float)
    for i in range(len(centers)):
        p_sm[i], _ = _bin_averaged_probabilities(
            E_lo=float(lo[i]),
            E_hi=float(hi[i]),
            L_km=float(geometry.baseline_km),
            channel_type=str(geometry.channel_type),
            cfg_geo=cfg_sm,
            cfg_sm=cfg_sm,
            env_geo=env_empty,
            x0=x0_empty,
            true_energy_substeps=5,
            steps=24,
        )
    return np.clip(mu_sm_total / np.maximum(p_sm, 1e-9), 0.0, None)


def main() -> int:
    ap = argparse.ArgumentParser(description="Build a richer provisional multi-channel MINOS pack from sibling spectral-pull output.")
    ap.add_argument("--input_csv", default=r"C:\Dropbox\projects\new_master_equation_with_gauge_structure_test\spectral_pull_output\minos_bins_sm.csv")
    ap.add_argument("--output_json", default="minos_channels_multichannel_provisional_v1.json")
    ap.add_argument("--rho", type=float, default=2.8)
    ap.add_argument("--Ye", type=float, default=0.5)
    ap.add_argument("--dm31_eV2", type=float, default=2.50e-3)
    args = ap.parse_args()

    rows: list[dict[str, str]] = []
    with open(args.input_csv, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        rows.extend(reader)

    grouped: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        grouped.setdefault(str(row["channel"]), []).append(row)

    channels_out: list[dict[str, object]] = []
    for channel_name, grows in grouped.items():
        grows = sorted(grows, key=lambda r: float(r["E_ctr"]))
        channel_type = str(grows[0]["type"])
        is_antinu = "RHC" in channel_name.upper()
        centers = np.asarray([float(r["E_ctr"]) for r in grows], dtype=float)
        obs = np.asarray([float(r["N_obs"]) for r in grows], dtype=float)
        mu_sm_total = np.asarray([float(r["N_pred_SM"]) for r in grows], dtype=float)
        lo, hi = _infer_edges(centers)
        geometry = _channel_geometry(channel_name, channel_type, is_antinu, centers, lo, hi)
        n_noosc = _provisional_n_noosc(
            geometry=geometry,
            centers=centers,
            lo=lo,
            hi=hi,
            mu_sm_total=mu_sm_total,
            dm31_eV2=float(args.dm31_eV2),
            rho=float(args.rho),
            ye=float(args.Ye),
        )

        channels_out.append(
            {
                "name": channel_name,
                "type": channel_type,
                "is_antinu": bool(is_antinu),
                "baseline_km": 735.0,
                "bins": {
                    "E_lo": [float(x) for x in lo],
                    "E_hi": [float(x) for x in hi],
                    "E_ctr": [float(x) for x in centers],
                    "N_obs": [float(x) for x in obs],
                    "N_sig_sm": [float(x) for x in mu_sm_total],
                    "N_bkg_sm": [float(x) for x in np.zeros_like(mu_sm_total)],
                    "N_noosc": [float(x) for x in n_noosc],
                    "N_sig_noosc": [float(x) for x in n_noosc],
                },
                "provisional_note": "Built from sibling spectral_pull_output/minos_bins_sm.csv. Uses N_pred_SM as total SM signal and reconstructs N_noosc via standard SM de-oscillation. Background decomposition unavailable in source and therefore set to zero.",
            }
        )

    out = {
        "meta": {
            "experiment": "MINOS+",
            "baseline_km": 735.0,
            "matter_density_g_cm3": float(args.rho),
            "source": str(args.input_csv),
            "closure_status": "provisional_multichannel_rate_pack",
        },
        "channels": channels_out,
    }

    out_path = Path(args.output_json)
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print(out_path)
    print(f"channels={len(channels_out)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
