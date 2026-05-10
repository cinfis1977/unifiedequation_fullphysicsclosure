from __future__ import annotations

import argparse
import copy
import json
from pathlib import Path

import numpy as np

from weak_full_closure_core_v1_DROPIN import (
    MatterProfile,
    OscillationParameters,
    closure_config_from_observable_profile,
    closure_environment_from_observable_profile,
    initial_substrate_from_observable_profile,
    observable_profile_from_mapping,
    propagate_weak_closure,
    pure_flavor_density,
)


def _default_oscillation_parameters() -> OscillationParameters:
    return OscillationParameters(
        theta12=np.deg2rad(33.44),
        theta13=np.deg2rad(8.57),
        theta23=np.deg2rad(np.degrees(np.arcsin(np.sqrt(0.55)))),
        delta_cp=np.deg2rad(-85.94366926962348),
        dm21=7.53e-5,
        dm31=2.50e-3,
    )


def _midpoint_grid(E_lo: float, E_hi: float, n: int) -> np.ndarray:
    n = max(int(n), 3)
    width = float(E_hi) - float(E_lo)
    step = width / float(n)
    return float(E_lo) + (np.arange(n, dtype=float) + 0.5) * step


def _probability_for_channel(result, channel_type: str) -> float:
    probs = result.probabilities()[-1]
    if channel_type == "appearance":
        return float(np.clip(probs[0], 0.0, 1.0))
    if channel_type == "disappearance":
        return float(np.clip(probs[1], 0.0, 1.0))
    raise ValueError(f"Unsupported channel type: {channel_type!r}")


def _sm_probability(
    *,
    energy_gev: float,
    L_km: float,
    channel_type: str,
    matter_density: float,
    Ye: float,
    steps: int,
) -> float:
    zero_profile = observable_profile_from_mapping({})
    cfg = closure_config_from_observable_profile(
        zero_profile,
        osc=_default_oscillation_parameters(),
        matter=MatterProfile(density_gcc=float(matter_density), electron_fraction=float(Ye)),
        baseline_km=float(L_km),
    )
    env = closure_environment_from_observable_profile(zero_profile, baseline_km=float(L_km))
    rho0 = pure_flavor_density(1)
    L_grid = np.linspace(0.0, float(L_km), int(steps) + 1, dtype=float)
    res = propagate_weak_closure(
        energy_gev=float(energy_gev),
        L_grid=L_grid,
        cfg=cfg,
        x0=initial_substrate_from_observable_profile(zero_profile),
        rho0=rho0,
        env=env,
    )
    return _probability_for_channel(res, channel_type)


def _bin_averaged_p_sm(
    *,
    E_lo: float,
    E_hi: float,
    L_km: float,
    channel_type: str,
    matter_density: float,
    Ye: float,
    true_energy_substeps: int,
    steps: int,
) -> float:
    E_true = _midpoint_grid(float(E_lo), float(E_hi), int(true_energy_substeps))
    vals = [
        _sm_probability(
            energy_gev=float(e),
            L_km=float(L_km),
            channel_type=str(channel_type),
            matter_density=float(matter_density),
            Ye=float(Ye),
            steps=int(steps),
        )
        for e in E_true
    ]
    return float(np.mean(vals))


def _build_bootstrap_rate_kernel(
    *,
    E_lo: np.ndarray,
    E_hi: np.ndarray,
    N_noosc_eff: np.ndarray,
    true_subbins_per_reco: int,
) -> dict[str, object]:
    true_lo: list[float] = []
    true_hi: list[float] = []
    flux_y: list[float] = []
    row_idx: list[int] = []
    col_idx: list[int] = []
    val: list[float] = []

    n_sub = max(int(true_subbins_per_reco), 2)
    col = 0
    for i in range(len(E_lo)):
        lo = float(E_lo[i])
        hi = float(E_hi[i])
        width = max(hi - lo, 1e-12)
        density = float(N_noosc_eff[i]) / width
        edges = np.linspace(lo, hi, n_sub + 1, dtype=float)
        for j in range(n_sub):
            true_lo.append(float(edges[j]))
            true_hi.append(float(edges[j + 1]))
            flux_y.append(density)
            row_idx.append(int(i))
            col_idx.append(int(col))
            val.append(1.0)
            col += 1

    return {
        "exposure": 1.0,
        "n_steps": max(64, 8 * n_sub),
        "tabular_coverage": "strict",
        "true_bins": {
            "E_lo": true_lo,
            "E_hi": true_hi,
        },
        "smear_sparse": {
            "format": "coo",
            "n_rec": int(len(E_lo)),
            "n_true": int(len(true_lo)),
            "row_idx": row_idx,
            "col_idx": col_idx,
            "val": val,
        },
        "flux_model": {
            "kind": "hist",
            "E_lo": true_lo,
            "E_hi": true_hi,
            "y": flux_y,
        },
        "sigma_model": {"kind": "const", "value": 1.0},
        "eff_model": {"kind": "const", "value": 1.0},
    }


def build_pack(
    *,
    source_pack: dict,
    true_subbins_per_reco: int,
    true_energy_substeps: int,
    steps: int,
) -> dict:
    out = copy.deepcopy(source_pack)
    meta = out.setdefault("meta", {})
    notes = meta.setdefault("notes", [])
    if isinstance(notes, list):
        notes.append(
            "appearance channels enriched with explicit bootstrap rate_kernel using SM closure P_sm to infer N_noosc_eff; disappearance channels kept as provided."
        )

    base_L = float(meta.get("baseline_km", 810.0))
    base_matter = meta.get("matter_default", {}) if isinstance(meta.get("matter_default"), dict) else {}
    base_density = float(base_matter.get("density_gcm3", 2.8))
    base_Ye = float(base_matter.get("Ye", 0.5))

    for ch in out.get("channels", []):
        bins = ch.get("bins", {})
        has_explicit = any(k in bins for k in ("N_noosc", "N_sig_noosc")) or ("rate_kernel" in ch)
        if has_explicit:
            continue
        E_lo = np.asarray(bins.get("E_lo", []), dtype=float)
        E_hi = np.asarray(bins.get("E_hi", []), dtype=float)
        N_sig_sm = np.asarray(bins.get("N_sig_sm", []), dtype=float)
        if E_lo.size < 1 or E_lo.shape != E_hi.shape or E_lo.shape != N_sig_sm.shape:
            raise ValueError(f"Invalid bin arrays for channel {ch.get('name', '?')}")

        L_km = float(ch.get("baseline_km", base_L))
        matter = ch.get("matter", {}) if isinstance(ch.get("matter"), dict) else {}
        density = float(matter.get("density_gcm3", base_density))
        Ye = float(matter.get("Ye", base_Ye))
        ctype = str(ch["type"])

        p_sm = np.array(
            [
                _bin_averaged_p_sm(
                    E_lo=float(E_lo[i]),
                    E_hi=float(E_hi[i]),
                    L_km=L_km,
                    channel_type=ctype,
                    matter_density=density,
                    Ye=Ye,
                    true_energy_substeps=int(true_energy_substeps),
                    steps=int(steps),
                )
                for i in range(len(E_lo))
            ],
            dtype=float,
        )
        n_noosc_eff = np.where(p_sm > 1e-9, N_sig_sm / p_sm, 0.0)
        n_noosc_eff = np.maximum(n_noosc_eff, 0.0)
        ch["rate_kernel"] = _build_bootstrap_rate_kernel(
            E_lo=E_lo,
            E_hi=E_hi,
            N_noosc_eff=n_noosc_eff,
            true_subbins_per_reco=int(true_subbins_per_reco),
        )
        ch["bootstrap_rate_kernel_metadata"] = {
            "source": "build_nova_official_merged_explicit_pack_v1",
            "meaning": "appearance-channel no-oscillation exposure inferred from pack N_sig_sm and SM closure P_sm",
            "true_energy_substeps": int(true_energy_substeps),
            "steps": int(steps),
        }
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="Add explicit bootstrap rate kernels to official merged NOvA appearance channels.")
    ap.add_argument("--source_pack", default="nova_channels_official_merged_v1.json")
    ap.add_argument("--out", default="nova_channels_official_merged_explicit_v1.json")
    ap.add_argument("--true_subbins_per_reco", type=int, default=7)
    ap.add_argument("--true_energy_substeps", type=int, default=5)
    ap.add_argument("--steps", type=int, default=240)
    args = ap.parse_args()

    with Path(args.source_pack).open("r", encoding="utf-8") as f:
        source_pack = json.load(f)

    out_pack = build_pack(
        source_pack=source_pack,
        true_subbins_per_reco=int(args.true_subbins_per_reco),
        true_energy_substeps=int(args.true_energy_substeps),
        steps=int(args.steps),
    )
    out_path = Path(args.out)
    if out_path.parent:
        out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(out_pack, f, indent=2)
    print(f"[DONE] wrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
