from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


NOVA_BASELINE_KM = 810.0
DEFAULT_MATTER = {
    "density_gcm3": 2.8,
    "Ye": 0.5,
}


def _to_float_list(series: pd.Series) -> list[float]:
    return [float(v) for v in series.to_numpy(dtype=float)]


def build_pack_from_csv(csv_path: Path) -> dict:
    df = pd.read_csv(csv_path)
    required = ["E_lo", "E_hi", "E_ctr", "N_obs", "N_total_pred", "N_signal_pred"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    e_lo = _to_float_list(df["E_lo"])
    e_hi = _to_float_list(df["E_hi"])
    e_ctr = _to_float_list(df["E_ctr"])
    n_obs = _to_float_list(df["N_obs"])
    n_tot = df["N_total_pred"].to_numpy(dtype=float)
    n_sig = df["N_signal_pred"].to_numpy(dtype=float)
    n_bkg = (n_tot - n_sig).tolist()

    components: dict[str, list[float]] = {}
    for col in df.columns:
        if col.endswith("_bkg"):
            components[col] = _to_float_list(df[col])

    return {
        "experiment": "NOvA_2020_release_official_csv_app_only",
        "meta": {
            "baseline_km": NOVA_BASELINE_KM,
            "matter_default": dict(DEFAULT_MATTER),
            "source": str(csv_path),
            "note": "Official extracted NOvA appearance CSV mapped to a single-channel weak pack.",
        },
        "channels": [
            {
                "name": "NOvA_app_FHC",
                "type": "appearance",
                "beam_mode": "FHC",
                "is_antinu": False,
                "baseline_km": NOVA_BASELINE_KM,
                "matter": dict(DEFAULT_MATTER),
                "bins": {
                    "E_lo": e_lo,
                    "E_hi": e_hi,
                    "E_ctr": e_ctr,
                    "N_obs": n_obs,
                    "N_sig_sm": [float(v) for v in n_sig],
                    "N_bkg_sm": [float(v) for v in n_bkg],
                    "N_tot_sm": [float(v) for v in n_tot],
                },
                "components": components,
            }
        ],
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Build a single-channel NOvA official appearance pack from extracted CSV.")
    ap.add_argument("--csv", required=True, help="Path to NOvA_app_FHC_nue.csv")
    ap.add_argument("--out", required=True, help="Output JSON pack path")
    args = ap.parse_args()

    csv_path = Path(args.csv)
    out_path = Path(args.out)
    pack = build_pack_from_csv(csv_path)
    if out_path.parent:
        out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(pack, f, indent=2)
    print(f"[DONE] wrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
