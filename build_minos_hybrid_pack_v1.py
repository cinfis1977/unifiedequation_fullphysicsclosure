#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser(description="Build a hybrid MINOS pack: keep current explicit dis_FHC and add provisional extra channels.")
    ap.add_argument("--base_pack", default="minos_channels_explicit_noosc_v1.json")
    ap.add_argument("--provisional_pack", default="minos_channels_multichannel_provisional_v1.json")
    ap.add_argument("--output_json", default="minos_channels_hybrid_v1.json")
    args = ap.parse_args()

    with Path(args.base_pack).open("r", encoding="utf-8") as f:
        base = json.load(f)
    with Path(args.provisional_pack).open("r", encoding="utf-8") as f:
        provisional = json.load(f)

    base_channels = {str(ch["name"]): ch for ch in base["channels"]}
    prov_channels = {str(ch["name"]): ch for ch in provisional["channels"]}

    out_channels = []
    if "MINOS_dis_FHC" in base_channels:
        ch = dict(base_channels["MINOS_dis_FHC"])
        ch["hybrid_source_note"] = "Kept from current explicit-noosc MINOS pack."
        out_channels.append(ch)

    for name in ["MINOS_app_FHC", "MINOS_app_RHC", "MINOS_dis_RHC"]:
        if name in prov_channels:
            ch = dict(prov_channels[name])
            ch["hybrid_source_note"] = "Imported from provisional multi-channel sibling spectral-pull pack."
            out_channels.append(ch)

    out = {
        "meta": {
            "experiment": "MINOS+",
            "baseline_km": float(base.get("meta", {}).get("baseline_km", 735.0)),
            "matter_density_g_cm3": float(base.get("meta", {}).get("matter_density_g_cm3", 2.8)),
            "source": "hybrid(current explicit dis_FHC + provisional sibling app/RHC/dis_RHC)",
            "closure_status": "hybrid_rate_pack",
        },
        "channels": out_channels,
    }

    with Path(args.output_json).open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print(Path(args.output_json).resolve())
    print(f"channels={len(out_channels)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
