from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from build_weak_observable_profile_from_pack_v2 import build_profile_book as build_profile_book_v2


def _zero_lambda_fields(profile_book: dict[str, Any]) -> dict[str, Any]:
    out = json.loads(json.dumps(profile_book))

    def zap(m: dict[str, Any]) -> None:
        if "lambda_mean" in m:
            m["lambda_mean"] = 0.0
        if "lambda_var" in m:
            m["lambda_var"] = 0.0

    zap(out.get("default", {}))
    for m in out.get("types", {}).values():
        if isinstance(m, dict):
            zap(m)
    for m in out.get("channels", {}).values():
        if isinstance(m, dict):
            zap(m)

    meta = out.setdefault("meta", {})
    notes = meta.setdefault("notes", [])
    if isinstance(notes, list):
        notes.append("v3 minimal core lock: lambda_mean=lambda_var=0.0 (Lambda moved to extension-only status).")
    meta["minimal_core"] = ["Delta", "Omega", "phi_gate"]
    meta["extension_only"] = ["Lambda"]
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="Build substrate-derived weak observable profile v3 with lambda removed from the minimal core.")
    ap.add_argument("--packs", nargs="+", required=True)
    ap.add_argument("--out", default="weak_observable_profile_from_pack_v3.json")
    ap.add_argument("--summary", default="weak_observable_profile_from_pack_v3_summary.json")
    ap.add_argument("--dm31_ref_eV2", type=float, default=2.50e-3)
    args = ap.parse_args()

    pack_paths = [Path(p) for p in args.packs]
    profile_book, summary = build_profile_book_v2(pack_paths=pack_paths, dm31_ref_eV2=float(args.dm31_ref_eV2))
    profile_book = _zero_lambda_fields(profile_book)

    summary_meta = summary.setdefault("meta", {})
    notes = summary_meta.setdefault("notes", [])
    if isinstance(notes, list):
        notes.append("v3 summary corresponds to a lambda-free minimal-core export.")
    summary_meta["minimal_core"] = ["Delta", "Omega", "phi_gate"]
    summary_meta["extension_only"] = ["Lambda"]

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
