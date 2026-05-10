from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from build_weak_observable_profile_from_pack_v1 import (  # noqa: F401
    _channel_spectral_metrics,
    _mean_profile,
)
from weak_substrate_observable_engine_v1 import substrate_observable_profile_from_metrics


def build_profile_book(*, pack_paths: list[Path], dm31_ref_eV2: float) -> tuple[dict[str, Any], dict[str, Any]]:
    channel_profiles: dict[str, dict[str, float]] = {}
    channel_metrics: dict[str, dict[str, Any]] = {}
    channel_diagnostics: dict[str, dict[str, Any]] = {}
    type_buckets: dict[str, list[dict[str, float]]] = {}
    all_profiles: list[dict[str, float]] = []
    source_packs: list[str] = []

    for pack_path in pack_paths:
        with pack_path.open("r", encoding="utf-8") as f:
            pack = json.load(f)
        source_packs.append(str(pack_path))
        for channel in pack.get("channels", []):
            metrics = _channel_spectral_metrics(pack, channel)
            profile, diagnostics = substrate_observable_profile_from_metrics(metrics, dm31_ref_eV2=dm31_ref_eV2)
            channel_profiles[metrics.channel] = profile
            channel_metrics[metrics.channel] = {
                k: (float(v) if isinstance(v, (int, float)) else v)
                for k, v in vars(metrics).items()
            }
            channel_diagnostics[metrics.channel] = {
                k: v for k, v in vars(diagnostics).items()
            }
            type_buckets.setdefault(metrics.channel_type, []).append(profile)
            all_profiles.append(profile)

    profile_book = {
        "meta": {
            "description": (
                "Substrate-derived observable-native weak profile built from explicit-rate or explicit-noosc pack sources. "
                "This uses a route-family edge/mixed/bulk engine instead of direct spectral-moment-to-observable formulas."
            ),
            "source_packs": source_packs,
            "dm31_ref_eV2": float(dm31_ref_eV2),
            "notes": [
                "Metrics are extracted from explicit rate_kernel or explicit no-oscillation signal sources.",
                "Observables are derived through a 3-route substrate engine: edge_coherent, mixed_bridge, bulk_return.",
                "Delta and Lambda come from delay/lock mean-variance structure; Omega comes from oriented holonomy sum; phi_gate comes from route gate phases.",
                "Does not use historical weak knob translation.",
            ],
        },
        "default": _mean_profile(all_profiles),
        "types": {ctype: _mean_profile(profiles) for ctype, profiles in sorted(type_buckets.items())},
        "channels": channel_profiles,
    }
    summary = {
        "meta": profile_book["meta"],
        "channels": {
            name: {
                "metrics": channel_metrics[name],
                "diagnostics": channel_diagnostics[name],
                "profile": channel_profiles[name],
            }
            for name in sorted(channel_profiles)
        },
    }
    return profile_book, summary


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Build a substrate-derived weak observable profile from explicit-rate or explicit-noosc packs."
    )
    ap.add_argument(
        "--packs",
        nargs="+",
        required=True,
        help="Input pack JSON files. Channels must provide rate_kernel, N_noosc/N_sig_noosc, or rate_model.",
    )
    ap.add_argument("--out", default="weak_observable_profile_from_pack_v2.json")
    ap.add_argument("--summary", default="weak_observable_profile_from_pack_v2_summary.json")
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
