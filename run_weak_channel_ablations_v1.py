from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any


_FLOAT_RE = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"


def _load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)


def _dump_json(path: Path, obj: dict[str, Any]) -> None:
    if path.parent:
        path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2)


def _zero_fields(profile: dict[str, Any], fields: list[str]) -> dict[str, Any]:
    out = json.loads(json.dumps(profile))

    def apply_mapping(m: dict[str, Any]) -> None:
        for field in fields:
            if field in m:
                m[field] = 0.0

    apply_mapping(out.get("default", {}))
    for m in out.get("types", {}).values():
        if isinstance(m, dict):
            apply_mapping(m)
    for m in out.get("channels", {}).values():
        if isinstance(m, dict):
            apply_mapping(m)
    return out


def _variant_profile(base: dict[str, Any], variant: str) -> dict[str, Any]:
    if variant == "baseline":
        return json.loads(json.dumps(base))
    if variant == "no_delta":
        return _zero_fields(base, ["delta_mean", "delta_var"])
    if variant == "no_lambda":
        return _zero_fields(base, ["lambda_mean", "lambda_var"])
    if variant == "no_lambda_mean":
        return _zero_fields(base, ["lambda_mean"])
    if variant == "no_lambda_var":
        return _zero_fields(base, ["lambda_var"])
    if variant == "no_omega":
        return _zero_fields(base, ["omega_even", "omega_odd"])
    if variant == "no_gate":
        return _zero_fields(base, ["phi_gate"])
    if variant == "no_cpodd":
        return _zero_fields(base, ["omega_odd"])
    if variant == "all_off":
        return _zero_fields(
            base,
            ["delta_mean", "delta_var", "lambda_mean", "lambda_var", "omega_even", "omega_odd", "phi_gate"],
        )
    raise ValueError(f"Unknown variant: {variant}")


def _parse_runner_stdout(stdout: str) -> tuple[dict[str, float], float]:
    channel_pattern = re.compile(
        rf"^- (?P<name>\S+).*?dchi2=\s*(?P<dchi2>{_FLOAT_RE})\s*$",
        re.MULTILINE,
    )
    channels: dict[str, float] = {}
    for match in channel_pattern.finditer(stdout):
        channels[str(match.group("name"))] = float(match.group("dchi2"))

    total_match = re.search(rf"Delta chi2 = chi2_SM - chi2_GEO = (?P<total>{_FLOAT_RE})", stdout)
    if not total_match:
        raise RuntimeError("Could not parse total Delta chi2 from runner stdout")
    return channels, float(total_match.group("total"))


def _run_runner(
    *,
    runner: Path,
    pack: Path,
    profile: Path,
    steps: int,
    true_energy_substeps: int,
) -> tuple[dict[str, float], float, str]:
    cmd = [
        sys.executable,
        str(runner),
        "--pack",
        str(pack),
        "--out",
        "NUL",
        "--observable_profile",
        str(profile),
        "--steps",
        str(int(steps)),
        "--true_energy_substeps",
        str(int(true_energy_substeps)),
    ]
    cp = subprocess.run(cmd, capture_output=True, text=True)
    if cp.returncode != 0:
        tail = (cp.stdout or "")[-4000:] + "\n" + (cp.stderr or "")[-4000:]
        raise RuntimeError(f"runner failed for profile {profile.name} (code {cp.returncode})\n{tail}")
    channels, total = _parse_runner_stdout(cp.stdout)
    return channels, total, cp.stdout


def main() -> int:
    ap = argparse.ArgumentParser(description="Run direct runner ablations and capture per-channel dchi2.")
    ap.add_argument("--profile", required=True)
    ap.add_argument("--pack", required=True)
    ap.add_argument("--runner", default="weak_closure_native_pack_runner_v2.py")
    ap.add_argument("--steps", type=int, default=120)
    ap.add_argument("--true_energy_substeps", type=int, default=3)
    ap.add_argument(
        "--variants",
        nargs="+",
        default=["baseline", "no_delta", "no_omega", "no_gate", "no_cpodd", "all_off"],
    )
    ap.add_argument("--channels", nargs="*", default=[])
    ap.add_argument("--outdir", default="weak_channel_ablation_runs_v1")
    args = ap.parse_args()

    base_profile = _load_json(Path(args.profile))
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    target_channels = [str(x) for x in args.channels]
    results: list[dict[str, Any]] = []
    stdout_map: dict[str, str] = {}
    baseline_totals: dict[str, float] = {}

    for variant in args.variants:
        prof = _variant_profile(base_profile, str(variant))
        prof_path = outdir / f"{variant}.json"
        _dump_json(prof_path, prof)

        channel_map, total, raw_stdout = _run_runner(
            runner=Path(args.runner),
            pack=Path(args.pack),
            profile=prof_path,
            steps=int(args.steps),
            true_energy_substeps=int(args.true_energy_substeps),
        )

        if variant == "baseline":
            baseline_totals = dict(channel_map)

        record: dict[str, Any] = {
            "variant": str(variant),
            "total_dchi2": float(total),
            "channels": channel_map,
        }
        if target_channels:
            record["target_channels"] = {name: channel_map.get(name) for name in target_channels}
        results.append(record)
        stdout_map[str(variant)] = raw_stdout

    for rec in results:
        deltas: dict[str, float] = {}
        for name, value in rec["channels"].items():
            if name in baseline_totals:
                deltas[name] = float(value) - float(baseline_totals[name])
        rec["delta_vs_baseline"] = deltas
        if target_channels:
            rec["target_delta_vs_baseline"] = {
                name: deltas.get(name) for name in target_channels if name in deltas
            }

    summary = {
        "meta": {
            "pack": str(Path(args.pack)),
            "profile": str(Path(args.profile)),
            "runner": str(Path(args.runner)),
            "steps": int(args.steps),
            "true_energy_substeps": int(args.true_energy_substeps),
            "channels": target_channels,
        },
        "results": results,
    }

    _dump_json(outdir / "weak_channel_ablation_summary_v1.json", summary)
    _dump_json(outdir / "weak_channel_ablation_stdout_v1.json", stdout_map)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
