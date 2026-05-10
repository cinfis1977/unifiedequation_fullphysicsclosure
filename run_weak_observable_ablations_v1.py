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


def _parse_score(stdout: str) -> dict[str, float]:
    def grab(label: str) -> float:
        m = re.search(rf"{re.escape(label)}\s*=\s*({_FLOAT_RE})", stdout)
        if not m:
            raise RuntimeError(f"Could not parse '{label}' from scorer stdout")
        return float(m.group(1))

    return {
        "dchi2_nova": grab("dchi2_NOvA"),
        "dchi2_minos": grab("dchi2_MINOS"),
        "t2k_penalty": grab("T2K penalty"),
        "total_score": grab("TOTAL SCORE"),
    }


def _run_scorer(
    *,
    scorer: Path,
    runner: Path,
    pack_nova: Path,
    pack_minos: Path,
    profile: Path,
    t2k_penalty_cli: Path,
    t2k_profiles: Path,
    hierarchy: str,
    rc: str,
    s2th23: float,
    dm2: float,
    dcp: float,
    steps: int,
    true_energy_substeps: int,
) -> tuple[dict[str, float], str]:
    cmd = [
        sys.executable,
        str(scorer),
        "--runner",
        str(runner),
        "--pack_nova",
        str(pack_nova),
        "--pack_minos",
        str(pack_minos),
        "--runner_args",
        f"--observable_profile {profile} --steps {steps} --true_energy_substeps {true_energy_substeps}",
        "--t2k_penalty_cli",
        str(t2k_penalty_cli),
        "--t2k_profiles",
        str(t2k_profiles),
        "--hierarchy",
        str(hierarchy),
        "--rc",
        str(rc),
        "--s2th23",
        str(s2th23),
        "--dm2",
        str(dm2),
        "--dcp",
        str(dcp),
    ]
    cp = subprocess.run(cmd, capture_output=True, text=True)
    if cp.returncode != 0:
        tail = (cp.stdout or "")[-4000:] + "\n" + (cp.stderr or "")[-4000:]
        raise RuntimeError(f"scorer failed for profile {profile.name} (code {cp.returncode})\n{tail}")
    return _parse_score(cp.stdout), cp.stdout


def main() -> int:
    ap = argparse.ArgumentParser(description="Run closure-native weak observable ablations through the real scorer.")
    ap.add_argument("--profile", required=True)
    ap.add_argument("--scorer", default="score_nova_minos_t2k_penalty.py")
    ap.add_argument("--runner", default="weak_closure_native_pack_runner_v2.py")
    ap.add_argument("--pack_nova", required=True)
    ap.add_argument("--pack_minos", required=True)
    ap.add_argument("--t2k_penalty_cli", default="t2k_penalty_cli.py")
    ap.add_argument("--t2k_profiles", required=True)
    ap.add_argument("--hierarchy", default="NH")
    ap.add_argument("--rc", default="wRC")
    ap.add_argument("--s2th23", type=float, default=0.55)
    ap.add_argument("--dm2", type=float, default=2.50e-3)
    ap.add_argument("--dcp", type=float, default=-1.50)
    ap.add_argument("--steps", type=int, default=120)
    ap.add_argument("--true_energy_substeps", type=int, default=3)
    ap.add_argument(
        "--variants",
        nargs="+",
        default=["baseline", "no_delta", "no_lambda", "no_omega", "no_gate", "no_cpodd", "all_off"],
    )
    ap.add_argument("--outdir", default="weak_ablation_runs_v1")
    args = ap.parse_args()

    base_profile = _load_json(Path(args.profile))
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    records: list[dict[str, Any]] = []
    stdout_map: dict[str, str] = {}
    baseline_total: float | None = None

    for variant in args.variants:
        prof = _variant_profile(base_profile, str(variant))
        prof_path = outdir / f"{variant}.json"
        _dump_json(prof_path, prof)
        metrics, raw_stdout = _run_scorer(
            scorer=Path(args.scorer),
            runner=Path(args.runner),
            pack_nova=Path(args.pack_nova),
            pack_minos=Path(args.pack_minos),
            profile=prof_path,
            t2k_penalty_cli=Path(args.t2k_penalty_cli),
            t2k_profiles=Path(args.t2k_profiles),
            hierarchy=str(args.hierarchy),
            rc=str(args.rc),
            s2th23=float(args.s2th23),
            dm2=float(args.dm2),
            dcp=float(args.dcp),
            steps=int(args.steps),
            true_energy_substeps=int(args.true_energy_substeps),
        )
        if variant == "baseline":
            baseline_total = float(metrics["total_score"])
        records.append(
            {
                "variant": str(variant),
                **metrics,
            }
        )
        stdout_map[str(variant)] = raw_stdout

    if baseline_total is None:
        raise RuntimeError("baseline variant missing")

    for rec in records:
        rec["delta_total_vs_baseline"] = float(rec["total_score"]) - float(baseline_total)

    summary = {
        "meta": {
            "profile": str(Path(args.profile)),
            "scorer": str(Path(args.scorer)),
            "runner": str(Path(args.runner)),
            "pack_nova": str(Path(args.pack_nova)),
            "pack_minos": str(Path(args.pack_minos)),
            "t2k_penalty_cli": str(Path(args.t2k_penalty_cli)),
            "t2k_profiles": str(Path(args.t2k_profiles)),
            "hierarchy": str(args.hierarchy),
            "rc": str(args.rc),
            "s2th23": float(args.s2th23),
            "dm2": float(args.dm2),
            "dcp": float(args.dcp),
            "steps": int(args.steps),
            "true_energy_substeps": int(args.true_energy_substeps),
        },
        "results": records,
    }

    _dump_json(outdir / "weak_observable_ablation_summary_v1.json", summary)
    _dump_json(outdir / "weak_observable_ablation_stdout_v1.json", stdout_map)

    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
