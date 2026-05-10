from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any


_FLOAT_RE = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
_FIELDS = [
    "delta_mean",
    "delta_var",
    "lambda_mean",
    "lambda_var",
    "omega_even",
    "omega_odd",
    "phi_gate",
]


def _load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as f:
        return json.load(f)


def _dump_json(path: Path, obj: dict[str, Any]) -> None:
    if path.parent:
        path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2)


def _scale_profile(base: dict[str, Any], scale: float) -> dict[str, Any]:
    out = json.loads(json.dumps(base))

    def apply_mapping(m: dict[str, Any]) -> None:
        for field in _FIELDS:
            if field in m:
                m[field] = float(m[field]) * float(scale)

    apply_mapping(out.get("default", {}))
    for m in out.get("types", {}).values():
        if isinstance(m, dict):
            apply_mapping(m)
    for m in out.get("channels", {}).values():
        if isinstance(m, dict):
            apply_mapping(m)
    return out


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
) -> dict[str, float]:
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
    return _parse_score(cp.stdout)


def main() -> int:
    ap = argparse.ArgumentParser(description="Run a global observable-amplitude scale scan through the real scorer.")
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
    ap.add_argument("--scales", nargs="+", type=float, default=[0.5, 0.8, 1.0, 1.2, 1.5])
    ap.add_argument("--outdir", default="weak_profile_scale_scan_v1")
    args = ap.parse_args()

    base = _load_json(Path(args.profile))
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, Any]] = []
    for scale in args.scales:
        prof = _scale_profile(base, float(scale))
        prof_path = outdir / f"scale_{str(scale).replace('.', 'p')}.json"
        _dump_json(prof_path, prof)
        metrics = _run_scorer(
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
        rows.append({"scale": float(scale), **metrics})

    summary = {
        "meta": {
            "profile": str(Path(args.profile)),
            "scales": [float(s) for s in args.scales],
        },
        "results": rows,
    }
    _dump_json(outdir / "weak_profile_scale_scan_summary_v1.json", summary)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
