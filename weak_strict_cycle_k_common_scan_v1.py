from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path


FLOAT_RE = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"


def _parse_delta_chi2(stdout: str) -> float:
    m = re.search(rf"Delta chi2\s*=\s*chi2_SM\s*-\s*chi2_GEO\s*=\s*({FLOAT_RE})", stdout)
    if not m:
        raise RuntimeError("Could not parse Delta chi2 from runner stdout.")
    return float(m.group(1))


def _run_runner(runner: Path, pack: Path, *, steps: int, substeps: int, k_common_scale: float) -> float:
    cmd = [
        sys.executable,
        str(runner),
        "--pack",
        str(pack),
        "--out",
        "NUL",
        "--steps",
        str(int(steps)),
        "--true_energy_substeps",
        str(int(substeps)),
        "--transport_mode",
        "strict_cycle",
        "--k_common_scale",
        str(float(k_common_scale)),
    ]
    cp = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return _parse_delta_chi2(cp.stdout)


def main() -> int:
    ap = argparse.ArgumentParser(description="Scan the common microscopic K-block scale in the weak strict-cycle path.")
    root = Path(__file__).resolve().parent
    ap.add_argument("--runner", default=str(root / "weak_clean_pack_runner_v1.py"))
    ap.add_argument("--pack_nova", default=str(root / "nova_channels_official_merged_explicit_v1.json"))
    ap.add_argument("--pack_minos", default=str(root / "minos_channels_explicit_noosc_v1.json"))
    ap.add_argument("--steps", type=int, default=6)
    ap.add_argument("--true_energy_substeps", type=int, default=1)
    ap.add_argument("--t2k_penalty", type=float, default=0.392623)
    ap.add_argument(
        "--k_values",
        default="0.5,0.75,1.0,1.25,1.5,2.0",
        help="Comma-separated list of common K scales to scan.",
    )
    ap.add_argument("--out_json", default=str(root / "weak_strict_cycle_k_common_scan_v1.json"))
    args = ap.parse_args()

    runner = Path(args.runner)
    pack_nova = Path(args.pack_nova)
    pack_minos = Path(args.pack_minos)
    k_values = [float(x.strip()) for x in str(args.k_values).split(",") if x.strip()]

    rows: list[dict[str, float]] = []
    for k in k_values:
        dchi_nova = _run_runner(runner, pack_nova, steps=args.steps, substeps=args.true_energy_substeps, k_common_scale=k)
        dchi_minos = _run_runner(runner, pack_minos, steps=args.steps, substeps=args.true_energy_substeps, k_common_scale=k)
        total = float(dchi_nova + dchi_minos - float(args.t2k_penalty))
        row = {
            "k_common_scale": float(k),
            "dchi2_NOvA": float(dchi_nova),
            "dchi2_MINOS": float(dchi_minos),
            "T2K_penalty": float(args.t2k_penalty),
            "TOTAL": float(total),
        }
        rows.append(row)
        print(json.dumps(row, ensure_ascii=True))

    best = max(rows, key=lambda r: r["TOTAL"])
    report = {
        "steps": int(args.steps),
        "true_energy_substeps": int(args.true_energy_substeps),
        "rows": rows,
        "best": best,
    }
    out_json = Path(args.out_json)
    out_json.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"[wrote] {out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
