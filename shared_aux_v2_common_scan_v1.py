#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import math
import re
import subprocess
import sys
from pathlib import Path
from typing import Iterable


FLOAT_RE = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"


def _run(cmd: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, capture_output=True, text=True)


def _parse_pack_dchi2(stdout: str) -> float:
    m = re.search(r"Delta chi2 = chi2_SM - chi2_GEO =\s*(%s)" % FLOAT_RE, stdout)
    if not m:
        raise RuntimeError(f"Could not parse pack dchi2 from stdout tail:\n{stdout[-2000:]}")
    return float(m.group(1))


def _parse_penalty(stdout: str) -> float:
    m = re.search(r"TOTAL_dchi2_penalty\s*=\s*(%s)" % FLOAT_RE, stdout)
    if not m:
        raise RuntimeError(f"Could not parse T2K penalty from stdout tail:\n{stdout[-2000:]}")
    return float(m.group(1))


def _scale_tag(x: float) -> str:
    return str(x).replace("-", "m").replace(".", "p")


def _weak_dchi2(runner: Path, pack: Path, *, aux_v2_scale: float, steps: int, substeps: int) -> float:
    cmd = [
        sys.executable,
        str(runner),
        "--pack",
        str(pack),
        "--out",
        "NUL",
        "--steps",
        str(steps),
        "--true_energy_substeps",
        str(substeps),
        "--transport_mode",
        "strict_cycle",
        "--aux_v2_scale",
        str(aux_v2_scale),
    ]
    cp = _run(cmd)
    if cp.returncode != 0:
        raise RuntimeError(f"Weak runner failed for {pack.name} scale={aux_v2_scale}\nSTDOUT:\n{cp.stdout}\nSTDERR:\n{cp.stderr}")
    return _parse_pack_dchi2(cp.stdout)


def _t2k_penalty(cli: Path, profiles: Path) -> float:
    cmd = [
        sys.executable,
        str(cli),
        "--profiles",
        str(profiles),
        "--hierarchy",
        "NH",
        "--rc",
        "wRC",
        "--s2th23",
        "0.55",
        "--dm2",
        "0.0025",
        "--dcp",
        "-1.5",
    ]
    cp = _run(cmd)
    if cp.returncode != 0:
        raise RuntimeError(f"T2K penalty run failed\nSTDOUT:\n{cp.stdout}\nSTDERR:\n{cp.stderr}")
    return _parse_penalty(cp.stdout)


def _strong_tot(run_script: Path, out_dir: Path, *, aux_v2_scale: float) -> dict[str, float]:
    cmd = [
        sys.executable,
        str(run_script),
        "--out_dir",
        str(out_dir),
        "--A",
        "-0.003",
        "--aux_v2_scale",
        str(aux_v2_scale),
    ]
    cp = _run(cmd)
    if cp.returncode != 0:
        raise RuntimeError(f"Strong paper run failed scale={aux_v2_scale}\nSTDOUT:\n{cp.stdout}\nSTDERR:\n{cp.stderr}")

    sigma = json.loads((out_dir / "sigma_tot_summary.json").read_text(encoding="utf-8"))
    rho = json.loads((out_dir / "rho_summary.json").read_text(encoding="utf-8"))
    d_sigma = float(sigma["chi2"]["delta"])
    d_rho = float(rho["chi2"]["delta"])
    return {
        "sigma_delta": d_sigma,
        "rho_delta": d_rho,
        "strong_total": d_sigma + d_rho,
    }


def _write_markdown(md_path: Path, payload: dict) -> None:
    best = payload["best_scale"]
    lines: list[str] = []
    lines.append("# Shared Aux V2 Common Scan v1")
    lines.append("")
    lines.append(f"- low-res weak scan grid: `{payload['scan_scales']}`")
    lines.append(f"- best common scale: `{best}`")
    lines.append("")
    lines.append("## Scan")
    lines.append("")
    for item in payload["scan_results"]:
        lines.append(
            f"- scale={item['aux_v2_scale']}: "
            f"weak_total={item['weak_total']:+.6f}, "
            f"strong_total={item['strong_total']:+.6f}, "
            f"combined_total={item['combined_total']:+.6f}"
        )
    lines.append("")
    lines.append("## Frozen Point")
    lines.append("")
    frozen = payload["frozen_remeasure"]
    lines.append(f"- weak medium-res total: `{frozen['weak_total_medium']:+.6f}`")
    lines.append(f"- strong total: `{frozen['strong_total']:+.6f}`")
    lines.append(f"- combined frozen total: `{frozen['combined_total']:+.6f}`")
    lines.append("")
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main(argv: Iterable[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scales", nargs="+", type=float, default=[0.0, 0.5, 1.0, 1.5])
    args = ap.parse_args(list(argv) if argv is not None else None)

    root = Path(__file__).resolve().parent
    weak_runner = root / "weak_clean_pack_runner_v1.py"
    pack_nova = root / "nova_channels_official_merged_explicit_v1.json"
    pack_minos = root / "minos_channels_explicit_noosc_v1.json"
    t2k_cli = root / "t2k_penalty_cli.py"
    t2k_profiles = root / "t2k_release_extract" / "t2k_frequentist_profiles.json"
    strong_run = root / "run_strong_c5a_paper_run.py"

    out_dir = root / "out" / "shared_aux_v2_common_scan_v1"
    out_dir.mkdir(parents=True, exist_ok=True)

    pen = _t2k_penalty(t2k_cli, t2k_profiles)

    scan_results: list[dict[str, float]] = []
    for scale in args.scales:
        d_nova = _weak_dchi2(weak_runner, pack_nova, aux_v2_scale=scale, steps=6, substeps=1)
        d_minos = _weak_dchi2(weak_runner, pack_minos, aux_v2_scale=scale, steps=6, substeps=1)
        weak_total = d_nova + d_minos - pen

        strong_out = out_dir / f"strong_scale_{_scale_tag(scale)}"
        strong = _strong_tot(strong_run, strong_out, aux_v2_scale=scale)
        combined = weak_total + strong["strong_total"]

        scan_results.append(
            {
                "aux_v2_scale": float(scale),
                "dchi2_nova_low": float(d_nova),
                "dchi2_minos_low": float(d_minos),
                "t2k_penalty": float(pen),
                "weak_total": float(weak_total),
                "sigma_delta": float(strong["sigma_delta"]),
                "rho_delta": float(strong["rho_delta"]),
                "strong_total": float(strong["strong_total"]),
                "combined_total": float(combined),
            }
        )

    best = max(scan_results, key=lambda x: x["combined_total"])
    best_scale = float(best["aux_v2_scale"])

    d_nova_m = _weak_dchi2(weak_runner, pack_nova, aux_v2_scale=best_scale, steps=12, substeps=3)
    d_minos_m = _weak_dchi2(weak_runner, pack_minos, aux_v2_scale=best_scale, steps=12, substeps=3)
    weak_total_m = d_nova_m + d_minos_m - pen
    strong_total = float(best["strong_total"])

    payload = {
        "scan_scales": [float(x) for x in args.scales],
        "scan_results": scan_results,
        "best_scale": best_scale,
        "selection_rule": "maximize low-res combined_total = weak_total + strong_total",
        "frozen_remeasure": {
            "aux_v2_scale": best_scale,
            "dchi2_nova_medium": float(d_nova_m),
            "dchi2_minos_medium": float(d_minos_m),
            "t2k_penalty": float(pen),
            "weak_total_medium": float(weak_total_m),
            "strong_total": strong_total,
            "combined_total": float(weak_total_m + strong_total),
        },
    }

    json_path = out_dir / "shared_aux_v2_common_scan_v1.json"
    md_path = out_dir / "SHARED_AUX_V2_COMMON_SCAN_2026-03-16.md"
    json_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    _write_markdown(md_path, payload)
    print(f"[wrote] {json_path}")
    print(f"[wrote] {md_path}")
    print(f"best_scale = {best_scale:.6g}")
    print(f"weak_total_medium = {weak_total_m:.6f}")
    print(f"strong_total = {strong_total:.6f}")
    print(f"combined_total = {weak_total_m + strong_total:.6f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
