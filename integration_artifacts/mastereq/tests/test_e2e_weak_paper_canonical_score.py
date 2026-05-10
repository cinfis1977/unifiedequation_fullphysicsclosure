from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path


_FLOAT_RE = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"


def _parse_value(stdout: str, label: str) -> float:
    m = re.search(rf"^{re.escape(label)}\s*=\s*({_FLOAT_RE})\s*$", stdout, flags=re.MULTILINE)
    assert m is not None, f"Could not parse {label!r} from scorer output.\nSTDOUT:\n{stdout}"
    return float(m.group(1))


def test_e2e_weak_paper_canonical_score() -> None:
    """Reproduce the paper-canonical WEAK composite score exactly.

    Scope boundary:
    - This is a paper-facing reproducibility/regression lock for the current
      canonical weak verdict path.
    - It is not a claim that the weak sector is already physics-first closed.
    """

    repo_root = Path(__file__).resolve().parents[3]

    cmd = [
        sys.executable,
        str(repo_root / "score_nova_minos_t2k_penalty.py"),
        "--runner",
        str(repo_root / "nova_mastereq_forward_kernel_BREATH_THREAD_v2.py"),
        "--pack_nova",
        str(repo_root / "nova_channels.json"),
        "--pack_minos",
        str(repo_root / "minos_channels.json"),
        "--null_device",
        os.devnull,
        "--runner_args",
        (
            "--kernel rt --k_rt 180 --A -0.002 --alpha 0.7 --n 0 --E0 1 "
            "--omega0_geom fixed --phi 1.57079632679 --zeta 0.05 --rho 2.6 "
            "--kappa_gate 0 --T0 1 --mu 0 --eta 0 --breath_B 0.3 "
            "--breath_w0 0.0038785 --breath_gamma 0.2 --thread_C 1.5 "
            "--thread_w0 -1 --thread_gamma 0.1 --thread_weight_app 0 "
            "--thread_weight_dis 1"
        ),
        "--t2k_penalty_cli",
        str(repo_root / "t2k_penalty_cli.py"),
        "--t2k_profiles",
        str(repo_root / "t2k_release_extract" / "t2k_frequentist_profiles.json"),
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

    r = subprocess.run(cmd, cwd=str(repo_root), capture_output=True, text=True)
    assert r.returncode == 0, (
        f"WEAK paper-canonical scorer failed (rc={r.returncode})\n"
        f"STDOUT:\n{r.stdout}\nSTDERR:\n{r.stderr}"
    )

    assert "TOTAL SCORE (NOvA + MINOS - T2K penalty)" in r.stdout

    dchi2_nova = _parse_value(r.stdout, "dchi2_NOvA")
    dchi2_minos = _parse_value(r.stdout, "dchi2_MINOS")
    t2k_penalty = _parse_value(r.stdout, "T2K penalty")
    total_score = _parse_value(r.stdout, "TOTAL SCORE")

    assert abs(dchi2_nova - (-0.123000)) < 5e-7
    assert abs(dchi2_minos - 1.005000) < 5e-7
    assert abs(t2k_penalty - 0.392623) < 5e-7
    assert abs(total_score - 0.489377) < 5e-7
    assert total_score > 0.0
