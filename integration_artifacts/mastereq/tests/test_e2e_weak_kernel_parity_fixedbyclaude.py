from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
_FLOAT_RE = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"


def _parse_delta(stdout: str) -> float:
    m = re.search(rf"Delta chi2 = chi2_SM - chi2_GEO = ({_FLOAT_RE})\s*$", stdout, flags=re.MULTILINE)
    assert m is not None, f"Could not parse Delta chi2 from stdout.\nSTDOUT:\n{stdout}"
    return float(m.group(1))


def _run_minos_runner(tmp_path: Path, runner_name: str) -> tuple[str, pd.DataFrame]:
    out_csv = tmp_path / f"{runner_name}.csv"
    cmd = [
        sys.executable,
        str(ROOT / runner_name),
        "--pack",
        str(ROOT / "minos_channels.json"),
        "--out",
        str(out_csv),
        "--kernel",
        "rt",
        "--k_rt",
        "180",
        "--A",
        "-0.002",
        "--alpha",
        "0.7",
        "--n",
        "0",
        "--E0",
        "1",
        "--omega0_geom",
        "fixed",
        "--phi",
        "1.57079632679",
        "--zeta",
        "0.05",
        "--rho",
        "2.6",
        "--kappa_gate",
        "0",
        "--T0",
        "1",
        "--mu",
        "0",
        "--eta",
        "0",
        "--breath_B",
        "0.3",
        "--breath_w0",
        "0.0038785",
        "--breath_gamma",
        "0.2",
        "--thread_C",
        "1.5",
        "--thread_w0",
        "-1",
        "--thread_gamma",
        "0.1",
        "--thread_weight_app",
        "0",
        "--thread_weight_dis",
        "1",
    ]
    proc = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True)
    assert proc.returncode == 0, (
        f"{runner_name} failed (rc={proc.returncode})\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    )
    assert out_csv.exists(), f"{runner_name} did not create {out_csv}"
    df = pd.read_csv(out_csv).sort_values(["channel", "i"]).reset_index(drop=True)
    return proc.stdout, df


def test_fixedbyclaude_matches_v2_on_minos_paper_kernel(tmp_path: Path) -> None:
    """Kernel parity lock: fixedbyclaude must match the paper-canonical v2 MINOS path."""

    stdout_v2, df_v2 = _run_minos_runner(tmp_path, "nova_mastereq_forward_kernel_BREATH_THREAD_v2.py")
    stdout_fix, df_fix = _run_minos_runner(tmp_path, "nova_mastereq_forward_kernel_BREATH_THREAD_fixedbyclaude.py")

    assert abs(_parse_delta(stdout_v2) - 1.005) < 5e-7
    assert abs(_parse_delta(stdout_fix) - 1.005) < 5e-7

    key_cols = ["channel", "i"]
    compare_cols = [
        "E_lo",
        "E_hi",
        "E_ctr",
        "obs",
        "pred_sm",
        "pred_geo",
        "bkg",
        "P_sm",
        "P_geo",
        "dphi",
        "dphi_base",
        "dphi_breath",
        "dphi_thread",
        "thread_weight",
        "thread_amp",
        "thread_phase",
        "breath_amp",
        "breath_phase",
        "k_rt",
        "kappa_gate",
        "eta",
        "omega",
    ]

    for c in key_cols:
        assert df_v2[c].tolist() == df_fix[c].tolist(), f"key column {c!r} differs"

    for c in compare_cols:
        a = df_v2[c].astype(float).to_numpy()
        b = df_fix[c].astype(float).to_numpy()
        assert np.allclose(a, b, atol=1e-12, rtol=0.0), f"column {c!r} differs"


def test_fixedbyclaude_score_is_now_scorer_compatible_and_matches_paper_total() -> None:
    """The candidate weak phase-map runner should now be scorer-compatible and canonical-number aligned."""

    cmd = [
        sys.executable,
        str(ROOT / "score_nova_minos_t2k_penalty.py"),
        "--runner",
        str(ROOT / "nova_mastereq_forward_kernel_BREATH_THREAD_fixedbyclaude.py"),
        "--pack_nova",
        str(ROOT / "nova_channels.json"),
        "--pack_minos",
        str(ROOT / "minos_channels.json"),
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
        str(ROOT / "t2k_penalty_cli.py"),
        "--t2k_profiles",
        str(ROOT / "t2k_release_extract" / "t2k_frequentist_profiles.json"),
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

    proc = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True)
    assert proc.returncode == 0, (
        f"fixedbyclaude scorer path failed (rc={proc.returncode})\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    )

    def parse(label: str) -> float:
        m = re.search(rf"^{re.escape(label)}\s*=\s*({_FLOAT_RE})\s*$", proc.stdout, flags=re.MULTILINE)
        assert m is not None, f"Could not parse {label!r} from scorer output.\nSTDOUT:\n{proc.stdout}"
        return float(m.group(1))

    assert abs(parse("dchi2_NOvA") - (-0.123000)) < 5e-7
    assert abs(parse("dchi2_MINOS") - 1.005000) < 5e-7
    assert abs(parse("T2K penalty") - 0.392623) < 5e-7
    assert abs(parse("TOTAL SCORE") - 0.489377) < 5e-7
