from __future__ import annotations

"""
bell_layer_isolation_runner_v1.py
=================================

Generate Bell layer-isolation summaries for selected runs/windows by rerunning
`bell_realdata_forward_runner_v2.py` under a small family of parameter
ablations:

- baseline
- eta1
- eta1_gamma0
- eta1_gamma0_t0
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path
from typing import Any, Sequence


def _clone(value: Any) -> Any:
    return json.loads(json.dumps(value))


def _set_eta(params: dict[str, Any], eta: float) -> dict[str, Any]:
    out = _clone(params)
    for side in ("detector_A", "detector_B"):
        out["measurement_params"][side]["eta_plus"] = eta
        out["measurement_params"][side]["eta_minus"] = eta
    return out


def _set_gamma(params: dict[str, Any], gamma_A: float, gamma_C: float) -> dict[str, Any]:
    out = _clone(params)
    out["substrate_params"]["gamma_A"] = gamma_A
    out["substrate_params"]["gamma_C"] = gamma_C
    return out


def _set_tfinal(params: dict[str, Any], t_final: float) -> dict[str, Any]:
    out = _clone(params)
    out.setdefault("evolution", {})
    out["evolution"]["t_final"] = t_final
    return out


CASE_BUILDERS = {
    "baseline": lambda p: p,
    "eta1": lambda p: _set_eta(p, 1.0),
    "eta1_gamma0": lambda p: _set_gamma(_set_eta(p, 1.0), 0.0, 0.0),
    "eta1_gamma0_t0": lambda p: _set_tfinal(_set_gamma(_set_eta(p, 1.0), 0.0, 0.0), 0.0),
}


def parse_args(argv: Sequence[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Generate Bell layer-isolation summaries for selected real-data runs/windows.")
    parser.add_argument("--runs", nargs="+", required=True, help="Run ids, e.g. 01_11 02_54 03_43")
    parser.add_argument("--windows", nargs="+", required=True, help="Window labels, e.g. slot6 slots5-7 slots4-8")
    parser.add_argument("--out_dir", required=True, help="Directory to write outputs.")
    parser.add_argument(
        "--base_params_json",
        default="out/bell_locked_params_template_v2.json",
        help="Base params JSON relative to repo root or absolute path.",
    )
    parser.add_argument(
        "--python_exe",
        default=".venv/Scripts/python.exe",
        help="Python interpreter for invoking the Bell runner.",
    )
    return parser.parse_args(argv)


def _resolve(root: Path, raw: str) -> Path:
    path = Path(raw)
    return path if path.is_absolute() else root / path


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    root = Path(__file__).resolve().parent
    out_dir = _resolve(root, args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    base_params_path = _resolve(root, args.base_params_json)
    py = _resolve(root, args.python_exe)
    runner = root / "bell_realdata_forward_runner_v2.py"
    base_params = json.loads(base_params_path.read_text(encoding="utf-8"))

    for case_name in CASE_BUILDERS:
        params_path = out_dir / f"params_{case_name}.json"
        params_path.write_text(
            json.dumps(CASE_BUILDERS[case_name](base_params), indent=2),
            encoding="utf-8",
        )

    for run_id in args.runs:
        for window in args.windows:
            observed = root / "out" / f"bell_observed_summary_realdata_{run_id}_{window}.json"
            instance = root / "out" / f"bell_instance_observables_realdata_{run_id}_{window}.json"
            if not observed.is_file():
                raise FileNotFoundError(f"Missing observed summary: {observed}")
            if not instance.is_file():
                raise FileNotFoundError(f"Missing instance observables: {instance}")

            for case_name in CASE_BUILDERS:
                params_path = out_dir / f"params_{case_name}.json"
                prefix = f"{run_id}_{window}_{case_name}"
                cmd = [
                    str(py),
                    str(runner),
                    "--observed_summary_json",
                    str(observed),
                    "--params_json",
                    str(params_path),
                    "--instance_observables_json",
                    str(instance),
                    "--out_dir",
                    str(out_dir),
                    "--out_prefix",
                    prefix,
                ]
                cp = subprocess.run(cmd, capture_output=True, text=True)
                if cp.returncode != 0:
                    print(cp.stdout)
                    print(cp.stderr, file=sys.stderr)
                    raise SystemExit(cp.returncode)

    print(out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
