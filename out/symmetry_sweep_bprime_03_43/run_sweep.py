import csv
import json
import math
import os
import pathlib
import subprocess
import sys

root = pathlib.Path(r"C:\Dropbox\projects\new_master_equation_with_gauga_structure_test_git")
py = root / ".venv" / "Scripts" / "python.exe"
outdir = root / "out" / "symmetry_sweep_bprime_03_43"
outdir.mkdir(parents=True, exist_ok=True)

base_params_path = root / "out" / "bell_locked_params_template_v2.json"
observed = root / "out" / "bell_observed_summary_realdata_03_43_slots4-8.json"
instance = root / "out" / "bell_instance_observables_realdata_03_43_slots4-8.json"
runner = root / "bell_realdata_forward_runner_v2.py"

with base_params_path.open('r', encoding='utf-8') as f:
    base = json.load(f)

base_bprime = float(base['measurement_params']['setting_angle_map_B']['b_prime'])
deltas = [0.0, 1e-4, 5e-4, 1e-3, 5e-3, 1e-2, 2e-2, 5e-2, 1e-1]
rows = []
for delta in deltas:
    params = json.loads(json.dumps(base))
    params['measurement_params']['setting_angle_map_B']['b_prime'] = base_bprime + delta
    tag = f"d{delta:.4f}".replace('-', 'm').replace('.', 'p')
    params_path = outdir / f"params_bprime_{tag}.json"
    with params_path.open('w', encoding='utf-8') as f:
        json.dump(params, f, indent=2)
    prefix = f"03_43_slots4-8_bprime_{tag}"
    cmd = [
        str(py),
        str(runner),
        '--observed_summary_json', str(observed),
        '--params_json', str(params_path),
        '--instance_observables_json', str(instance),
        '--out_dir', str(outdir),
        '--out_prefix', prefix,
    ]
    cp = subprocess.run(cmd, capture_output=True, text=True)
    if cp.returncode != 0:
        print(cp.stdout)
        print(cp.stderr, file=sys.stderr)
        raise SystemExit(cp.returncode)
    summary_path = outdir / f"{prefix}_summary.json"
    with summary_path.open('r', encoding='utf-8') as f:
        summary = json.load(f)
    rows.append({
        'delta_bprime_rad': delta,
        'bprime_angle_rad': base_bprime + delta,
        'J_model': summary['J_model'],
        'S_model': summary['S_model'],
        'E_ab': summary['E_ab'],
        'E_ab_prime': summary['E_ab_prime'],
        'E_a_prime_b': summary['E_a_prime_b'],
        'E_a_prime_b_prime': summary['E_a_prime_b_prime'],
        'params_path': str(params_path),
        'summary_path': str(summary_path),
    })

csv_path = outdir / 'bprime_angle_sweep.csv'
with csv_path.open('w', newline='', encoding='utf-8') as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    writer.writeheader()
    writer.writerows(rows)
print(csv_path)
