import csv
import json
import pathlib
import subprocess
import sys

root = pathlib.Path(r"C:\Dropbox\projects\new_master_equation_with_gauga_structure_test_git")
outdir = root / "out" / "layer_isolation_03_43"
outdir.mkdir(parents=True, exist_ok=True)
py = root / ".venv" / "Scripts" / "python.exe"
runner = root / "bell_realdata_forward_runner_v2.py"
base_params = json.loads((root / "out" / "bell_locked_params_template_v2.json").read_text(encoding='utf-8'))
observed = root / "out" / "bell_observed_summary_realdata_03_43_slots4-8.json"
instance = root / "out" / "bell_instance_observables_realdata_03_43_slots4-8.json"

cases = [
    ("baseline", lambda p: p),
    ("eta1", lambda p: _set_eta(p, 1.0)),
    ("eta1_gamma0", lambda p: _set_gamma(_set_eta(p, 1.0), 0.0, 0.0)),
    ("eta1_gamma0_t0", lambda p: _set_tfinal(_set_gamma(_set_eta(p, 1.0), 0.0, 0.0), 0.0)),
    ("gamma0_t0", lambda p: _set_tfinal(_set_gamma(p, 0.0, 0.0), 0.0)),
]

def clone(x):
    return json.loads(json.dumps(x))

def _set_eta(p, eta):
    p = clone(p)
    for side in ('detector_A', 'detector_B'):
        p['measurement_params'][side]['eta_plus'] = eta
        p['measurement_params'][side]['eta_minus'] = eta
    return p

def _set_gamma(p, gamma_A, gamma_C):
    p = clone(p)
    p['substrate_params']['gamma_A'] = gamma_A
    p['substrate_params']['gamma_C'] = gamma_C
    return p

def _set_tfinal(p, t_final):
    p = clone(p)
    p.setdefault('evolution', {})
    p['evolution']['t_final'] = t_final
    return p

rows = []
for name, fn in cases:
    params = fn(base_params)
    params_path = outdir / f"params_{name}.json"
    params_path.write_text(json.dumps(params, indent=2), encoding='utf-8')
    prefix = f"03_43_slots4-8_{name}"
    cmd = [
        str(py), str(runner),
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
    summary = json.loads((outdir / f"{prefix}_summary.json").read_text(encoding='utf-8'))
    ab = summary['per_setting']['ab']['gated_probabilities']
    abp = summary['per_setting']['ab_prime']['gated_probabilities']
    apb = summary['per_setting']['a_prime_b']['gated_probabilities']
    apbp = summary['per_setting']['a_prime_b_prime']['gated_probabilities']
    rows.append({
        'case': name,
        'J_model': summary['J_model'],
        'S_model': summary['S_model'],
        'E_ab': summary['E_ab'],
        'E_ab_prime': summary['E_ab_prime'],
        'E_a_prime_b': summary['E_a_prime_b'],
        'E_a_prime_b_prime': summary['E_a_prime_b_prime'],
        'P_pp_ab': ab['++'],
        'P_p0_abp': abp['+0'],
        'P_0p_apb': apb['0+'],
        'P_pp_apbp': apbp['++'],
        'params_path': str(params_path),
    })

csv_path = outdir / 'layer_isolation.csv'
with csv_path.open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(csv_path)
