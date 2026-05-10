import csv
import json
import pathlib
import subprocess
import sys

root = pathlib.Path(r"C:\Dropbox\projects\new_master_equation_with_gauga_structure_test_git")
outdir = root / "out" / "layer_isolation_allruns"
outdir.mkdir(parents=True, exist_ok=True)
py = root / ".venv" / "Scripts" / "python.exe"
runner = root / "bell_realdata_forward_runner_v2.py"
base = json.loads((root / "out" / "bell_locked_params_template_v2.json").read_text(encoding='utf-8'))

runs = [
    ('01_11', root / 'out' / 'bell_observed_summary_realdata_01_11_slots4-8.json', root / 'out' / 'bell_instance_observables_realdata_01_11_slots4-8.json'),
    ('02_54', root / 'out' / 'bell_observed_summary_realdata_02_54_slots4-8.json', root / 'out' / 'bell_instance_observables_realdata_02_54_slots4-8.json'),
    ('03_43', root / 'out' / 'bell_observed_summary_realdata_03_43_slots4-8.json', root / 'out' / 'bell_instance_observables_realdata_03_43_slots4-8.json'),
]
params = json.loads(json.dumps(base))
for side in ('detector_A', 'detector_B'):
    params['measurement_params'][side]['eta_plus'] = 1.0
    params['measurement_params'][side]['eta_minus'] = 1.0
params['substrate_params']['gamma_A'] = 0.0
params['substrate_params']['gamma_C'] = 0.0
params['evolution'] = {'t_final': 0.0}
params_path = outdir / 'params_eta1_gamma0_t0.json'
params_path.write_text(json.dumps(params, indent=2), encoding='utf-8')
rows = []
for run_id, observed, instance in runs:
    prefix = f'{run_id}_slots4-8_eta1_gamma0_t0'
    cmd = [str(py), str(runner), '--observed_summary_json', str(observed), '--params_json', str(params_path), '--instance_observables_json', str(instance), '--out_dir', str(outdir), '--out_prefix', prefix]
    cp = subprocess.run(cmd, capture_output=True, text=True)
    if cp.returncode != 0:
        print(cp.stdout)
        print(cp.stderr, file=sys.stderr)
        raise SystemExit(cp.returncode)
    summary = json.loads((outdir / f'{prefix}_summary.json').read_text(encoding='utf-8'))
    ab = summary['per_setting']['ab']['gated_probabilities']
    abp = summary['per_setting']['ab_prime']['gated_probabilities']
    apb = summary['per_setting']['a_prime_b']['gated_probabilities']
    apbp = summary['per_setting']['a_prime_b_prime']['gated_probabilities']
    rows.append({
        'run': run_id,
        'phase_mode': summary['source_observables']['metadata'].get('phase_mode'),
        'J_model': summary['J_model'],
        'S_model': summary['S_model'],
        'P_pp_ab': ab['++'],
        'P_p0_abp': abp['+0'],
        'P_0p_apb': apb['0+'],
        'P_pp_apbp': apbp['++'],
    })

csv_path = outdir / 'allruns_eta1_gamma0_t0.csv'
with csv_path.open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(csv_path)
