import json
import pathlib
import subprocess
import sys

root = pathlib.Path(r"C:\Dropbox\projects\new_master_equation_with_gauga_structure_test_git")
outdir = root / "out" / "layer_isolation_slots4_8_allruns"
outdir.mkdir(parents=True, exist_ok=True)
py = root / ".venv" / "Scripts" / "python.exe"
runner = root / "bell_realdata_forward_runner_v2.py"
base_params = json.loads((root / "out" / "bell_locked_params_template_v2.json").read_text(encoding='utf-8'))

runs = [
    ('01_11', root / 'out' / 'bell_observed_summary_realdata_01_11_slots4-8.json', root / 'out' / 'bell_instance_observables_realdata_01_11_slots4-8.json'),
    ('02_54', root / 'out' / 'bell_observed_summary_realdata_02_54_slots4-8.json', root / 'out' / 'bell_instance_observables_realdata_02_54_slots4-8.json'),
    ('03_43', root / 'out' / 'bell_observed_summary_realdata_03_43_slots4-8.json', root / 'out' / 'bell_instance_observables_realdata_03_43_slots4-8.json'),
]

def clone(x):
    return json.loads(json.dumps(x))

def set_eta(p, eta):
    p = clone(p)
    for side in ('detector_A', 'detector_B'):
        p['measurement_params'][side]['eta_plus'] = eta
        p['measurement_params'][side]['eta_minus'] = eta
    return p

def set_gamma(p, gamma_A, gamma_C):
    p = clone(p)
    p['substrate_params']['gamma_A'] = gamma_A
    p['substrate_params']['gamma_C'] = gamma_C
    return p

def set_tfinal(p, t_final):
    p = clone(p)
    p.setdefault('evolution', {})
    p['evolution']['t_final'] = t_final
    return p

cases = [
    ('baseline', lambda p: p),
    ('eta1', lambda p: set_eta(p, 1.0)),
    ('eta1_gamma0', lambda p: set_gamma(set_eta(p, 1.0), 0.0, 0.0)),
    ('eta1_gamma0_t0', lambda p: set_tfinal(set_gamma(set_eta(p, 1.0), 0.0, 0.0), 0.0)),
]
for run_id, observed, instance in runs:
    for case_name, fn in cases:
        params = fn(base_params)
        params_path = outdir / f'params_{case_name}.json'
        params_path.write_text(json.dumps(params, indent=2), encoding='utf-8')
        prefix = f'{run_id}_slots4-8_{case_name}'
        cmd = [str(py), str(runner), '--observed_summary_json', str(observed), '--params_json', str(params_path), '--instance_observables_json', str(instance), '--out_dir', str(outdir), '--out_prefix', prefix]
        cp = subprocess.run(cmd, capture_output=True, text=True)
        if cp.returncode != 0:
            print(cp.stdout)
            print(cp.stderr, file=sys.stderr)
            raise SystemExit(cp.returncode)
print(outdir)
