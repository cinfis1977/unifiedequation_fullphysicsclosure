import json
import math
import pathlib
import sys
import numpy as np

root = pathlib.Path(r"C:\Dropbox\projects\new_master_equation_with_gauga_structure_test_git")
sys.path.insert(0, str(root))

from bell_realdata_forward_runner_v2 import _coerce_instance_observables, _coerce_measurement_params, _coerce_bridge_params
from bell_source_builder_v2 import BASIS_INDEX, build_source_coefficients
from bell_measurement_builder_v2 import build_measurement_result, MeasurementInterfaceParams, LocalDetectorEfficiencies

params_payload = json.loads((root / 'out' / 'bell_locked_params_template_v2.json').read_text(encoding='utf-8'))
bridge = _coerce_bridge_params(params_payload['bridge_params'])
meas = _coerce_measurement_params(params_payload['measurement_params'])
meas_eta1 = MeasurementInterfaceParams(
    setting_angle_map_A=meas.setting_angle_map_A,
    setting_angle_map_B=meas.setting_angle_map_B,
    detector_A=LocalDetectorEfficiencies.symmetric(1.0),
    detector_B=LocalDetectorEfficiencies.symmetric(1.0),
    eps=meas.eps,
)

runs = ['01_11', '02_54', '03_43']
out_rows = []
for run in runs:
    instance_payload = json.loads((root / 'out' / f'bell_instance_observables_realdata_{run}_slots4-8.json').read_text(encoding='utf-8'))
    obs = _coerce_instance_observables(instance_payload)
    coeffs = build_source_coefficients(obs, bridge)
    p_pair = float(coeffs.A_s)
    p_vac = max(0.0, min(1.0, 1.0 - p_pair))
    p_same = p_pair * max(0.0, min(1.0, coeffs.Delta_same))
    p_odd = max(0.0, p_pair - p_same)
    coh = max(0.0, min(1.0, coeffs.kappa_src))
    
    i_00 = BASIS_INDEX['00']; i_pp = BASIS_INDEX['++']; i_pm = BASIS_INDEX['+-']; i_mp = BASIS_INDEX['-+']; i_mm = BASIS_INDEX['--']
    def rho_zero(): return np.zeros((9,9), dtype=np.complex128)
    rho_vac = rho_zero(); rho_vac[i_00, i_00] = 1.0
    a = math.sqrt(0.5 * (1.0 + coeffs.epsilon_s))
    b = math.sqrt(0.5 * (1.0 - coeffs.epsilon_s)) * np.exp(1j * coeffs.chi_s)
    psi_odd = np.zeros(9, dtype=np.complex128); psi_odd[i_pm] = a; psi_odd[i_mp] = -b
    rho_odd_coh = np.outer(psi_odd, psi_odd.conj())
    rho_odd_mix = rho_zero(); rho_odd_mix[i_pm, i_pm] = abs(a)**2; rho_odd_mix[i_mp, i_mp] = abs(b)**2
    psi_same = np.zeros(9, dtype=np.complex128); psi_same[i_pp] = 1 / math.sqrt(2); psi_same[i_mm] = np.exp(1j * coeffs.chi_s) / math.sqrt(2)
    rho_same = np.outer(psi_same, psi_same.conj())
    components = {
        'vacuum_weighted': p_vac * rho_vac,
        'odd_coherent_weighted': p_odd * coh * rho_odd_coh,
        'odd_mixed_weighted': p_odd * (1.0 - coh) * rho_odd_mix,
        'same_weighted': p_same * rho_same,
    }
    for setting, sa, sb in [('ab','a','b'), ('a_prime_b_prime','a_prime','b_prime')]:
        total_pp = 0.0
        comp_pp = {}
        for cname, rho in components.items():
            mr = build_measurement_result(rho, sa, sb, meas_eta1, validate=False)
            pp = float(mr.probabilities['++'])
            comp_pp[cname] = pp
            total_pp += pp
        for cname, pp in comp_pp.items():
            out_rows.append({
                'run': run,
                'phase_mode': obs.source.metadata.get('phase_mode'),
                'setting': setting,
                'component': cname,
                'P_pp_component': pp,
                'P_pp_total': total_pp,
                'share_of_total_pp': (pp / total_pp) if total_pp > 0 else 0.0,
                'p_same': p_same,
                'p_odd': p_odd,
                'coh': coh,
            })

out = root / 'out' / 'component_decomp_allruns' / 'p_pp_components_slots4-8_eta1_t0.csv'
import csv
with out.open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
    w.writeheader(); w.writerows(out_rows)
print(out)
