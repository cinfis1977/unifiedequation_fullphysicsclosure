import json
import itertools
import pathlib

root = pathlib.Path(r"C:\Dropbox\projects\new_master_equation_with_gauga_structure_test_git")
base_dir = root / 'out' / 'layer_isolation_allruns'
runs = ['01_11', '02_54', '03_43']

def flip_outcome(label, flip_a, flip_b):
    a, b = label[0], label[1]
    if flip_a:
        if a == '+': a = '-'
        elif a == '-': a = '+'
    if flip_b:
        if b == '+': b = '-'
        elif b == '-': b = '+'
    return a + b

rows = []
for run in runs:
    p = base_dir / f'{run}_slots4-8_eta1_gamma0_t0_summary.json'
    s = json.loads(p.read_text(encoding='utf-8'))
    per = s['per_setting']
    for flip_a, flip_b in itertools.product([False, True], repeat=2):
        remapped = {}
        for key in ('ab','ab_prime','a_prime_b','a_prime_b_prime'):
            gp = per[key]['gated_probabilities']
            new = {lab: 0.0 for lab in gp.keys()}
            for lab, val in gp.items():
                new[flip_outcome(lab, flip_a, flip_b)] += float(val)
            remapped[key] = new
        J = remapped['ab']['++'] - remapped['ab_prime']['+0'] - remapped['a_prime_b']['0+'] - remapped['a_prime_b_prime']['++']
        rows.append({
            'run': run,
            'flip_A': flip_a,
            'flip_B': flip_b,
            'J_model_remapped': J,
            'ab_pp': remapped['ab']['++'],
            'abp_p0': remapped['ab_prime']['+0'],
            'apb_0p': remapped['a_prime_b']['0+'],
            'apbp_pp': remapped['a_prime_b_prime']['++'],
        })

import csv
out = root / 'out' / 'layer_isolation_allruns' / 'global_sign_flip_scan.csv'
with out.open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(out)
