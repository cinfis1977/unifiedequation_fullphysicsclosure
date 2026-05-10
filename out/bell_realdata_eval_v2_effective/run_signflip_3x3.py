import json
import itertools
import pathlib
import csv
import re

root = pathlib.Path(r"C:\Dropbox\projects\new_master_equation_with_gauga_structure_test_git")
summary_dir = root / 'out' / 'bell_realdata_eval_v2_effective'
files = sorted(summary_dir.glob('*_effective_summary.json'))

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
for p in files:
    s = json.loads(p.read_text(encoding='utf-8'))
    m = re.search(r'(\d{2}_\d{2})', s['run'])
    run = m.group(1) if m else s['run']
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
        rows.append({'run': run, 'window': s['window'], 'flip_A': flip_a, 'flip_B': flip_b, 'J_remapped': J, 'source_file': str(p)})

out = root / 'out' / 'bell_realdata_eval_v2_effective' / 'global_sign_flip_scan_3x3.csv'
with out.open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(out)
