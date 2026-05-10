from __future__ import annotations

"""
Multi-run / multi-window Bell first-principles scorecard builder.

Honesty notes:
- This script aggregates locked evaluation summaries.
- It does not decide a performance pass by itself.
- It expects evaluation summaries already produced by run_bell_first_principles_eval_v1_DROPIN.py.
"""

import argparse
import csv
import json
from pathlib import Path
from typing import Any, Dict, List


def load_summary(path: str) -> Dict[str, Any]:
    return json.loads(Path(path).read_text(encoding='utf-8'))


def build_rows(summary_paths: List[str]) -> List[Dict[str, Any]]:
    rows = []
    for path in summary_paths:
        s = load_summary(path)
        rows.append({
            'run': s.get('run_id'),
            'window': s.get('window'),
            'J_observed': s.get('J_observed'),
            'J_model': s.get('J_model'),
            'sign_match': s.get('sign_match'),
            'abs_delta_J': s.get('abs_delta_J'),
            'params_hash': s.get('locked_param_hash'),
            'provider': s.get('provider'),
            'engine': s.get('engine'),
            'observed_source_path': s.get('observed_source_path'),
            'observed_payload_hash': s.get('observed_payload_hash'),
            'summary_path': path,
        })
    rows.sort(key=lambda r: ((r.get('run') or ''), (r.get('window') or '')))
    return rows


def write_csv(path: str, rows: List[Dict[str, Any]]) -> None:
    fieldnames = [
        'run', 'window', 'J_observed', 'J_model', 'sign_match', 'abs_delta_J',
        'params_hash', 'provider', 'engine', 'observed_source_path',
        'observed_payload_hash', 'summary_path'
    ]
    with Path(path).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for row in rows:
            w.writerow(row)


def write_md(path: str, rows: List[Dict[str, Any]]) -> None:
    total = len(rows)
    sign_matches = sum(1 for r in rows if bool(r.get('sign_match')))
    unique_hashes = sorted({str(r.get('params_hash')) for r in rows})
    lines = [
        '# BELL_FIRSTPRINCIPLES_SCORECARD_v1',
        '',
        'Honesty note: this is an aggregation of locked evaluation summaries; it is not itself a performance-pass declaration.',
        '',
        f'- rows: {total}',
        f'- sign matches: {sign_matches}/{total}',
        f'- unique params hashes: {len(unique_hashes)}',
        '',
        '| run | window | J_observed | J_model | sign_match | abs_delta_J | params_hash |',
        '|---|---|---:|---:|:---:|---:|---|',
    ]
    for r in rows:
        lines.append(
            f"| {r.get('run')} | {r.get('window')} | {r.get('J_observed')} | {r.get('J_model')} | {r.get('sign_match')} | {r.get('abs_delta_J')} | {r.get('params_hash')} |"
        )
    Path(path).write_text('\n'.join(lines) + '\n', encoding='utf-8')


def main() -> None:
    ap = argparse.ArgumentParser(description='Build BELL_FIRSTPRINCIPLES_SCORECARD_v1 from evaluation summaries.')
    ap.add_argument('--summary_json', nargs='+', required=True, help='One or more *_summary.json files')
    ap.add_argument('--out_csv', required=True, help='Output CSV path')
    ap.add_argument('--out_md', required=True, help='Output Markdown path')
    args = ap.parse_args()

    rows = build_rows(args.summary_json)
    write_csv(args.out_csv, rows)
    write_md(args.out_md, rows)


if __name__ == '__main__':
    main()
