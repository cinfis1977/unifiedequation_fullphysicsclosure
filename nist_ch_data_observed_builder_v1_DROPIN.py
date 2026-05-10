from __future__ import annotations

"""
Observed-data canonicalizer / builder for Bell CH/Eberhard evaluation.

Honesty notes:
- This script does NOT reconstruct Bell events from raw HDF5 logs.
- It canonicalizes already-built observed Bell summaries into a stable interface
  for the first-principles evaluator.
- Supported inputs are intentionally minimal and explicit.
- No fitting, no slot-seeding of the model, no observed-probability injection.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from typing import Any, Dict, Mapping, Optional

WINDOW_ALIASES = {
    'slot6': 'slot6',
    'slots5-7': 'slots5-7',
    'slots5–7': 'slots5-7',
    'slots4-8': 'slots4-8',
    'slots4–8': 'slots4-8',
}

SETTING_COUNT_ALIASES = {
    '00': ('00', 'ab', 'N_ab', 'trials_ab'),
    '01': ('01', 'abp', 'ab_prime', 'N_abp', 'N_ab_prime', 'trials_abp'),
    '10': ('10', 'apb', 'ap_b', 'N_apb', 'N_ap_b', 'trials_apb'),
    '11': ('11', 'apbp', 'ap_bp', 'N_apbp', 'N_ap_bp', 'trials_apbp'),
}

TERM_ALIASES = {
    'N_pp_ab': ('N_pp_ab', 'pp_ab', 'Nplusplus_ab'),
    'N_p0_abp': ('N_p0_abp', 'p0_abp', 'Nplus0_abp'),
    'N_0p_apb': ('N_0p_apb', '0p_apb', 'N0plus_apb'),
    'N_pp_apbp': ('N_pp_apbp', 'pp_apbp', 'Nplusplus_apbp'),
}


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _first_float(mapping: Mapping[str, Any], aliases, default: Optional[float] = None) -> Optional[float]:
    for key in aliases:
        if key in mapping and mapping[key] is not None:
            return float(mapping[key])
    return default


def _normalize_window(value: Optional[str]) -> Optional[str]:
    if value is None:
        return None
    return WINDOW_ALIASES.get(str(value), str(value))


def _canonicalize_payload(payload: Mapping[str, Any], source_path: Optional[str]) -> Dict[str, Any]:
    counts_src = payload.get('counts', payload)
    settings_src = payload.get('settings_counts', payload)

    observed_terms = {
        key: int(round(_first_float(counts_src, aliases, 0.0) or 0.0))
        for key, aliases in TERM_ALIASES.items()
    }
    settings_counts = {
        sp: int(round(_first_float(settings_src, aliases, 0.0) or 0.0))
        for sp, aliases in SETTING_COUNT_ALIASES.items()
    }

    run_id = payload.get('run_id') or payload.get('run') or payload.get('dataset')
    window = _normalize_window(payload.get('window'))
    is_real_data = bool(payload.get('is_real_data', True))
    source_label = payload.get('source_label', 'observed_builder_input')

    j_observed = (
        observed_terms['N_pp_ab']
        - observed_terms['N_p0_abp']
        - observed_terms['N_0p_apb']
        - observed_terms['N_pp_apbp']
    )

    out = {
        'run_id': run_id,
        'window': window,
        'is_real_data': is_real_data,
        'source_label': source_label,
        'source_path': source_path,
        'observed_terms': observed_terms,
        'settings_counts': settings_counts,
        'J_observed': int(j_observed),
        'trials_valid': payload.get('trials_valid'),
        'dropped_invalid': payload.get('dropped_invalid'),
        'notes': payload.get('notes'),
    }
    blob = json.dumps(out, sort_keys=True, separators=(',', ':')).encode('utf-8')
    out['observed_payload_hash'] = _sha256_bytes(blob)
    out['observed_counts_complete'] = all(v >= 0 for v in observed_terms.values())
    return out


def _from_json(path: Path) -> Dict[str, Any]:
    payload = json.loads(path.read_text(encoding='utf-8'))
    return _canonicalize_payload(payload, str(path))


def _from_csv(path: Path) -> Dict[str, Any]:
    rows = list(csv.DictReader(path.read_text(encoding='utf-8').splitlines()))
    if not rows:
        raise ValueError('Observed CSV has no rows.')
    run_ids = {row.get('run_id') or row.get('run') or '' for row in rows}
    windows = {_normalize_window(row.get('window')) or '' for row in rows}
    run_id = next(iter([x for x in run_ids if x])) if any(run_ids) else None
    window = next(iter([x for x in windows if x])) if any(windows) else None

    counts = {}
    settings_counts = {}
    for row in rows:
        term = row.get('term') or row.get('name') or row.get('key')
        value = row.get('count') or row.get('value') or row.get('n')
        if term is None or value is None:
            continue
        if term in TERM_ALIASES:
            counts[term] = int(round(float(value)))
        elif term in {'00', '01', '10', '11', 'ab', 'abp', 'apb', 'apbp', 'N_ab', 'N_abp', 'N_apb', 'N_apbp'}:
            settings_counts[term] = int(round(float(value)))

    payload = {
        'run_id': run_id,
        'window': window,
        'counts': counts,
        'settings_counts': settings_counts,
        'is_real_data': True,
        'source_label': 'observed_csv',
    }
    return _canonicalize_payload(payload, str(path))


def build_observed_summary(path: str) -> Dict[str, Any]:
    p = Path(path)
    if p.suffix.lower() == '.json':
        return _from_json(p)
    if p.suffix.lower() == '.csv':
        return _from_csv(p)
    raise ValueError(f'Unsupported observed input format: {p.suffix}')


def main() -> None:
    ap = argparse.ArgumentParser(description='Canonicalize observed Bell CH/Eberhard summary for evaluator input.')
    ap.add_argument('--in_path', required=True, help='Observed JSON or CSV path')
    ap.add_argument('--out_json', help='Write canonicalized observed summary JSON here')
    ap.add_argument('--print_summary', action='store_true', help='Print compact summary to stdout')
    args = ap.parse_args()

    out = build_observed_summary(args.in_path)
    if args.out_json:
        Path(args.out_json).write_text(json.dumps(out, indent=2), encoding='utf-8')
    if args.print_summary or not args.out_json:
        print(json.dumps({
            'run_id': out['run_id'],
            'window': out['window'],
            'J_observed': out['J_observed'],
            'settings_counts': out['settings_counts'],
            'observed_payload_hash': out['observed_payload_hash'],
            'is_real_data': out['is_real_data'],
        }, indent=2))


if __name__ == '__main__':
    main()
