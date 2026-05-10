from __future__ import annotations

"""
Locked Bell first-principles evaluator using the entanglement UnifiedGKSLv2 adapter.

Honesty notes:
- This wrapper can now consume either canonical observed summaries or supported raw
  event tables through nist_ch_data_observed_builder_v2_DROPIN.py.
- It still does NOT reconstruct Bell events from detector waveforms.
- It does NOT fit parameters to the observed Bell counts.
"""

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, Optional

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from nist_ch_data_observed_builder_v2_DROPIN import build_observed_summary
from entanglement_sector_adapter_v1_DROPIN import EntanglementUnifiedAdapter, _jsonable


def load_json(path: Optional[str]) -> Dict[str, Any]:
    if not path:
        return {}
    return json.loads(Path(path).read_text(encoding='utf-8'))


def merge_run_ctx(observed: Dict[str, Any], extra_run_ctx: Dict[str, Any]) -> Dict[str, Any]:
    run_ctx = {
        'run_id': observed.get('run_id'),
        'window': observed.get('window'),
        'settings_counts': dict(observed.get('settings_counts', {})),
    }
    run_ctx.update(extra_run_ctx or {})
    if 'settings_counts' in extra_run_ctx:
        merged = dict(observed.get('settings_counts', {}))
        merged.update(extra_run_ctx.get('settings_counts', {}))
        run_ctx['settings_counts'] = merged
    return run_ctx


def evaluate(observed_path: str, *, window: Optional[str] = None, params_json: Optional[str] = None, run_ctx_json: Optional[str] = None) -> Dict[str, Any]:
    observed = build_observed_summary(observed_path, window=window)
    extra_run_ctx = load_json(run_ctx_json)
    params = load_json(params_json)
    run_ctx = merge_run_ctx(observed, extra_run_ctx)

    adapter = EntanglementUnifiedAdapter(run_ctx, params)
    model = adapter.compute_bell_probabilities()
    telemetry = dict(model['__telemetry__'])
    state_audit = dict(model['__state_audit__'])

    j_obs = float(observed['J_observed'])
    j_model = float(model['J_model_count'])
    delta_j = float(j_model - j_obs)
    sign_match = (j_obs > 0 and j_model > 0) or (j_obs < 0 and j_model < 0) or (j_obs == 0 and j_model == 0)

    summary = {
        'run_id': run_ctx.get('run_id'),
        'window': run_ctx.get('window'),
        'provider': model['__provider_label__'],
        'engine': telemetry.get('engine'),
        'is_real_data_eval': bool(observed.get('is_real_data', False)),
        'observed_source_label': observed.get('source_label'),
        'observed_source_path': observed.get('source_path'),
        'observed_payload_hash': observed.get('observed_payload_hash'),
        'observed_builder_mode': observed.get('builder_mode'),
        'locked_param_hash': telemetry.get('locked_param_hash'),
        'hash_verified': telemetry.get('hash_verified'),
        'J_observed': j_obs,
        'J_model': j_model,
        'J_model_prob': float(model['J_model_prob']),
        'delta_J': delta_j,
        'abs_delta_J': abs(delta_j),
        'sign_match': bool(sign_match),
        'S_model_cond': float(model['S_model_cond']) if not math.isnan(float(model['S_model_cond'])) else None,
        'settings_counts': dict(run_ctx.get('settings_counts', {})),
        'observed_terms': dict(observed.get('observed_terms', {})),
        'policy_flags': {
            'no_target_run_fit': bool(telemetry.get('no_target_run_fit', False)),
            'no_observed_probability_injection': bool(telemetry.get('no_observed_probability_injection', False)),
            'dynamic_time_model': bool(telemetry.get('dynamic_time_model', False)),
            'state_dimension': telemetry.get('state_dimension'),
        },
    }
    return {
        'summary': summary,
        'state_audit': _jsonable(state_audit),
        'telemetry': _jsonable(telemetry),
        'observed': _jsonable(observed),
        'model': _jsonable(model),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description='Run locked Bell first-principles eval against an observed Bell summary or supported raw event table.')
    ap.add_argument('--observed_path', required=True, help='Observed JSON/CSV/HDF5 path consumed by nist_ch_data_observed_builder_v2_DROPIN.py')
    ap.add_argument('--window', help='Required when observed_path is a raw event table without embedded unique window')
    ap.add_argument('--params_json', help='Locked params JSON for the entanglement adapter')
    ap.add_argument('--run_ctx_json', help='Optional extra run_ctx JSON (timing/context overrides)')
    ap.add_argument('--out_prefix', required=True, help='Output prefix for _summary/_state_audit/_telemetry JSON files')
    ap.add_argument('--print_summary', action='store_true', help='Print compact summary to stdout')
    args = ap.parse_args()

    result = evaluate(args.observed_path, window=args.window, params_json=args.params_json, run_ctx_json=args.run_ctx_json)
    prefix = Path(args.out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    (prefix.parent / f'{prefix.name}_summary.json').write_text(json.dumps(result['summary'], indent=2), encoding='utf-8')
    (prefix.parent / f'{prefix.name}_state_audit.json').write_text(json.dumps(result['state_audit'], indent=2), encoding='utf-8')
    (prefix.parent / f'{prefix.name}_telemetry.json').write_text(json.dumps(result['telemetry'], indent=2), encoding='utf-8')
    if args.print_summary:
        print(json.dumps(result['summary'], indent=2))


if __name__ == '__main__':
    main()
