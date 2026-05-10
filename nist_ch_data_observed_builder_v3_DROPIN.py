from __future__ import annotations

"""
Observed-data canonicalizer / builder for Bell CH/Eberhard evaluation (v3).

What is new in v3
-----------------
- Supports the actual NIST processed-compressed HDF5 layout seen in the repo:
    alice/settings, bob/settings, alice/clicks, bob/clicks, config/*
- Interprets click words as 16-bit slot masks and window groupings as bit selections.
- Interprets settings as either direct {0,1} or one-hot/bitflag {1,2} with rare
  anomalous {0,3} entries dropped as invalid.

Honesty notes
-------------
- This still does NOT reconstruct Bell events from waveforms / analog traces.
- It works at the processed-compressed build.hdf5 level.
- The chosen semantics are those documented by NIST for processed-compressed files:
  settings and 16-slot click words. If a particular file family deviates from that,
  this builder must be revised.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from typing import Any, Dict, Iterable, Mapping, Optional, Tuple

import h5py
import numpy as np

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

WINDOW_TO_SLOTS = {
    'slot6': {6},
    'slots5-7': {5, 6, 7},
    'slots4-8': {4, 5, 6, 7, 8},
}

RAW_ALIASES = {
    'alice_setting': ('alice_setting', 'a_setting', 'setting_a', 'alice_basis', 'alice_choice'),
    'bob_setting': ('bob_setting', 'b_setting', 'setting_b', 'bob_basis', 'bob_choice'),
    'alice_click': ('alice_click', 'a_click', 'alice_plus', 'a_plus', 'alice_outcome', 'outcome_a'),
    'bob_click': ('bob_click', 'b_click', 'bob_plus', 'b_plus', 'bob_outcome', 'outcome_b'),
    'slot': ('slot', 'time_slot', 'bin', 'window_slot'),
    'valid': ('valid', 'is_valid', 'trial_valid'),
    'run_id': ('run_id', 'run', 'dataset'),
}


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _first_float(mapping: Mapping[str, Any], aliases, default: Optional[float] = None) -> Optional[float]:
    for key in aliases:
        if key in mapping and mapping[key] is not None and mapping[key] != '':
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
        'builder_mode': payload.get('builder_mode'),
        'processing_metadata': payload.get('processing_metadata'),
    }
    blob = json.dumps(out, sort_keys=True, separators=(',', ':')).encode('utf-8')
    out['observed_payload_hash'] = _sha256_bytes(blob)
    out['observed_counts_complete'] = all(v >= 0 for v in observed_terms.values())
    return out


def _choose_key(keys: Iterable[str], aliases: Tuple[str, ...]) -> Optional[str]:
    s = set(keys)
    for alias in aliases:
        if alias in s:
            return alias
    return None


def _decode_settings(values: np.ndarray) -> Tuple[np.ndarray, np.ndarray, Dict[str, Any]]:
    arr = np.asarray(values).reshape(-1).astype(np.uint8)
    uniq = sorted(int(x) for x in np.unique(arr))

    # Direct 0/1 coding
    if set(uniq).issubset({0, 1}):
        decoded = arr.astype(np.int8)
        valid = np.isin(arr, [0, 1])
        info = {'setting_encoding': 'direct_binary_0_1', 'raw_unique': uniq}
        return decoded, valid, info

    # One-hot/bitflag coding: 1 -> setting 0, 2 -> setting 1, rare 0/3 invalid
    bit0 = (arr & np.uint8(0b0001)) != 0
    bit1 = (arr & np.uint8(0b0010)) != 0
    valid = bit0 ^ bit1
    decoded = np.full(arr.shape, -1, dtype=np.int8)
    decoded[bit0 & ~bit1] = 0
    decoded[bit1 & ~bit0] = 1
    info = {'setting_encoding': 'onehot_bitflag_low2bits', 'raw_unique': uniq}
    return decoded, valid, info


def _window_mask(window: str) -> np.uint16:
    slots = WINDOW_TO_SLOTS[_normalize_window(window)]
    mask = 0
    for s in slots:
        if not (1 <= int(s) <= 16):
            raise ValueError(f'Invalid slot number: {s!r}')
        mask |= (1 << (int(s) - 1))
    return np.uint16(mask)


def _click_words_to_plus(click_words: np.ndarray, window: str) -> np.ndarray:
    arr = np.asarray(click_words).reshape(-1).astype(np.uint16)
    mask = _window_mask(window)
    return ((arr & mask) != 0)


def _normalize_valid(values: Optional[np.ndarray], n: int) -> np.ndarray:
    if values is None:
        return np.ones(n, dtype=bool)
    uniq = sorted({int(x) for x in np.asarray(values).reshape(-1).tolist()})
    if set(uniq).issubset({0, 1}):
        return np.asarray(values).reshape(-1).astype(np.uint8).astype(bool)
    raise ValueError(f"Unsupported valid flag codes: {uniq!r}; expected binary 0/1.")


def _build_from_raw_arrays(arrs: Dict[str, np.ndarray], source_path: str, window: str, *, builder_mode: str, processing_metadata: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    window = _normalize_window(window or 'slots4-8')
    a_set_raw = np.asarray(arrs['alice_setting']).reshape(-1)
    b_set_raw = np.asarray(arrs['bob_setting']).reshape(-1)
    a_click_raw = np.asarray(arrs['alice_click']).reshape(-1)
    b_click_raw = np.asarray(arrs['bob_click']).reshape(-1)
    lengths = {
        'alice_setting': int(len(a_set_raw)),
        'bob_setting': int(len(b_set_raw)),
        'alice_click': int(len(a_click_raw)),
        'bob_click': int(len(b_click_raw)),
    }
    n = min(lengths.values())
    if n <= 0:
        raise ValueError('Raw arrays are empty.')
    a_set_raw = a_set_raw[:n]
    b_set_raw = b_set_raw[:n]
    a_click_raw = a_click_raw[:n]
    b_click_raw = b_click_raw[:n]

    a_set, a_valid_setting, a_info = _decode_settings(a_set_raw)
    b_set, b_valid_setting, b_info = _decode_settings(b_set_raw)
    a_plus = _click_words_to_plus(a_click_raw, window)
    b_plus = _click_words_to_plus(b_click_raw, window)

    valid_extra_arr = np.asarray(arrs['valid']).reshape(-1)[:n] if arrs.get('valid') is not None else None
    valid_extra = _normalize_valid(valid_extra_arr, n)
    valid = a_valid_setting & b_valid_setting & valid_extra

    dropped_invalid = int((~valid).sum())
    trials_valid = int(valid.sum())

    a_set_w = a_set[valid]
    b_set_w = b_set[valid]
    a_plus_w = a_plus[valid]
    b_plus_w = b_plus[valid]

    settings_counts = {
        '00': int(((a_set_w == 0) & (b_set_w == 0)).sum()),
        '01': int(((a_set_w == 0) & (b_set_w == 1)).sum()),
        '10': int(((a_set_w == 1) & (b_set_w == 0)).sum()),
        '11': int(((a_set_w == 1) & (b_set_w == 1)).sum()),
    }

    observed_terms = {
        'N_pp_ab': int(((a_set_w == 0) & (b_set_w == 0) & a_plus_w & b_plus_w).sum()),
        'N_p0_abp': int(((a_set_w == 0) & (b_set_w == 1) & a_plus_w & (~b_plus_w)).sum()),
        'N_0p_apb': int(((a_set_w == 1) & (b_set_w == 0) & (~a_plus_w) & b_plus_w).sum()),
        'N_pp_apbp': int(((a_set_w == 1) & (b_set_w == 1) & a_plus_w & b_plus_w).sum()),
    }

    run_ids = arrs.get('run_id')
    run_id = None
    if run_ids is not None:
        run_ids = np.asarray(run_ids).reshape(-1)
        if len(run_ids):
            run_id = str(run_ids[0])

    out = {
        'run_id': run_id or Path(source_path).stem,
        'window': window,
        'is_real_data': True,
        'source_label': 'raw_event_table_builder_v3',
        'source_path': source_path,
        'builder_mode': builder_mode,
        'processing_metadata': {
            **(processing_metadata or {}),
            'raw_array_lengths': lengths,
            'aligned_length_used': int(n),
        },
        'observed_terms': observed_terms,
        'settings_counts': settings_counts,
        'J_observed': int(observed_terms['N_pp_ab'] - observed_terms['N_p0_abp'] - observed_terms['N_0p_apb'] - observed_terms['N_pp_apbp']),
        'trials_valid': trials_valid,
        'dropped_invalid': dropped_invalid,
        'notes': 'Built from processed event/click semantics, not waveform reconstruction.',
    }
    blob = json.dumps(out, sort_keys=True, separators=(',', ':')).encode('utf-8')
    out['observed_payload_hash'] = _sha256_bytes(blob)
    out['observed_counts_complete'] = True
    out['decode_diagnostics'] = {
        'alice': a_info,
        'bob': b_info,
        'alice_invalid_settings': int((~a_valid_setting).sum()),
        'bob_invalid_settings': int((~b_valid_setting).sum()),
        'window_mask_uint16': int(_window_mask(window)),
    }
    return out


def _from_json(path: Path) -> Dict[str, Any]:
    payload = json.loads(path.read_text(encoding='utf-8'))
    return _canonicalize_payload(payload, str(path))


def _csv_is_canonical(rows) -> bool:
    if not rows:
        return False
    cols = set(rows[0].keys())
    return any(alias in cols for aliases in TERM_ALIASES.values() for alias in aliases)


def _from_csv(path: Path, window: Optional[str]) -> Dict[str, Any]:
    rows = list(csv.DictReader(path.read_text(encoding='utf-8').splitlines()))
    if not rows:
        raise ValueError('CSV has no rows.')
    if _csv_is_canonical(rows):
        run_ids = {row.get('run_id') or row.get('run') or '' for row in rows}
        windows = {_normalize_window(row.get('window')) or '' for row in rows}
        run_id = next(iter([x for x in run_ids if x])) if any(run_ids) else None
        payload = {
            'run_id': run_id,
            'window': next(iter([x for x in windows if x])) if any(windows) else window,
            'is_real_data': True,
        }
        merged = dict(payload)
        for row in rows:
            merged.update({k: v for k, v in row.items() if v not in (None, '')})
        return _canonicalize_payload(merged, str(path))

    cols = set(rows[0].keys())
    arrs = {}
    for field, aliases in RAW_ALIASES.items():
        key = _choose_key(cols, aliases)
        if key is None:
            if field == 'valid':
                arrs[field] = None
                continue
            if field == 'run_id':
                arrs[field] = np.array([path.stem] * len(rows), dtype=object)
                continue
            raise ValueError(f"Raw CSV missing required field for {field!r}; aliases={aliases!r}")
        if field == 'run_id':
            arrs[field] = np.array([row.get(key) for row in rows], dtype=object)
        else:
            arrs[field] = np.array([int(row.get(key, 0)) for row in rows], dtype=int)
    return _build_from_raw_arrays(arrs, str(path), _normalize_window(window or 'slots4-8'), builder_mode='csv_event_table_v3')


def _dataset_to_array(ds: h5py.Dataset) -> np.ndarray:
    return np.asarray(ds[()])


def _try_nist_processed_h5(f: h5py.File, path: Path, window: Optional[str]) -> Optional[Dict[str, Any]]:
    required = ['alice/settings', 'bob/settings', 'alice/clicks', 'bob/clicks']
    if not all(k in f for k in required):
        return None
    arrs = {
        'alice_setting': _dataset_to_array(f['alice/settings']),
        'bob_setting': _dataset_to_array(f['bob/settings']),
        'alice_click': _dataset_to_array(f['alice/clicks']),
        'bob_click': _dataset_to_array(f['bob/clicks']),
        'valid': None,
        'run_id': np.array([path.stem], dtype=object),
    }
    meta: Dict[str, Any] = {}
    for side in ['alice', 'bob']:
        for name in ['bitoffset', 'pk', 'radius']:
            key = f'config/{side}/{name}'
            if key in f:
                try:
                    meta[f'{side}_{name}'] = int(np.asarray(f[key][()]).item())
                except Exception:
                    pass
    for side in ['alice', 'bob']:
        key = f'{side}/badSyncInfo'
        if key in f:
            ds = f[key]
            meta[f'{side}_badSyncInfo_shape'] = list(ds.shape)
    if 'alice/laserPulseNumber' in f:
        meta['alice_laserPulseNumber_len'] = int(np.asarray(f['alice/laserPulseNumber']).shape[0])
    if 'bob/laserPulseNumber' in f:
        meta['bob_laserPulseNumber_len'] = int(np.asarray(f['bob/laserPulseNumber']).shape[0])
    if 'alice/phase' in f:
        meta['alice_phase_len'] = int(np.asarray(f['alice/phase']).shape[0])
    if 'bob/phase' in f:
        meta['bob_phase_len'] = int(np.asarray(f['bob/phase']).shape[0])

    return _build_from_raw_arrays(
        arrs,
        str(path),
        _normalize_window(window or 'slots4-8'),
        builder_mode='nist_processed_compressed_hdf5_v3',
        processing_metadata=meta,
    )


def _from_h5(path: Path, window: Optional[str]) -> Dict[str, Any]:
    with h5py.File(path, 'r') as f:
        # 1) Actual NIST processed-compressed HDF5 layout
        out = _try_nist_processed_h5(f, path, window)
        if out is not None:
            return out

        # 2) Structured event dataset fallback
        if 'events' in f and isinstance(f['events'], h5py.Dataset) and f['events'].dtype.names:
            ds = f['events']
            names = set(ds.dtype.names)
            arrs: Dict[str, Any] = {}
            for field, aliases in RAW_ALIASES.items():
                key = _choose_key(names, aliases)
                if key is None:
                    if field == 'valid':
                        arrs[field] = None
                        continue
                    if field == 'run_id':
                        arrs[field] = np.array([path.stem] * len(ds), dtype=object)
                        continue
                    raise ValueError(f"Structured HDF5 events dataset missing field for {field!r}; aliases={aliases!r}")
                arrs[field] = ds[key]
            return _build_from_raw_arrays(arrs, str(path), _normalize_window(window or 'slots4-8'), builder_mode='structured_hdf5_events_v3')

        # 3) Flat root-level dataset fallback
        root_keys = list(f.keys())
        arrs = {}
        for field, aliases in RAW_ALIASES.items():
            key = _choose_key(root_keys, aliases)
            if key is None:
                if field == 'valid':
                    arrs[field] = None
                    continue
                if field == 'run_id':
                    first_ds = next(iter([f[k] for k in root_keys if isinstance(f[k], h5py.Dataset)]), None)
                    n = len(first_ds) if first_ds is not None and getattr(first_ds, 'shape', None) else 1
                    arrs[field] = np.array([path.stem] * n, dtype=object)
                    continue
                raise ValueError(f"HDF5 file missing required dataset for {field!r}; aliases={aliases!r}")
            arr = _dataset_to_array(f[key])
            if field == 'run_id':
                if np.ndim(arr) == 0:
                    arrs[field] = np.array([str(arr)] * len(arrs.get('slot', arr)), dtype=object)
                else:
                    arrs[field] = arr.astype(object)
            else:
                arrs[field] = arr
        return _build_from_raw_arrays(arrs, str(path), _normalize_window(window or 'slots4-8'), builder_mode='flat_hdf5_datasets_v3')


def build_observed_summary(input_path: str, *, window: Optional[str] = None) -> Dict[str, Any]:
    path = Path(input_path)
    suffix = path.suffix.lower()
    if suffix == '.json':
        return _from_json(path)
    if suffix == '.csv':
        return _from_csv(path, window)
    if suffix in {'.h5', '.hdf5'}:
        return _from_h5(path, window)
    raise ValueError(f'Unsupported input type: {path.name}')


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('--in_path', required=True)
    ap.add_argument('--window', default='slots4-8')
    ap.add_argument('--out_json', required=True)
    args = ap.parse_args()

    out = build_observed_summary(args.in_path, window=args.window)
    Path(args.out_json).write_text(json.dumps(out, indent=2, sort_keys=True), encoding='utf-8')
    print(f'[OK] wrote: {args.out_json}')


if __name__ == '__main__':
    main()
