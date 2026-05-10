from __future__ import annotations

"""
bell_scorecard_v2.py
====================

Multi-run / multi-window scorecard builder for Bell first-principles evaluation.

Role
----
This script consumes one or more Bell evaluation *_summary.json files and builds:
- BELL_FIRSTPRINCIPLES_SCORECARD_v2.csv
- BELL_FIRSTPRINCIPLES_SCORECARD_v2.md

Minimum paper-aligned columns
-----------------------------
- run
- window
- J_observed
- J_model
- sign_match
- abs_delta_J
- params_hash

Honest scope
------------
This file is a scorecard builder only.
It does NOT parse raw NIST data, does NOT run the Bell forward model, and does
NOT declare a performance pass by itself.
"""

import argparse
import csv
import glob
import json
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence


DEFAULT_RUN_ORDER = ["01_11", "02_54", "03_43"]
DEFAULT_WINDOW_ORDER = ["slot6", "slots5-7", "slots4-8"]


@dataclass(frozen=True)
class ScorecardRow:
    source_file: str
    run: str
    window: str
    run_id: str
    phase_mode: str | None
    provider: str | None
    engine: str | None
    is_real_data_eval: bool | None
    observed_source_label: str | None
    observed_source_path: str | None
    observed_payload_hash: str | None
    observed_builder_mode: str | None
    params_hash: str
    hash_verified: bool | None
    J_observed: float
    J_model: float
    delta_J: float
    abs_delta_J: float
    sign_match: bool
    J_model_prob: float | None
    S_model_cond: float | None
    settings_counts_00: int | None
    settings_counts_01: int | None
    settings_counts_10: int | None
    settings_counts_11: int | None
    N_pp_ab: float | None
    N_p0_abp: float | None
    N_0p_apb: float | None
    N_pp_apbp: float | None
    no_target_run_fit: bool | None
    no_observed_probability_injection: bool | None
    dynamic_time_model: bool | None
    state_dimension: int | None

    def to_csv_dict(self) -> dict[str, Any]:
        return {
            "run": self.run,
            "window": self.window,
            "run_id": self.run_id,
            "phase_mode": self.phase_mode,
            "provider": self.provider,
            "engine": self.engine,
            "is_real_data_eval": self.is_real_data_eval,
            "observed_source_label": self.observed_source_label,
            "observed_source_path": self.observed_source_path,
            "observed_payload_hash": self.observed_payload_hash,
            "observed_builder_mode": self.observed_builder_mode,
            "params_hash": self.params_hash,
            "hash_verified": self.hash_verified,
            "J_observed": self.J_observed,
            "J_model": self.J_model,
            "delta_J": self.delta_J,
            "abs_delta_J": self.abs_delta_J,
            "sign_match": self.sign_match,
            "J_model_prob": self.J_model_prob,
            "S_model_cond": self.S_model_cond,
            "settings_counts_00": self.settings_counts_00,
            "settings_counts_01": self.settings_counts_01,
            "settings_counts_10": self.settings_counts_10,
            "settings_counts_11": self.settings_counts_11,
            "N_pp_ab": self.N_pp_ab,
            "N_p0_abp": self.N_p0_abp,
            "N_0p_apb": self.N_0p_apb,
            "N_pp_apbp": self.N_pp_apbp,
            "no_target_run_fit": self.no_target_run_fit,
            "no_observed_probability_injection": self.no_observed_probability_injection,
            "dynamic_time_model": self.dynamic_time_model,
            "state_dimension": self.state_dimension,
            "source_file": self.source_file,
        }


def _load_json(path: str | Path) -> Any:
    with Path(path).open("r", encoding="utf-8") as f:
        return json.load(f)


def _require(mapping: Mapping[str, Any], key: str) -> Any:
    if key not in mapping:
        raise KeyError(f"Missing required key {key!r}.")
    return mapping[key]


def _coerce_float(x: Any, name: str) -> float:
    value = float(x)
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {x!r}.")
    return value


def _coerce_optional_float(x: Any, name: str) -> float | None:
    if x is None:
        return None
    try:
        value = float(x)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(value):
        return None
    return value


def _coerce_optional_int(x: Any, name: str) -> int | None:
    if x is None:
        return None
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


def _coerce_optional_bool(x: Any) -> bool | None:
    if x is None:
        return None
    if isinstance(x, bool):
        return x
    if isinstance(x, (int, float)):
        return bool(x)
    if isinstance(x, str):
        lx = x.strip().lower()
        if lx in {"true", "1", "yes"}:
            return True
        if lx in {"false", "0", "no"}:
            return False
    return None


def _sign(x: float, eps: float = 1.0e-15) -> int:
    if x > eps:
        return 1
    if x < -eps:
        return -1
    return 0


def _infer_run_from_text(text: str) -> str | None:
    m = re.search(r"(?<!\d)(\d{2}_\d{2})(?!\d)", text)
    if m:
        return m.group(1)
    return None


def _extract_run(payload: Mapping[str, Any]) -> str:
    for key in ("run", "run_label", "run_name"):
        if key in payload and payload[key] is not None:
            run = str(payload[key])
            inferred = _infer_run_from_text(run)
            if inferred is not None:
                return inferred
            return run

    for key in ("run_id", "observed_source_path", "source_file"):
        if key in payload and payload[key] is not None:
            inferred = _infer_run_from_text(str(payload[key]))
            if inferred is not None:
                return inferred

    raise KeyError("Could not infer 'run' from summary payload.")


def _extract_window(payload: Mapping[str, Any]) -> str:
    for key in ("window", "slot_window"):
        if key in payload and payload[key] is not None:
            return str(payload[key])
    raise KeyError("Could not find 'window' in summary payload.")


def _extract_params_hash(payload: Mapping[str, Any]) -> str:
    for key in ("params_hash", "locked_param_hash"):
        if key in payload and payload[key] is not None:
            return str(payload[key])
    raise KeyError("Summary must contain params_hash or locked_param_hash.")


def _extract_observed_terms(payload: Mapping[str, Any]) -> tuple[float | None, float | None, float | None, float | None]:
    terms = payload.get("observed_terms", None)
    if not isinstance(terms, Mapping):
        return None, None, None, None
    return (
        _coerce_optional_float(terms.get("N_pp_ab"), "N_pp_ab"),
        _coerce_optional_float(terms.get("N_p0_abp"), "N_p0_abp"),
        _coerce_optional_float(terms.get("N_0p_apb"), "N_0p_apb"),
        _coerce_optional_float(terms.get("N_pp_apbp"), "N_pp_apbp"),
    )


def _extract_settings_counts(payload: Mapping[str, Any]) -> tuple[int | None, int | None, int | None, int | None]:
    counts = payload.get("settings_counts", None)
    if not isinstance(counts, Mapping):
        return None, None, None, None
    return (
        _coerce_optional_int(counts.get("00"), "settings_counts[00]"),
        _coerce_optional_int(counts.get("01"), "settings_counts[01]"),
        _coerce_optional_int(counts.get("10"), "settings_counts[10]"),
        _coerce_optional_int(counts.get("11"), "settings_counts[11]"),
    )


def _extract_policy_flags(payload: Mapping[str, Any]) -> tuple[bool | None, bool | None, bool | None, int | None]:
    flags = payload.get("policy_flags", None)
    if not isinstance(flags, Mapping):
        return None, None, None, None
    return (
        _coerce_optional_bool(flags.get("no_target_run_fit")),
        _coerce_optional_bool(flags.get("no_observed_probability_injection")),
        _coerce_optional_bool(flags.get("dynamic_time_model")),
        _coerce_optional_int(flags.get("state_dimension"), "state_dimension"),
    )


def _extract_phase_mode(payload: Mapping[str, Any]) -> str | None:
    source_observables = payload.get("source_observables")
    if not isinstance(source_observables, Mapping):
        return None
    metadata = source_observables.get("metadata")
    if not isinstance(metadata, Mapping):
        return None
    phase_mode = metadata.get("phase_mode")
    return None if phase_mode is None else str(phase_mode)


def row_from_summary_file(path: str | Path) -> ScorecardRow:
    payload = _load_json(path)
    if not isinstance(payload, Mapping):
        raise TypeError(f"Summary file {path!s} did not load to a JSON object.")

    run = _extract_run(payload)
    window = _extract_window(payload)
    params_hash = _extract_params_hash(payload)

    J_observed = _coerce_float(_require(payload, "J_observed"), "J_observed")
    J_model = _coerce_float(_require(payload, "J_model"), "J_model")

    if "delta_J" in payload and payload["delta_J"] is not None:
        delta_J = _coerce_float(payload["delta_J"], "delta_J")
    else:
        delta_J = J_model - J_observed

    if "abs_delta_J" in payload and payload["abs_delta_J"] is not None:
        abs_delta_J = _coerce_float(payload["abs_delta_J"], "abs_delta_J")
    else:
        abs_delta_J = abs(delta_J)

    if "sign_match" in payload and payload["sign_match"] is not None:
        sign_match = bool(payload["sign_match"])
    else:
        sign_match = _sign(J_model) == _sign(J_observed)

    N_pp_ab, N_p0_abp, N_0p_apb, N_pp_apbp = _extract_observed_terms(payload)
    sc00, sc01, sc10, sc11 = _extract_settings_counts(payload)
    no_target_run_fit, no_observed_probability_injection, dynamic_time_model, state_dimension = (
        _extract_policy_flags(payload)
    )

    return ScorecardRow(
        source_file=str(Path(path)),
        run=run,
        window=window,
        run_id=str(payload.get("run_id", run)),
        phase_mode=_extract_phase_mode(payload),
        provider=None if payload.get("provider") is None else str(payload.get("provider")),
        engine=None if payload.get("engine") is None else str(payload.get("engine")),
        is_real_data_eval=_coerce_optional_bool(payload.get("is_real_data_eval")),
        observed_source_label=None
        if payload.get("observed_source_label") is None
        else str(payload.get("observed_source_label")),
        observed_source_path=None
        if payload.get("observed_source_path") is None
        else str(payload.get("observed_source_path")),
        observed_payload_hash=None
        if payload.get("observed_payload_hash") is None
        else str(payload.get("observed_payload_hash")),
        observed_builder_mode=None
        if payload.get("observed_builder_mode") is None
        else str(payload.get("observed_builder_mode")),
        params_hash=params_hash,
        hash_verified=_coerce_optional_bool(payload.get("hash_verified")),
        J_observed=J_observed,
        J_model=J_model,
        delta_J=delta_J,
        abs_delta_J=abs_delta_J,
        sign_match=sign_match,
        J_model_prob=_coerce_optional_float(payload.get("J_model_prob"), "J_model_prob"),
        S_model_cond=_coerce_optional_float(payload.get("S_model_cond"), "S_model_cond"),
        settings_counts_00=sc00,
        settings_counts_01=sc01,
        settings_counts_10=sc10,
        settings_counts_11=sc11,
        N_pp_ab=N_pp_ab,
        N_p0_abp=N_p0_abp,
        N_0p_apb=N_0p_apb,
        N_pp_apbp=N_pp_apbp,
        no_target_run_fit=no_target_run_fit,
        no_observed_probability_injection=no_observed_probability_injection,
        dynamic_time_model=dynamic_time_model,
        state_dimension=state_dimension,
    )


def discover_summary_files(inputs: Sequence[str]) -> list[str]:
    out: list[str] = []
    for item in inputs:
        p = Path(item)
        if p.is_dir():
            out.extend(str(x) for x in sorted(p.glob("*_summary.json")))
            continue

        matches = glob.glob(item)
        if matches:
            out.extend(sorted(matches))
            continue

        if p.is_file():
            out.append(str(p))
            continue

    deduped = []
    seen = set()
    for path in out:
        norm = str(Path(path))
        if norm not in seen:
            seen.add(norm)
            deduped.append(norm)
    return deduped


def row_sort_key(
    row: ScorecardRow,
    run_order: Sequence[str],
    window_order: Sequence[str],
) -> tuple[int, str, int, str]:
    try:
        run_idx = run_order.index(row.run)
    except ValueError:
        run_idx = len(run_order)
    try:
        window_idx = window_order.index(row.window)
    except ValueError:
        window_idx = len(window_order)
    return run_idx, row.run, window_idx, row.window


def build_coverage_matrix(
    rows: Sequence[ScorecardRow],
    runs: Sequence[str],
    windows: Sequence[str],
) -> dict[str, dict[str, bool]]:
    row_keys = {(r.run, r.window) for r in rows}
    return {
        run: {window: ((run, window) in row_keys) for window in windows}
        for run in runs
    }


def render_coverage_markdown(
    coverage: Mapping[str, Mapping[str, bool]],
    runs: Sequence[str],
    windows: Sequence[str],
) -> str:
    lines = ["| run | " + " | ".join(windows) + " |", "|---|" + "|".join(["---"] * len(windows)) + "|"]
    for run in runs:
        cells = ["yes" if coverage[run][w] else "no" for w in windows]
        lines.append("| " + run + " | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def write_csv(rows: Sequence[ScorecardRow], out_csv: str | Path) -> None:
    out_csv = Path(out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)

    fieldnames = list(rows[0].to_csv_dict().keys()) if rows else [
        "run",
        "window",
        "run_id",
        "phase_mode",
        "provider",
        "engine",
        "is_real_data_eval",
        "observed_source_label",
        "observed_source_path",
        "observed_payload_hash",
        "observed_builder_mode",
        "params_hash",
        "hash_verified",
        "J_observed",
        "J_model",
        "delta_J",
        "abs_delta_J",
        "sign_match",
        "J_model_prob",
        "S_model_cond",
        "settings_counts_00",
        "settings_counts_01",
        "settings_counts_10",
        "settings_counts_11",
        "N_pp_ab",
        "N_p0_abp",
        "N_0p_apb",
        "N_pp_apbp",
        "no_target_run_fit",
        "no_observed_probability_injection",
        "dynamic_time_model",
        "state_dimension",
        "source_file",
    ]

    with out_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row.to_csv_dict())


def write_markdown(
    rows: Sequence[ScorecardRow],
    out_md: str | Path,
    expected_runs: Sequence[str],
    expected_windows: Sequence[str],
    completeness_ok: bool,
    params_hashes: Sequence[str],
    duplicates: Sequence[tuple[str, str]],
    criterion_note: str | None,
) -> None:
    out_md = Path(out_md)
    out_md.parent.mkdir(parents=True, exist_ok=True)

    coverage = build_coverage_matrix(rows, expected_runs, expected_windows)

    unique_hashes = sorted(set(params_hashes))
    hash_consistent = len(unique_hashes) == 1
    sign_matches = sum(1 for r in rows if r.sign_match)

    lines: list[str] = []
    lines.append("# BELL_FIRSTPRINCIPLES_SCORECARD_v2")
    lines.append("")
    lines.append("This file is a scorecard summary built from locked Bell evaluation `*_summary.json` outputs.")
    lines.append("It does not by itself declare a performance pass.")
    lines.append("")
    lines.append("## Coverage")
    lines.append("")
    lines.append(render_coverage_markdown(coverage, expected_runs, expected_windows))
    lines.append("")
    lines.append(f"Coverage complete: **{completeness_ok}**")
    lines.append(f"Rows loaded: **{len(rows)}**")
    lines.append(f"Sign matches: **{sign_matches}/{len(rows)}**" if rows else "Sign matches: **0/0**")
    lines.append(f"Params-hash consistent: **{hash_consistent}**")
    lines.append("")
    lines.append("## Params hash")
    lines.append("")
    if unique_hashes:
        for h in unique_hashes:
            lines.append(f"- `{h}`")
    else:
        lines.append("- none")
    lines.append("")
    if duplicates:
        lines.append("## Duplicate run/window entries")
        lines.append("")
        for run, window in duplicates:
            lines.append(f"- `{run}` / `{window}`")
        lines.append("")
    if criterion_note is not None:
        lines.append("## Declared criterion note")
        lines.append("")
        lines.append(criterion_note.strip())
        lines.append("")

    lines.append("## Scorecard table")
    lines.append("")
    lines.append(
        "| run | window | phase_mode | J_observed | J_model | delta_J | abs_delta_J | sign_match | params_hash |"
    )
    lines.append("|---|---|---|---:|---:|---:|---:|:---:|---|")
    for r in rows:
        lines.append(
            f"| {r.run} | {r.window} | {r.phase_mode or ''} | {r.J_observed:.12g} | {r.J_model:.12g} | "
            f"{r.delta_J:.12g} | {r.abs_delta_J:.12g} | "
            f"{'yes' if r.sign_match else 'no'} | `{r.params_hash}` |"
        )
    lines.append("")
    lines.append("## Notes")
    lines.append("")
    lines.append("- Minimum paper columns included: `run`, `window`, `J_observed`, `J_model`, `sign_match`, `abs_delta_J`, `params_hash`.")
    lines.append("- `delta_J` is kept explicitly because first real-data eval summaries are required to include it.")
    lines.append("- Any completeness or hash inconsistency should be treated as an evaluation-state issue, not hidden.")
    lines.append("")

    out_md.write_text("\n".join(lines), encoding="utf-8")


def find_duplicates(rows: Sequence[ScorecardRow]) -> list[tuple[str, str]]:
    seen: set[tuple[str, str]] = set()
    dups: list[tuple[str, str]] = []
    for r in rows:
        key = (r.run, r.window)
        if key in seen and key not in dups:
            dups.append(key)
        seen.add(key)
    return dups


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Build BELL_FIRSTPRINCIPLES_SCORECARD_v2 CSV/MD from Bell evaluation "
            "*_summary.json files."
        )
    )
    parser.add_argument(
        "--inputs",
        nargs="+",
        required=True,
        help=(
            "One or more summary files, directories, or glob patterns. "
            "Directories are searched for '*_summary.json'."
        ),
    )
    parser.add_argument(
        "--out_csv",
        default="out/BELL_FIRSTPRINCIPLES_SCORECARD_v2.csv",
        help="Output CSV path.",
    )
    parser.add_argument(
        "--out_md",
        default="out/BELL_FIRSTPRINCIPLES_SCORECARD_v2.md",
        help="Output Markdown path.",
    )
    parser.add_argument(
        "--expected_runs",
        nargs="*",
        default=DEFAULT_RUN_ORDER,
        help="Expected run labels for coverage check.",
    )
    parser.add_argument(
        "--expected_windows",
        nargs="*",
        default=DEFAULT_WINDOW_ORDER,
        help="Expected window labels for coverage check.",
    )
    parser.add_argument(
        "--criterion_note_file",
        default=None,
        help=(
            "Optional text/markdown note stating the pass criterion declared before "
            "reading the scorecard. This script only embeds the note; it does not "
            "decide pass/fail."
        ),
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help=(
            "Return nonzero exit code if there are duplicate run/window rows, "
            "incomplete expected coverage, or inconsistent params hashes."
        ),
    )
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    summary_files = discover_summary_files(args.inputs)
    if not summary_files:
        print("ERROR: no summary files found.", file=sys.stderr)
        return 2

    rows = [row_from_summary_file(path) for path in summary_files]
    rows = sorted(rows, key=lambda r: row_sort_key(r, args.expected_runs, args.expected_windows))

    duplicates = find_duplicates(rows)
    coverage = build_coverage_matrix(rows, args.expected_runs, args.expected_windows)
    completeness_ok = all(coverage[run][window] for run in args.expected_runs for window in args.expected_windows)

    params_hashes = [r.params_hash for r in rows]
    params_hash_consistent = len(set(params_hashes)) <= 1

    criterion_note = None
    if args.criterion_note_file is not None:
        criterion_note = Path(args.criterion_note_file).read_text(encoding="utf-8")

    write_csv(rows, args.out_csv)
    write_markdown(
        rows=rows,
        out_md=args.out_md,
        expected_runs=args.expected_runs,
        expected_windows=args.expected_windows,
        completeness_ok=completeness_ok,
        params_hashes=params_hashes,
        duplicates=duplicates,
        criterion_note=criterion_note,
    )

    print("=== bell_scorecard_v2 ===")
    print(f"rows              : {len(rows)}")
    print(f"out_csv           : {args.out_csv}")
    print(f"out_md            : {args.out_md}")
    print(f"coverage_complete : {completeness_ok}")
    print(f"duplicate_keys    : {len(duplicates)}")
    print(f"params_hash_count : {len(set(params_hashes))}")
    if duplicates:
        print("duplicate run/window keys:")
        for run, window in duplicates:
            print(f" - {run} / {window}")

    issues: list[str] = []
    if duplicates:
        issues.append("duplicate_run_window_entries")
    if not completeness_ok:
        issues.append("incomplete_expected_coverage")
    if not params_hash_consistent:
        issues.append("inconsistent_params_hash")

    if issues:
        print("ATTENTION:")
        for item in issues:
            print(f" - {item}")
        return 2 if args.strict else 0

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
