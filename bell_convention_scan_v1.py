from __future__ import annotations

"""
bell_convention_scan_v1.py
==========================

Scan Bell evaluation summary files under global local-outcome sign flips.

Role
----
This script consumes Bell `*_summary.json` files that already contain
`per_setting.*.gated_probabilities` and computes remapped `J_model` values under
the four global outcome-convention choices:

- no flip
- flip Alice +/- labels
- flip Bob +/- labels
- flip both Alice and Bob +/- labels

It does not rerun the Bell model and does not mutate the input summaries.
"""

import argparse
import csv
import glob
import json
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence


SETTING_KEYS = ("ab", "ab_prime", "a_prime_b", "a_prime_b_prime")


@dataclass(frozen=True)
class ConventionRow:
    source_file: str
    run: str
    window: str
    phase_mode: str | None
    flip_A: bool
    flip_B: bool
    J_original: float
    J_remapped: float
    delta_vs_original: float
    sign_match_original: bool | None
    sign_match_remapped: bool | None
    P_pp_ab: float
    P_p0_ab_prime: float
    P_0p_a_prime_b: float
    P_pp_a_prime_b_prime: float

    def to_csv_dict(self) -> dict[str, Any]:
        return {
            "run": self.run,
            "window": self.window,
            "phase_mode": self.phase_mode,
            "flip_A": self.flip_A,
            "flip_B": self.flip_B,
            "J_original": self.J_original,
            "J_remapped": self.J_remapped,
            "delta_vs_original": self.delta_vs_original,
            "sign_match_original": self.sign_match_original,
            "sign_match_remapped": self.sign_match_remapped,
            "P_pp_ab": self.P_pp_ab,
            "P_p0_ab_prime": self.P_p0_ab_prime,
            "P_0p_a_prime_b": self.P_0p_a_prime_b,
            "P_pp_a_prime_b_prime": self.P_pp_a_prime_b_prime,
            "source_file": self.source_file,
        }


def _load_json(path: str | Path) -> Any:
    with Path(path).open("r", encoding="utf-8") as f:
        return json.load(f)


def _discover_summary_files(inputs: Sequence[str]) -> list[str]:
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
    deduped: list[str] = []
    seen: set[str] = set()
    for path in out:
        norm = str(Path(path))
        if norm not in seen:
            seen.add(norm)
            deduped.append(norm)
    return deduped


def _infer_run(payload: Mapping[str, Any]) -> str:
    for key in ("run", "run_label", "run_name"):
        if key in payload and payload[key] is not None:
            text = str(payload[key])
            m = re.search(r"(?<!\d)(\d{2}_\d{2})(?!\d)", text)
            return m.group(1) if m else text
    raise KeyError("Could not infer run from summary payload.")


def _require_mapping(parent: Mapping[str, Any], key: str) -> Mapping[str, Any]:
    value = parent.get(key)
    if not isinstance(value, Mapping):
        raise KeyError(f"Missing mapping key {key!r}.")
    return value


def _extract_phase_mode(payload: Mapping[str, Any]) -> str | None:
    source = payload.get("source_observables")
    if not isinstance(source, Mapping):
        return None
    metadata = source.get("metadata")
    if not isinstance(metadata, Mapping):
        return None
    phase_mode = metadata.get("phase_mode")
    return None if phase_mode is None else str(phase_mode)


def _flip_outcome(label: str, flip_A: bool, flip_B: bool) -> str:
    if len(label) != 2:
        raise ValueError(f"Outcome label must have length 2, got {label!r}.")
    a, b = label[0], label[1]
    if flip_A:
        if a == "+":
            a = "-"
        elif a == "-":
            a = "+"
    if flip_B:
        if b == "+":
            b = "-"
        elif b == "-":
            b = "+"
    return a + b


def _remap_probabilities(
    probabilities: Mapping[str, Any],
    *,
    flip_A: bool,
    flip_B: bool,
) -> dict[str, float]:
    remapped = {k: 0.0 for k in probabilities.keys()}
    for label, value in probabilities.items():
        remapped[_flip_outcome(str(label), flip_A=flip_A, flip_B=flip_B)] += float(value)
    return remapped


def _sign(value: float, eps: float = 1.0e-15) -> int:
    if value > eps:
        return 1
    if value < -eps:
        return -1
    return 0


def rows_from_summary(path: str | Path) -> list[ConventionRow]:
    payload = _load_json(path)
    if not isinstance(payload, Mapping):
        raise TypeError(f"Summary file {path!s} did not load to a JSON object.")

    per_setting = _require_mapping(payload, "per_setting")
    result_map: dict[str, Mapping[str, Any]] = {}
    for key in SETTING_KEYS:
        entry = _require_mapping(per_setting, key)
        result_map[key] = _require_mapping(entry, "gated_probabilities")

    run = _infer_run(payload)
    window = str(payload["window"])
    phase_mode = _extract_phase_mode(payload)
    J_original = float(payload["J_model"])
    J_observed = float(payload["J_observed"]) if payload.get("J_observed") is not None else None
    sign_match_original = None if J_observed is None else (_sign(J_original) == _sign(J_observed))

    rows: list[ConventionRow] = []
    for flip_A in (False, True):
        for flip_B in (False, True):
            remapped = {
                key: _remap_probabilities(probs, flip_A=flip_A, flip_B=flip_B)
                for key, probs in result_map.items()
            }
            p_pp_ab = float(remapped["ab"]["++"])
            p_p0_ab_prime = float(remapped["ab_prime"]["+0"])
            p_0p_a_prime_b = float(remapped["a_prime_b"]["0+"])
            p_pp_a_prime_b_prime = float(remapped["a_prime_b_prime"]["++"])
            J_remapped = float(p_pp_ab - p_p0_ab_prime - p_0p_a_prime_b - p_pp_a_prime_b_prime)
            sign_match_remapped = None if J_observed is None else (_sign(J_remapped) == _sign(J_observed))
            rows.append(
                ConventionRow(
                    source_file=str(Path(path)),
                    run=run,
                    window=window,
                    phase_mode=phase_mode,
                    flip_A=flip_A,
                    flip_B=flip_B,
                    J_original=J_original,
                    J_remapped=J_remapped,
                    delta_vs_original=float(J_remapped - J_original),
                    sign_match_original=sign_match_original,
                    sign_match_remapped=sign_match_remapped,
                    P_pp_ab=p_pp_ab,
                    P_p0_ab_prime=p_p0_ab_prime,
                    P_0p_a_prime_b=p_0p_a_prime_b,
                    P_pp_a_prime_b_prime=p_pp_a_prime_b_prime,
                )
            )
    return rows


def _best_rows(rows: Sequence[ConventionRow]) -> list[ConventionRow]:
    grouped: dict[tuple[str, str], list[ConventionRow]] = {}
    for row in rows:
        grouped.setdefault((row.run, row.window), []).append(row)
    best: list[ConventionRow] = []
    for key in sorted(grouped):
        best.append(max(grouped[key], key=lambda r: (r.J_remapped, -int(r.flip_A), -int(r.flip_B))))
    return best


def _write_csv(rows: Sequence[ConventionRow], out_csv: str | Path) -> None:
    out_path = Path(out_csv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(rows[0].to_csv_dict().keys()) if rows else list(ConventionRow.__dataclass_fields__.keys())
    with out_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row.to_csv_dict())


def _write_markdown(all_rows: Sequence[ConventionRow], best_rows: Sequence[ConventionRow], out_md: str | Path) -> None:
    out_path = Path(out_md)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    improved = sum(1 for row in best_rows if row.J_remapped > row.J_original)
    sign_fixed = sum(1 for row in best_rows if row.sign_match_remapped)

    lines: list[str] = []
    lines.append("# Bell Convention Scan v1")
    lines.append("")
    lines.append(f"Rows scanned: **{len(all_rows)}**")
    lines.append(f"Run/window groups: **{len(best_rows)}**")
    lines.append(f"Groups improved vs original: **{improved}/{len(best_rows) if best_rows else 0}**")
    lines.append(f"Groups sign-matched after best flip: **{sign_fixed}/{len(best_rows) if best_rows else 0}**")
    lines.append("")
    lines.append("## Best Flip Per Run/Window")
    lines.append("")
    lines.append("| run | window | phase_mode | best_flip_A | best_flip_B | J_original | J_best | delta | sign_match_original | sign_match_best |")
    lines.append("|---|---|---|:---:|:---:|---:|---:|---:|:---:|:---:|")
    for row in best_rows:
        lines.append(
            f"| {row.run} | {row.window} | {row.phase_mode or ''} | "
            f"{'yes' if row.flip_A else 'no'} | {'yes' if row.flip_B else 'no'} | "
            f"{row.J_original:.12g} | {row.J_remapped:.12g} | {row.delta_vs_original:.12g} | "
            f"{'yes' if row.sign_match_original else 'no'} | {'yes' if row.sign_match_remapped else 'no'} |"
        )
    lines.append("")
    out_path.write_text("\n".join(lines), encoding="utf-8")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Scan Bell summary files under global Alice/Bob +/- outcome flips."
    )
    parser.add_argument(
        "--inputs",
        nargs="+",
        required=True,
        help="Summary files, directories, or glob patterns.",
    )
    parser.add_argument(
        "--out_csv",
        default="out/BELL_CONVENTION_SCAN_v1.csv",
        help="Output CSV path containing all four flip combinations per summary.",
    )
    parser.add_argument(
        "--out_md",
        default="out/BELL_CONVENTION_SCAN_v1.md",
        help="Output Markdown path summarizing the best flip per run/window.",
    )
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    summary_files = _discover_summary_files(args.inputs)
    if not summary_files:
        print("ERROR: no summary files found.", file=sys.stderr)
        return 2

    rows: list[ConventionRow] = []
    for path in summary_files:
        rows.extend(rows_from_summary(path))

    rows = sorted(rows, key=lambda r: (r.run, r.window, r.flip_A, r.flip_B))
    best_rows = _best_rows(rows)

    _write_csv(rows, args.out_csv)
    _write_markdown(rows, best_rows, args.out_md)

    print("=== bell_convention_scan_v1 ===")
    print(f"summary_files : {len(summary_files)}")
    print(f"rows          : {len(rows)}")
    print(f"out_csv       : {args.out_csv}")
    print(f"out_md        : {args.out_md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
