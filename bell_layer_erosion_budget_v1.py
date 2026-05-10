from __future__ import annotations

"""
bell_layer_erosion_budget_v1.py
================================

Build a convention-aware erosion budget from a `BELL_CONVENTION_SCAN_v1.csv`
artifact produced on layer-isolation Bell summaries.

This is analysis-only. It does not rerun the Bell model.
"""

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence


CASE_SOURCE_ONLY = "eta1_gamma0_t0"
CASE_EVOLVED = "eta1_gamma0"
CASE_DISSIPATIVE = "eta1"
CASE_BASELINE = "baseline"
CASE_ORDER = (
    CASE_SOURCE_ONLY,
    CASE_EVOLVED,
    CASE_DISSIPATIVE,
    CASE_BASELINE,
)


@dataclass(frozen=True)
class ScanRow:
    run: str
    window: str
    case_name: str
    phase_mode: str
    flip_A: bool
    flip_B: bool
    J_original: float
    J_remapped: float
    sign_match_remapped: bool | None
    source_file: str


@dataclass(frozen=True)
class BudgetRow:
    run: str
    window: str
    phase_mode: str
    flip_A: bool
    flip_B: bool
    J_source_only: float
    J_plus_evolution: float
    J_plus_dissipation: float
    J_baseline: float
    delta_evolution: float
    delta_dissipation: float
    delta_detector: float
    delta_total: float
    positivity_lost_after: str
    largest_negative_layer: str
    baseline_sign_match: bool | None

    def to_csv_dict(self) -> dict[str, object]:
        return {
            "run": self.run,
            "window": self.window,
            "phase_mode": self.phase_mode,
            "flip_A": self.flip_A,
            "flip_B": self.flip_B,
            "J_source_only": self.J_source_only,
            "J_plus_evolution": self.J_plus_evolution,
            "J_plus_dissipation": self.J_plus_dissipation,
            "J_baseline": self.J_baseline,
            "delta_evolution": self.delta_evolution,
            "delta_dissipation": self.delta_dissipation,
            "delta_detector": self.delta_detector,
            "delta_total": self.delta_total,
            "positivity_lost_after": self.positivity_lost_after,
            "largest_negative_layer": self.largest_negative_layer,
            "baseline_sign_match": self.baseline_sign_match,
        }


def _parse_bool(text: str) -> bool:
    value = text.strip().lower()
    if value == "true":
        return True
    if value == "false":
        return False
    raise ValueError(f"Expected boolean text, got {text!r}.")


def _parse_optional_bool(text: str) -> bool | None:
    stripped = text.strip()
    if not stripped:
        return None
    return _parse_bool(stripped)


def _infer_case_from_source(path: str) -> tuple[str, str, str]:
    stem = Path(path).stem
    if stem.endswith("_summary"):
        stem = stem[: -len("_summary")]
    pattern = (
        r"^(?P<run>\d{2}_\d{2})_"
        r"(?P<window>[^_]+)_"
        r"(?P<case>eta1_gamma0_t0|eta1_gamma0|eta1|baseline)$"
    )
    match = re.match(pattern, stem)
    if not match:
        raise ValueError(f"Could not infer layer case from source file {path!r}.")
    return (
        match.group("run"),
        match.group("window"),
        match.group("case"),
    )


def _load_rows(path: str | Path) -> list[ScanRow]:
    rows: list[ScanRow] = []
    with Path(path).open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for raw in reader:
            source_file = raw["source_file"]
            run, window, case_name = _infer_case_from_source(source_file)
            rows.append(
                ScanRow(
                    run=run,
                    window=window,
                    case_name=case_name,
                    phase_mode=raw.get("phase_mode", ""),
                    flip_A=_parse_bool(raw["flip_A"]),
                    flip_B=_parse_bool(raw["flip_B"]),
                    J_original=float(raw["J_original"]),
                    J_remapped=float(raw["J_remapped"]),
                    sign_match_remapped=_parse_optional_bool(raw.get("sign_match_remapped", "")),
                    source_file=source_file,
                )
            )
    return rows


def _largest_negative_layer(
    delta_evolution: float,
    delta_dissipation: float,
    delta_detector: float,
) -> str:
    layer_deltas = {
        "evolution": delta_evolution,
        "dissipation": delta_dissipation,
        "detector": delta_detector,
    }
    return min(layer_deltas.items(), key=lambda item: item[1])[0]


def _positivity_lost_after(
    j_source_only: float,
    j_plus_evolution: float,
    j_plus_dissipation: float,
    j_baseline: float,
) -> str:
    if j_source_only <= 0.0:
        return "source_only_nonpositive"
    if j_plus_evolution <= 0.0:
        return "evolution"
    if j_plus_dissipation <= 0.0:
        return "dissipation"
    if j_baseline <= 0.0:
        return "detector"
    return "none"


def build_budgets(
    rows: Sequence[ScanRow],
    *,
    flip_A: bool,
    flip_B: bool,
    window_filter: str | None,
) -> list[BudgetRow]:
    chosen = [
        row
        for row in rows
        if row.flip_A == flip_A
        and row.flip_B == flip_B
        and (window_filter is None or row.window == window_filter)
    ]

    grouped: dict[tuple[str, str], dict[str, ScanRow]] = {}
    for row in chosen:
        grouped.setdefault((row.run, row.window), {})[row.case_name] = row

    out: list[BudgetRow] = []
    for key in sorted(grouped.keys()):
        by_case = grouped[key]
        missing = [case_name for case_name in CASE_ORDER if case_name not in by_case]
        if missing:
            raise KeyError(f"Missing cases for {key}: {missing}")

        src = by_case[CASE_SOURCE_ONLY]
        evo = by_case[CASE_EVOLVED]
        dis = by_case[CASE_DISSIPATIVE]
        base = by_case[CASE_BASELINE]

        delta_evolution = evo.J_remapped - src.J_remapped
        delta_dissipation = dis.J_remapped - evo.J_remapped
        delta_detector = base.J_remapped - dis.J_remapped
        delta_total = base.J_remapped - src.J_remapped

        out.append(
            BudgetRow(
                run=src.run,
                window=src.window,
                phase_mode=src.phase_mode,
                flip_A=flip_A,
                flip_B=flip_B,
                J_source_only=src.J_remapped,
                J_plus_evolution=evo.J_remapped,
                J_plus_dissipation=dis.J_remapped,
                J_baseline=base.J_remapped,
                delta_evolution=delta_evolution,
                delta_dissipation=delta_dissipation,
                delta_detector=delta_detector,
                delta_total=delta_total,
                positivity_lost_after=_positivity_lost_after(
                    src.J_remapped,
                    evo.J_remapped,
                    dis.J_remapped,
                    base.J_remapped,
                ),
                largest_negative_layer=_largest_negative_layer(
                    delta_evolution,
                    delta_dissipation,
                    delta_detector,
                ),
                baseline_sign_match=base.sign_match_remapped,
            )
        )
    return out


def _write_csv(path: str | Path, rows: Sequence[BudgetRow]) -> None:
    fieldnames = [
        "run",
        "window",
        "phase_mode",
        "flip_A",
        "flip_B",
        "J_source_only",
        "J_plus_evolution",
        "J_plus_dissipation",
        "J_baseline",
        "delta_evolution",
        "delta_dissipation",
        "delta_detector",
        "delta_total",
        "positivity_lost_after",
        "largest_negative_layer",
        "baseline_sign_match",
    ]
    with Path(path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row.to_csv_dict())


def _write_md(path: str | Path, rows: Sequence[BudgetRow]) -> None:
    lost_counts: dict[str, int] = {}
    for row in rows:
        lost_counts[row.positivity_lost_after] = lost_counts.get(row.positivity_lost_after, 0) + 1

    lines = [
        "# Bell Layer Erosion Budget v1",
        "",
        f"- rows: {len(rows)}",
        f"- sign-matched at baseline: {sum(1 for row in rows if row.baseline_sign_match)}/{len(rows)}",
    ]
    for key in sorted(lost_counts.keys()):
        lines.append(f"- positivity_lost_after[{key}]: {lost_counts[key]}")
    lines.extend(
        [
            "",
            "| run | window | phase_mode | J_source_only | J_plus_evolution | J_plus_dissipation | J_baseline | d_evolution | d_dissipation | d_detector | positivity_lost_after | largest_negative_layer | baseline_sign_match |",
            "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |",
        ]
    )
    for row in rows:
        lines.append(
            f"| {row.run} | {row.window} | {row.phase_mode} | "
            f"{row.J_source_only:.15g} | {row.J_plus_evolution:.15g} | "
            f"{row.J_plus_dissipation:.15g} | {row.J_baseline:.15g} | "
            f"{row.delta_evolution:.15g} | {row.delta_dissipation:.15g} | "
            f"{row.delta_detector:.15g} | {row.positivity_lost_after} | "
            f"{row.largest_negative_layer} | {row.baseline_sign_match} |"
        )
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args(argv: Sequence[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build a convention-aware Bell erosion budget report.")
    parser.add_argument("--in_csv", required=True, help="Input BELL_CONVENTION_SCAN_v1.csv path.")
    parser.add_argument("--out_csv", required=True, help="Output CSV path.")
    parser.add_argument("--out_md", required=True, help="Output Markdown path.")
    parser.add_argument("--flip_A", action="store_true", help="Use Alice +/- global flip.")
    parser.add_argument("--flip_B", action="store_true", help="Use Bob +/- global flip.")
    parser.add_argument("--window", default=None, help="Optional window filter, e.g. slots4-8.")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    rows = _load_rows(args.in_csv)
    budgets = build_budgets(
        rows,
        flip_A=bool(args.flip_A),
        flip_B=bool(args.flip_B),
        window_filter=args.window,
    )
    if not budgets:
        raise SystemExit("No matching rows found for the requested flip/window filter.")
    _write_csv(args.out_csv, budgets)
    _write_md(args.out_md, budgets)
    print(f"Wrote {len(budgets)} erosion-budget rows to {args.out_csv}")
    print(f"Wrote markdown summary to {args.out_md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
