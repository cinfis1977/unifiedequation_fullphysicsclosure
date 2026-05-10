from __future__ import annotations

"""
bell_ch_term_erosion_v1.py
==========================

Build a term-level CH erosion report from a `BELL_CONVENTION_SCAN_v1.csv`
artifact for a chosen global outcome convention.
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

TERM_ORDER = (
    "P_pp_ab",
    "P_p0_ab_prime",
    "P_0p_a_prime_b",
    "P_pp_a_prime_b_prime",
)

TERM_J_SIGNS = {
    "P_pp_ab": +1.0,
    "P_p0_ab_prime": -1.0,
    "P_0p_a_prime_b": -1.0,
    "P_pp_a_prime_b_prime": -1.0,
}


@dataclass(frozen=True)
class ScanRow:
    run: str
    window: str
    case_name: str
    phase_mode: str
    flip_A: bool
    flip_B: bool
    source_file: str
    P_pp_ab: float
    P_p0_ab_prime: float
    P_0p_a_prime_b: float
    P_pp_a_prime_b_prime: float
    J_remapped: float

    def term_map(self) -> dict[str, float]:
        return {
            "P_pp_ab": self.P_pp_ab,
            "P_p0_ab_prime": self.P_p0_ab_prime,
            "P_0p_a_prime_b": self.P_0p_a_prime_b,
            "P_pp_a_prime_b_prime": self.P_pp_a_prime_b_prime,
        }


@dataclass(frozen=True)
class BudgetRow:
    run: str
    window: str
    phase_mode: str
    flip_A: bool
    flip_B: bool
    layer_name: str
    J_before: float
    J_after: float
    J_delta: float
    delta_P_pp_ab: float
    delta_P_p0_ab_prime: float
    delta_P_0p_a_prime_b: float
    delta_P_pp_a_prime_b_prime: float
    contrib_P_pp_ab: float
    contrib_P_p0_ab_prime: float
    contrib_P_0p_a_prime_b: float
    contrib_P_pp_a_prime_b_prime: float
    dominant_negative_term: str

    def to_csv_dict(self) -> dict[str, object]:
        return {
            "run": self.run,
            "window": self.window,
            "phase_mode": self.phase_mode,
            "flip_A": self.flip_A,
            "flip_B": self.flip_B,
            "layer_name": self.layer_name,
            "J_before": self.J_before,
            "J_after": self.J_after,
            "J_delta": self.J_delta,
            "delta_P_pp_ab": self.delta_P_pp_ab,
            "delta_P_p0_ab_prime": self.delta_P_p0_ab_prime,
            "delta_P_0p_a_prime_b": self.delta_P_0p_a_prime_b,
            "delta_P_pp_a_prime_b_prime": self.delta_P_pp_a_prime_b_prime,
            "contrib_P_pp_ab": self.contrib_P_pp_ab,
            "contrib_P_p0_ab_prime": self.contrib_P_p0_ab_prime,
            "contrib_P_0p_a_prime_b": self.contrib_P_0p_a_prime_b,
            "contrib_P_pp_a_prime_b_prime": self.contrib_P_pp_a_prime_b_prime,
            "dominant_negative_term": self.dominant_negative_term,
        }


def _parse_bool(text: str) -> bool:
    value = text.strip().lower()
    if value == "true":
        return True
    if value == "false":
        return False
    raise ValueError(f"Expected boolean text, got {text!r}.")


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
    return match.group("run"), match.group("window"), match.group("case")


def _load_rows(path: str | Path) -> list[ScanRow]:
    rows: list[ScanRow] = []
    with Path(path).open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for raw in reader:
            run, window, case_name = _infer_case_from_source(raw["source_file"])
            rows.append(
                ScanRow(
                    run=run,
                    window=window,
                    case_name=case_name,
                    phase_mode=raw.get("phase_mode", ""),
                    flip_A=_parse_bool(raw["flip_A"]),
                    flip_B=_parse_bool(raw["flip_B"]),
                    source_file=raw["source_file"],
                    P_pp_ab=float(raw["P_pp_ab"]),
                    P_p0_ab_prime=float(raw["P_p0_ab_prime"]),
                    P_0p_a_prime_b=float(raw["P_0p_a_prime_b"]),
                    P_pp_a_prime_b_prime=float(raw["P_pp_a_prime_b_prime"]),
                    J_remapped=float(raw["J_remapped"]),
                )
            )
    return rows


def _dominant_negative_term(contribs: dict[str, float]) -> str:
    return min(contribs.items(), key=lambda item: item[1])[0]


def _layer_row(
    *,
    before: ScanRow,
    after: ScanRow,
    layer_name: str,
) -> BudgetRow:
    deltas = {term: after.term_map()[term] - before.term_map()[term] for term in TERM_ORDER}
    contribs = {term: TERM_J_SIGNS[term] * deltas[term] for term in TERM_ORDER}
    dominant = _dominant_negative_term(contribs)
    return BudgetRow(
        run=before.run,
        window=before.window,
        phase_mode=before.phase_mode,
        flip_A=before.flip_A,
        flip_B=before.flip_B,
        layer_name=layer_name,
        J_before=before.J_remapped,
        J_after=after.J_remapped,
        J_delta=after.J_remapped - before.J_remapped,
        delta_P_pp_ab=deltas["P_pp_ab"],
        delta_P_p0_ab_prime=deltas["P_p0_ab_prime"],
        delta_P_0p_a_prime_b=deltas["P_0p_a_prime_b"],
        delta_P_pp_a_prime_b_prime=deltas["P_pp_a_prime_b_prime"],
        contrib_P_pp_ab=contribs["P_pp_ab"],
        contrib_P_p0_ab_prime=contribs["P_p0_ab_prime"],
        contrib_P_0p_a_prime_b=contribs["P_0p_a_prime_b"],
        contrib_P_pp_a_prime_b_prime=contribs["P_pp_a_prime_b_prime"],
        dominant_negative_term=dominant,
    )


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
        out.append(_layer_row(before=src, after=evo, layer_name="evolution"))
        out.append(_layer_row(before=evo, after=dis, layer_name="dissipation"))
        out.append(_layer_row(before=dis, after=base, layer_name="detector"))
    return out


def _write_csv(path: str | Path, rows: Sequence[BudgetRow]) -> None:
    fieldnames = [
        "run",
        "window",
        "phase_mode",
        "flip_A",
        "flip_B",
        "layer_name",
        "J_before",
        "J_after",
        "J_delta",
        "delta_P_pp_ab",
        "delta_P_p0_ab_prime",
        "delta_P_0p_a_prime_b",
        "delta_P_pp_a_prime_b_prime",
        "contrib_P_pp_ab",
        "contrib_P_p0_ab_prime",
        "contrib_P_0p_a_prime_b",
        "contrib_P_pp_a_prime_b_prime",
        "dominant_negative_term",
    ]
    with Path(path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row.to_csv_dict())


def _write_md(path: str | Path, rows: Sequence[BudgetRow]) -> None:
    lines = [
        "# Bell CH Term Erosion v1",
        "",
        f"- rows: {len(rows)}",
        "",
        "| run | window | phase_mode | layer | J_before | J_after | J_delta | dominant_negative_term | contrib_ab | contrib_ab' | contrib_a'b | contrib_a'b' |",
        "| --- | --- | --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |",
    ]
    for row in rows:
        lines.append(
            f"| {row.run} | {row.window} | {row.phase_mode} | {row.layer_name} | "
            f"{row.J_before:.15g} | {row.J_after:.15g} | {row.J_delta:.15g} | "
            f"{row.dominant_negative_term} | {row.contrib_P_pp_ab:.15g} | "
            f"{row.contrib_P_p0_ab_prime:.15g} | {row.contrib_P_0p_a_prime_b:.15g} | "
            f"{row.contrib_P_pp_a_prime_b_prime:.15g} |"
        )
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args(argv: Sequence[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build a term-level CH erosion report from a convention scan CSV.")
    parser.add_argument("--in_csv", required=True, help="Input BELL_CONVENTION_SCAN_v1.csv path.")
    parser.add_argument("--out_csv", required=True, help="Output CSV path.")
    parser.add_argument("--out_md", required=True, help="Output markdown path.")
    parser.add_argument("--flip_A", action="store_true", help="Use Alice +/- global flip.")
    parser.add_argument("--flip_B", action="store_true", help="Use Bob +/- global flip.")
    parser.add_argument("--window", default=None, help="Optional window filter.")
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
        raise SystemExit("No matching rows found for requested filters.")
    _write_csv(args.out_csv, budgets)
    _write_md(args.out_md, budgets)
    print(f"Wrote {len(budgets)} term-erosion rows to {args.out_csv}")
    print(f"Wrote markdown summary to {args.out_md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
