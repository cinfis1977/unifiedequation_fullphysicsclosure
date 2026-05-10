from __future__ import annotations

"""
bell_convention_final_report_v1.py
==================================

Merge the current Bell scorecard, convention scan, and Bob-flip erosion reports
into one convention-aware final report.
"""

import argparse
import csv
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence


@dataclass(frozen=True)
class FinalRow:
    run: str
    window: str
    phase_mode: str
    J_observed: float
    J_current: float
    sign_match_current: bool
    J_bobflip: float
    sign_match_bobflip: bool | None
    J_bestflip: float
    best_flip_A: bool
    best_flip_B: bool
    sign_match_bestflip: bool | None
    J_source_only_bobflip: float
    J_plus_evolution_bobflip: float
    J_plus_dissipation_bobflip: float
    J_baseline_bobflip: float
    positivity_lost_after_bobflip: str
    largest_negative_layer_bobflip: str
    dominant_term_evolution_bobflip: str
    dominant_term_dissipation_bobflip: str
    dominant_term_detector_bobflip: str

    def to_csv_dict(self) -> dict[str, object]:
        return {
            "run": self.run,
            "window": self.window,
            "phase_mode": self.phase_mode,
            "J_observed": self.J_observed,
            "J_current": self.J_current,
            "sign_match_current": self.sign_match_current,
            "J_bobflip": self.J_bobflip,
            "sign_match_bobflip": self.sign_match_bobflip,
            "J_bestflip": self.J_bestflip,
            "best_flip_A": self.best_flip_A,
            "best_flip_B": self.best_flip_B,
            "sign_match_bestflip": self.sign_match_bestflip,
            "J_source_only_bobflip": self.J_source_only_bobflip,
            "J_plus_evolution_bobflip": self.J_plus_evolution_bobflip,
            "J_plus_dissipation_bobflip": self.J_plus_dissipation_bobflip,
            "J_baseline_bobflip": self.J_baseline_bobflip,
            "positivity_lost_after_bobflip": self.positivity_lost_after_bobflip,
            "largest_negative_layer_bobflip": self.largest_negative_layer_bobflip,
            "dominant_term_evolution_bobflip": self.dominant_term_evolution_bobflip,
            "dominant_term_dissipation_bobflip": self.dominant_term_dissipation_bobflip,
            "dominant_term_detector_bobflip": self.dominant_term_detector_bobflip,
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


def _load_csv(path: str | Path) -> list[dict[str, str]]:
    with Path(path).open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def _best_flip_by_group(rows: Sequence[dict[str, str]]) -> dict[tuple[str, str], dict[str, str]]:
    best: dict[tuple[str, str], dict[str, str]] = {}
    for row in rows:
        key = (row["run"], row["window"])
        current = best.get(key)
        if current is None or float(row["J_remapped"]) > float(current["J_remapped"]):
            best[key] = row
    return best


def _index_by_group(rows: Sequence[dict[str, str]]) -> dict[tuple[str, str], dict[str, str]]:
    out: dict[tuple[str, str], dict[str, str]] = {}
    for row in rows:
        out[(row["run"], row["window"])] = row
    return out


def build_rows(
    scorecard_rows: Sequence[dict[str, str]],
    convention_rows: Sequence[dict[str, str]],
    budget_rows: Sequence[dict[str, str]],
    term_rows: Sequence[dict[str, str]],
) -> list[FinalRow]:
    best_by_group = _best_flip_by_group(convention_rows)
    bobflip_by_group = _index_by_group(
        [row for row in convention_rows if row["flip_A"] == "False" and row["flip_B"] == "True"]
    )
    budget_by_group = _index_by_group(budget_rows)

    term_by_group_layer: dict[tuple[str, str, str], dict[str, str]] = {}
    for row in term_rows:
        term_by_group_layer[(row["run"], row["window"], row["layer_name"])] = row

    out: list[FinalRow] = []
    for score in scorecard_rows:
        key = (score["run"], score["window"])
        best = best_by_group[key]
        bob = bobflip_by_group[key]
        budget = budget_by_group[key]
        evo = term_by_group_layer[(score["run"], score["window"], "evolution")]
        dis = term_by_group_layer[(score["run"], score["window"], "dissipation")]
        det = term_by_group_layer[(score["run"], score["window"], "detector")]
        out.append(
            FinalRow(
                run=score["run"],
                window=score["window"],
                phase_mode=score.get("phase_mode", ""),
                J_observed=float(score["J_observed"]),
                J_current=float(score["J_model"]),
                sign_match_current=_parse_bool(score["sign_match"]),
                J_bobflip=float(bob["J_remapped"]),
                sign_match_bobflip=_parse_optional_bool(bob.get("sign_match_remapped", "")),
                J_bestflip=float(best["J_remapped"]),
                best_flip_A=_parse_bool(best["flip_A"]),
                best_flip_B=_parse_bool(best["flip_B"]),
                sign_match_bestflip=_parse_optional_bool(best.get("sign_match_remapped", "")),
                J_source_only_bobflip=float(budget["J_source_only"]),
                J_plus_evolution_bobflip=float(budget["J_plus_evolution"]),
                J_plus_dissipation_bobflip=float(budget["J_plus_dissipation"]),
                J_baseline_bobflip=float(budget["J_baseline"]),
                positivity_lost_after_bobflip=budget["positivity_lost_after"],
                largest_negative_layer_bobflip=budget["largest_negative_layer"],
                dominant_term_evolution_bobflip=evo["dominant_negative_term"],
                dominant_term_dissipation_bobflip=dis["dominant_negative_term"],
                dominant_term_detector_bobflip=det["dominant_negative_term"],
            )
        )
    return sorted(out, key=lambda row: (row.run, row.window))


def _write_csv(path: str | Path, rows: Sequence[FinalRow]) -> None:
    fieldnames = list(rows[0].to_csv_dict().keys()) if rows else []
    with Path(path).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row.to_csv_dict())


def _write_md(path: str | Path, rows: Sequence[FinalRow]) -> None:
    lines = [
        "# Bell Convention-Aware Final Report v1",
        "",
        f"- rows: {len(rows)}",
        f"- current sign-matched: {sum(1 for row in rows if row.sign_match_current)}/{len(rows)}",
        f"- Bob-flip sign-matched: {sum(1 for row in rows if row.sign_match_bobflip)}/{len(rows)}",
        f"- best-flip sign-matched: {sum(1 for row in rows if row.sign_match_bestflip)}/{len(rows)}",
        "",
        "| run | window | phase_mode | J_obs | J_current | J_bobflip | J_bestflip | best_flip_A | best_flip_B | lost_after_bobflip | largest_neg_layer | dom_term_diss | dom_term_det |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | :---: | :---: | --- | --- | --- | --- |",
    ]
    for row in rows:
        lines.append(
            f"| {row.run} | {row.window} | {row.phase_mode} | "
            f"{row.J_observed:.15g} | {row.J_current:.15g} | {row.J_bobflip:.15g} | "
            f"{row.J_bestflip:.15g} | {'yes' if row.best_flip_A else 'no'} | "
            f"{'yes' if row.best_flip_B else 'no'} | {row.positivity_lost_after_bobflip} | "
            f"{row.largest_negative_layer_bobflip} | {row.dominant_term_dissipation_bobflip} | "
            f"{row.dominant_term_detector_bobflip} |"
        )
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args(argv: Sequence[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Merge Bell scorecard/convention/budget artifacts into one final report.")
    parser.add_argument("--scorecard_csv", required=True)
    parser.add_argument("--convention_csv", required=True)
    parser.add_argument("--budget_csv", required=True)
    parser.add_argument("--term_csv", required=True)
    parser.add_argument("--out_csv", required=True)
    parser.add_argument("--out_md", required=True)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    rows = build_rows(
        _load_csv(args.scorecard_csv),
        _load_csv(args.convention_csv),
        _load_csv(args.budget_csv),
        _load_csv(args.term_csv),
    )
    if not rows:
        raise SystemExit("No rows produced.")
    _write_csv(args.out_csv, rows)
    _write_md(args.out_md, rows)
    print(f"Wrote {len(rows)} final-report rows to {args.out_csv}")
    print(f"Wrote markdown summary to {args.out_md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
