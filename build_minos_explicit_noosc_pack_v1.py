from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def _load_rows(csv_path: Path) -> list[dict[str, str]]:
    with csv_path.open("r", encoding="utf-8", errors="ignore", newline="") as f:
        return list(csv.DictReader(f))


def _as_float(row: dict[str, str], key: str) -> float:
    return float(row[key])


def _build_n_noosc(rows: list[dict[str, str]]) -> list[float]:
    out: list[float] = []
    for row in rows:
        pred_sm = _as_float(row, "pred_sm")
        bkg = _as_float(row, "bkg")
        p_sm = _as_float(row, "P_sm")
        if abs(p_sm) <= 1e-12:
            raise ValueError(f"P_sm too small at row {row.get('i', '?')}")
        out.append(max((pred_sm - bkg) / p_sm, 0.0))
    return out


def _assert_bin_alignment(channel_bins: dict, rows: list[dict[str, str]]) -> None:
    if len(channel_bins["E_ctr"]) != len(rows):
        raise ValueError("Bin count mismatch between pack and source CSV")
    for i, row in enumerate(rows):
        e_lo_pack = float(channel_bins["E_lo"][i])
        e_hi_pack = float(channel_bins["E_hi"][i])
        e_ctr_pack = float(channel_bins["E_ctr"][i])
        e_lo_src = _as_float(row, "E_lo")
        e_hi_src = _as_float(row, "E_hi")
        e_ctr_src = _as_float(row, "E_ctr")
        if (
            abs(e_lo_pack - e_lo_src) > 1e-9
            or abs(e_hi_pack - e_hi_src) > 1e-9
            or abs(e_ctr_pack - e_ctr_src) > 1e-9
        ):
            raise ValueError(f"Energy-bin mismatch at row {i}")


def build_pack(base_pack_path: Path, source_csv_path: Path, out_path: Path) -> None:
    with base_pack_path.open("r", encoding="utf-8") as f:
        pack = json.load(f)

    if len(pack.get("channels", [])) != 1:
        raise ValueError("Expected a single-channel MINOS pack")

    rows = _load_rows(source_csv_path)
    ch = pack["channels"][0]
    bins = ch["bins"]
    _assert_bin_alignment(bins, rows)

    n_noosc = _build_n_noosc(rows)
    bins["N_noosc"] = [float(v) for v in n_noosc]
    bins["N_sig_noosc"] = [float(v) for v in n_noosc]

    meta = pack.setdefault("meta", {})
    meta["explicit_noosc_source"] = str(source_csv_path)
    meta["explicit_noosc_note"] = (
        "N_noosc derived from historical MINOS spectral CSV via "
        "(pred_sm - bkg) / P_sm."
    )

    if out_path.parent:
        out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(pack, f, indent=2)


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Add explicit MINOS no-oscillation signal bins to the current pack."
    )
    ap.add_argument("--base_pack", default="minos_channels.json")
    ap.add_argument(
        "--source_csv",
        default="tmp_manual_test_runs/v2_minos_channels.csv",
        help="Historical MINOS spectral CSV with pred_sm, bkg, P_sm columns.",
    )
    ap.add_argument("--out", default="minos_channels_explicit_noosc_v1.json")
    args = ap.parse_args()

    build_pack(Path(args.base_pack), Path(args.source_csv), Path(args.out))
    print(f"[DONE] wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
