from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent


def _load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Audit channel universality of analytic auxiliary and Kossakowski K terms."
    )
    parser.add_argument(
        "--artifact",
        default="out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_candidate_129_depth8_workers12_py314_fastpc.json",
    )
    parser.add_argument(
        "--out_json",
        default="out/weak_batch17_eval_20260401/route_free_analytic_universal_aux_kossakowski_audit_depth8_py314_fastpc.json",
    )
    args = parser.parse_args()

    path = (ROOT / args.artifact).resolve()
    artifact = _load(path)
    rows_by_pack_step: dict[tuple[str, int], list[dict[str, Any]]] = {}
    rows_all_step: dict[int, list[dict[str, Any]]] = {}
    for pack_label, pack in artifact["packs"].items():
        for channel_name, channel in pack["channels"].items():
            for row in channel["interval_rows"]:
                item = {
                    "pack_label": pack_label,
                    "channel_name": channel_name,
                    "row": row,
                }
                key = (str(pack_label), int(row["parent_step_index"]))
                rows_by_pack_step.setdefault(key, []).append(item)
                rows_all_step.setdefault(int(row["parent_step_index"]), []).append(item)

    def spread(items: list[dict[str, Any]], component: str) -> float:
        values = [float(item["row"]["sample_supremum_K_by_component"][component]) for item in items]
        return float(max(values) - min(values)) if values else 0.0

    pack_step_spreads = []
    all_step_spreads = []
    for key, items in rows_by_pack_step.items():
        pack_step_spreads.append(
            {
                "pack_label": key[0],
                "parent_step_index": key[1],
                "auxiliary_hamiltonian_spread": spread(items, "auxiliary_hamiltonian"),
                "kossakowski_dissipator_nuclear_spread": spread(items, "kossakowski_dissipator_nuclear"),
                "total_spread": spread(items, "total"),
                "channel_count": int(len(items)),
            }
        )
    for step, items in rows_all_step.items():
        all_step_spreads.append(
            {
                "parent_step_index": int(step),
                "auxiliary_hamiltonian_spread": spread(items, "auxiliary_hamiltonian"),
                "kossakowski_dissipator_nuclear_spread": spread(items, "kossakowski_dissipator_nuclear"),
                "total_spread": spread(items, "total"),
                "channel_count": int(len(items)),
            }
        )
    summary = {
        "artifact": str(path.relative_to(ROOT)),
        "pack_step_count": int(len(pack_step_spreads)),
        "all_step_count": int(len(all_step_spreads)),
        "max_within_pack_auxiliary_hamiltonian_spread": float(
            max(item["auxiliary_hamiltonian_spread"] for item in pack_step_spreads)
        ),
        "max_within_pack_kossakowski_dissipator_nuclear_spread": float(
            max(item["kossakowski_dissipator_nuclear_spread"] for item in pack_step_spreads)
        ),
        "max_within_pack_total_spread": float(max(item["total_spread"] for item in pack_step_spreads)),
        "max_across_all_auxiliary_hamiltonian_spread": float(
            max(item["auxiliary_hamiltonian_spread"] for item in all_step_spreads)
        ),
        "max_across_all_kossakowski_dissipator_nuclear_spread": float(
            max(item["kossakowski_dissipator_nuclear_spread"] for item in all_step_spreads)
        ),
        "max_across_all_total_spread": float(max(item["total_spread"] for item in all_step_spreads)),
    }
    out = {
        "current_label": "route-free analytic universal auxiliary/Kossakowski audit, diagnostic-only",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_relevance": "none; numerical theorem diagnostic only",
        "diagnostic_only": True,
        "interpretation": (
            "Auxiliary Hamiltonian and Kossakowski sampled K terms should be channel-independent "
            "because they are induced by the Q-sector energy-frame generator; total spread is driven by H_int."
        ),
        "summary": summary,
        "within_pack_step_spreads": pack_step_spreads,
        "all_pack_step_spreads": all_step_spreads,
    }
    out_path = (ROOT / args.out_json).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
