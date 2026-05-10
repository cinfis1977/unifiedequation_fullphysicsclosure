from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np


def _c128(a):
    return np.asarray(a, dtype=np.complex128)


def _hermiticity_error(a) -> float:
    arr = _c128(a)
    return float(np.linalg.norm(arr - arr.conj().T))


def _trace_abs(a) -> float:
    return float(abs(np.trace(_c128(a))))


def _matrix_summary(a) -> dict[str, float]:
    arr = _c128(a)
    return {
        "norm": float(np.linalg.norm(arr)),
        "hermiticity_error": _hermiticity_error(arr),
        "trace_abs": _trace_abs(arr),
    }


def _history_summary(gamma_inst, weights, ops) -> dict[str, float | int]:
    gamma = _c128(gamma_inst)
    w = _c128(weights)
    op_norms = [float(np.linalg.norm(_c128(op))) for op in ops]
    return {
        "mode_count": int(len(ops)),
        "gamma_inst_norm": float(np.linalg.norm(gamma)),
        "gamma_inst_hermiticity_error": _hermiticity_error(gamma),
        "weights_norm": float(np.linalg.norm(w)),
        "weights_first_norm": float(np.linalg.norm(w[0])) if w.size else 0.0,
        "op_norm_max": max(op_norms) if op_norms else 0.0,
        "op_norm_min": min(op_norms) if op_norms else 0.0,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bridge-dir", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    root = Path(__file__).resolve().parent
    sys.path.insert(0, str(root / args.bridge_dir))
    sys.path.insert(1, str(root / ".tmp_weak_batch_20260322"))
    sys.path.insert(2, str(root))
    sys.path.insert(3, str(root / "integration_artifacts"))

    from weak_clean_observable_engine_v1 import clean_observable_profile_and_bridge_for_geometry
    from weak_clean_physical_topology_v1 import channel_geometry_from_pack
    from weak_full_closure_core_v1_DROPIN import (
        initial_substrate_from_observable_profile,
        observable_profile_from_mapping,
    )

    pack = json.loads((root / "nova_channels_official_merged_explicit_v1.json").read_text(encoding="utf-8"))
    targets = {
        "NOvA_app_FHC": (2.25, 4.75, 5.0, 12.928571428571429, 14.357142857142858, 18.357142857142858),
        "NOvA_dis_FHC": (1.25, 1.35, 1.45, 1.95, 2.125, 2.75),
    }
    out = {}
    for channel_name, energies in targets.items():
        channel = next(ch for ch in pack["channels"] if ch["name"] == channel_name)
        geometry = channel_geometry_from_pack(pack, channel)
        matter_dict = channel.get("matter", {}) if isinstance(channel.get("matter"), dict) else {}
        matter_density = float(
            matter_dict.get(
                "density_gcm3",
                pack.get("meta", {}).get(
                    "matter_density_g_cm3",
                    pack.get("meta", {}).get("matter_default", {}).get("density_gcm3", 2.6),
                ),
            )
        )
        ye = float(matter_dict.get("Ye", 0.5))
        profile_map, _, exact_bridge = clean_observable_profile_and_bridge_for_geometry(
            geometry,
            dm31_ref_eV2=2.5e-3,
            matter_density_gcc=matter_density,
            electron_fraction=ye,
            transport_mode="strict_cycle",
            k_common_scale=1.0,
            aux_v2_scale=1.0,
        )
        profile = observable_profile_from_mapping(profile_map)
        x0 = initial_substrate_from_observable_profile(profile)
        dx_dL = np.zeros(5, dtype=float)
        dL = float(geometry.baseline_km) / 6.0
        rows = []
        for energy in energies:
            h_geo = exact_bridge.h_geo(float(energy), 0.0, x0)
            conn = exact_bridge.connection(float(energy), 0.0, x0, dx_dL)
            gamma_inst, weights, ops = exact_bridge.memory_raw_operator_matrix_history(0.0, x0, dL, 8, float(energy))
            rows.append(
                {
                    "E": float(energy),
                    "h_geo": _matrix_summary(h_geo),
                    "connection": _matrix_summary(conn),
                    "raw_memory_matrix_history": _history_summary(gamma_inst, weights, ops),
                }
            )
        out[channel_name] = rows

    out_path = root / args.out_json
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
