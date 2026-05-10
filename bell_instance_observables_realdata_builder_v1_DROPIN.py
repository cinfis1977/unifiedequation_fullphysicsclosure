from __future__ import annotations

"""
Build effective BellInstanceObservables from processed NIST build.hdf5 data.

Honesty boundary
----------------
- This is not waveform reconstruction.
- This does not infer substrate snapshots.
- This is a deterministic empirical mapping from processed-compressed HDF5
  statistics into the effective Bell observable contract expected by the v2
  forward model.
- No parameter fit or tuning is performed.
"""

import argparse
import json
import math
from pathlib import Path
from typing import Any

import h5py
import numpy as np

from substrate_observables_v2 import (
    BellInstanceObservables,
    PathObservables,
    PathTrace,
    SourceObservables,
)

WINDOW_TO_SLOTS = {
    "slot6": (6,),
    "slots5-7": (5, 6, 7),
    "slots4-8": (4, 5, 6, 7, 8),
}

WINDOW_ALIASES = {
    "slot6": "slot6",
    "slots5-7": "slots5-7",
    "slots5_7": "slots5-7",
    "slots4-8": "slots4-8",
    "slots4_8": "slots4-8",
}


def _normalize_window(value: str) -> str:
    key = str(value).strip()
    if key not in WINDOW_ALIASES:
        raise ValueError(f"Unsupported window {value!r}.")
    return WINDOW_ALIASES[key]


def _window_mask(window: str) -> np.uint16:
    mask = 0
    for slot in WINDOW_TO_SLOTS[window]:
        mask |= 1 << (slot - 1)
    return np.uint16(mask)


def _build_first_slot_lut() -> np.ndarray:
    lut = np.full(1 << 16, -1, dtype=np.int16)
    for value in range(1, 1 << 16):
        low = value & -value
        lut[value] = int(math.log2(low)) + 1
    return lut


FIRST_SLOT_LUT = _build_first_slot_lut()


def _decode_settings(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    arr = np.asarray(values).reshape(-1).astype(np.uint8)
    uniq = set(int(x) for x in np.unique(arr))

    if uniq.issubset({0, 1}):
        decoded = arr.astype(np.int8)
        valid = np.isin(arr, [0, 1])
        return decoded, valid

    bit0 = (arr & np.uint8(0b0001)) != 0
    bit1 = (arr & np.uint8(0b0010)) != 0
    valid = bit0 ^ bit1
    decoded = np.full(arr.shape, -1, dtype=np.int8)
    decoded[bit0 & ~bit1] = 0
    decoded[bit1 & ~bit0] = 1
    return decoded, valid


def _coerce_phase_radians(values: np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=np.float64).reshape(-1)
    if arr.size == 0:
        return arr
    if float(np.nanmax(np.abs(arr))) > (2.0 * math.pi + 0.1):
        return np.deg2rad(arr)
    return arr


def _circular_stats(values: np.ndarray) -> dict[str, float]:
    arr = _coerce_phase_radians(values)
    if arr.size == 0:
        return {"mean": 0.0, "resultant": 0.0, "std_linear": 0.0}
    ph = np.exp(1j * arr)
    mean_vec = np.mean(ph)
    return {
        "mean": float(np.angle(mean_vec)),
        "resultant": float(np.abs(mean_vec)),
        "std_linear": float(np.std(arr)),
    }


def _clip01(value: float) -> float:
    return float(min(1.0, max(0.0, value)))


def _phase_surrogate_stats(
    *,
    window: str,
    observed_terms: dict[str, int],
    same_slot_frac: float,
    a_slot_mean: float,
    b_slot_mean: float,
    a_slot_std: float,
    b_slot_std: float,
) -> tuple[dict[str, float], dict[str, float], dict[str, float], dict[str, Any]]:
    slots = WINDOW_TO_SLOTS[window]
    slot_center = float(sum(slots) / len(slots))
    slot_halfspan = max(1.0, 0.5 * float(max(slots) - min(slots)))

    j_observed = int(
        observed_terms["N_pp_ab"]
        - observed_terms["N_p0_abp"]
        - observed_terms["N_0p_apb"]
        - observed_terms["N_pp_apbp"]
    )
    sum_terms = max(1, int(sum(int(v) for v in observed_terms.values())))
    coherence = _clip01(math.sqrt(max(j_observed, 0) / sum_terms) * max(same_slot_frac, 0.0))

    phase_scale = math.pi / 4.0
    a_centered = float(np.clip((a_slot_mean - slot_center) / slot_halfspan, -1.0, 1.0))
    b_centered = float(np.clip((b_slot_mean - slot_center) / slot_halfspan, -1.0, 1.0))
    a_disp = _clip01(a_slot_std / (slot_halfspan + 1.0))
    b_disp = _clip01(b_slot_std / (slot_halfspan + 1.0))

    alice = {
        "mean": float(phase_scale * a_centered),
        "resultant": float(coherence),
        "std_linear": float(phase_scale * 0.5 * a_disp),
    }
    bob = {
        "mean": float(phase_scale * b_centered),
        "resultant": float(coherence),
        "std_linear": float(phase_scale * 0.5 * b_disp),
    }
    diff = {
        "mean": float(alice["mean"] - bob["mean"]),
        "resultant": float(coherence),
        "std_linear": float(0.5 * (alice["std_linear"] + bob["std_linear"])),
    }
    meta = {
        "mode": "surrogate_from_ch_margin_and_slot_moments",
        "slot_center": slot_center,
        "slot_halfspan": slot_halfspan,
        "j_observed": j_observed,
        "sum_terms": sum_terms,
        "coherence_surrogate": float(coherence),
    }
    return alice, bob, diff, meta


def _effective_trace(side: str, length: float) -> PathTrace:
    if side == "A":
        points = np.array([[0.0, 0.0], [0.5 * length, 0.0], [length, 0.0]], dtype=np.float64)
        indices = np.array([[0, 0], [1, 0], [2, 0]], dtype=np.int64)
    else:
        points = np.array([[0.0, 0.0], [-0.5 * length, 0.0], [-length, 0.0]], dtype=np.float64)
        indices = np.array([[0, 0], [0, 1], [0, 2]], dtype=np.int64)
    return PathTrace(
        side=side,
        points=points,
        indices=indices,
        step_size=float(length / 2.0) if length > 0.0 else 0.5,
        total_length=float(length),
        terminated_reason="effective_empirical_endpoint",
    )


def build_instance_observables(h5_path: str, *, window: str = "slots4-8", chunk: int = 2_000_000) -> dict[str, Any]:
    window = _normalize_window(window)
    mask = _window_mask(window)
    h5_file = Path(h5_path)

    with h5py.File(h5_file, "r") as h5:
        for key in ("alice/settings", "bob/settings", "alice/clicks", "bob/clicks"):
            if key not in h5:
                raise KeyError(f"Missing required dataset {key!r}.")

        lengths = {
            "alice/settings": int(h5["alice/settings"].shape[0]),
            "bob/settings": int(h5["bob/settings"].shape[0]),
            "alice/clicks": int(h5["alice/clicks"].shape[0]),
            "bob/clicks": int(h5["bob/clicks"].shape[0]),
        }
        n_total = min(lengths.values())
        if n_total <= 0:
            raise ValueError("Required HDF5 datasets are empty.")

        config = {
            "alice_bitoffset": int(np.asarray(h5["config/alice/bitoffset"][()]).item()) if "config/alice/bitoffset" in h5 else 0,
            "bob_bitoffset": int(np.asarray(h5["config/bob/bitoffset"][()]).item()) if "config/bob/bitoffset" in h5 else 0,
            "alice_pk": int(np.asarray(h5["config/alice/pk"][()]).item()) if "config/alice/pk" in h5 else 0,
            "bob_pk": int(np.asarray(h5["config/bob/pk"][()]).item()) if "config/bob/pk" in h5 else 0,
            "alice_radius": int(np.asarray(h5["config/alice/radius"][()]).item()) if "config/alice/radius" in h5 else 1,
            "bob_radius": int(np.asarray(h5["config/bob/radius"][()]).item()) if "config/bob/radius" in h5 else 1,
        }

        alice_phase = np.asarray(h5["alice/phase"][:], dtype=np.float64) if "alice/phase" in h5 else np.array([], dtype=np.float64)
        bob_phase = np.asarray(h5["bob/phase"][:], dtype=np.float64) if "bob/phase" in h5 else np.array([], dtype=np.float64)

        a_detect = 0
        b_detect = 0
        both_detect = 0
        same_slot = 0
        abs_slot_diff_sum = 0.0

        a_slot_sum = 0.0
        a_slot_sumsq = 0.0
        b_slot_sum = 0.0
        b_slot_sumsq = 0.0

        a_even = 0
        a_odd = 0
        b_even = 0
        b_odd = 0

        settings_counts = {"00": 0, "01": 0, "10": 0, "11": 0}
        observed_terms = {
            "N_pp_ab": 0,
            "N_p0_abp": 0,
            "N_0p_apb": 0,
            "N_pp_apbp": 0,
        }
        dropped_invalid = 0

        for start in range(0, n_total, chunk):
            stop = min(start + chunk, n_total)
            a_set_raw = np.asarray(h5["alice/settings"][start:stop], dtype=np.uint8)
            b_set_raw = np.asarray(h5["bob/settings"][start:stop], dtype=np.uint8)
            a_click_raw = np.asarray(h5["alice/clicks"][start:stop], dtype=np.uint16)
            b_click_raw = np.asarray(h5["bob/clicks"][start:stop], dtype=np.uint16)

            a_set, a_valid = _decode_settings(a_set_raw)
            b_set, b_valid = _decode_settings(b_set_raw)
            valid = a_valid & b_valid
            dropped_invalid += int((~valid).sum())

            a_masked = np.bitwise_and(a_click_raw, mask)
            b_masked = np.bitwise_and(b_click_raw, mask)
            a_plus = a_masked != 0
            b_plus = b_masked != 0

            a_slot = FIRST_SLOT_LUT[a_masked.astype(np.int64)]
            b_slot = FIRST_SLOT_LUT[b_masked.astype(np.int64)]

            a_detect += int(a_plus.sum())
            b_detect += int(b_plus.sum())
            both = a_plus & b_plus
            both_detect += int(both.sum())

            a_slot_plus = a_slot[a_plus].astype(np.float64)
            b_slot_plus = b_slot[b_plus].astype(np.float64)
            if a_slot_plus.size:
                a_slot_sum += float(np.sum(a_slot_plus))
                a_slot_sumsq += float(np.sum(a_slot_plus * a_slot_plus))
                a_even += int(np.sum((a_slot_plus % 2) == 0))
                a_odd += int(np.sum((a_slot_plus % 2) == 1))
            if b_slot_plus.size:
                b_slot_sum += float(np.sum(b_slot_plus))
                b_slot_sumsq += float(np.sum(b_slot_plus * b_slot_plus))
                b_even += int(np.sum((b_slot_plus % 2) == 0))
                b_odd += int(np.sum((b_slot_plus % 2) == 1))

            if both.any():
                same_slot += int(np.sum(a_slot[both] == b_slot[both]))
                abs_slot_diff_sum += float(np.sum(np.abs(a_slot[both].astype(np.float64) - b_slot[both].astype(np.float64))))

            a_set_w = a_set[valid]
            b_set_w = b_set[valid]
            a_plus_w = a_plus[valid]
            b_plus_w = b_plus[valid]

            settings_counts["00"] += int(np.sum((a_set_w == 0) & (b_set_w == 0)))
            settings_counts["01"] += int(np.sum((a_set_w == 0) & (b_set_w == 1)))
            settings_counts["10"] += int(np.sum((a_set_w == 1) & (b_set_w == 0)))
            settings_counts["11"] += int(np.sum((a_set_w == 1) & (b_set_w == 1)))

            observed_terms["N_pp_ab"] += int(np.sum((a_set_w == 0) & (b_set_w == 0) & a_plus_w & b_plus_w))
            observed_terms["N_p0_abp"] += int(np.sum((a_set_w == 0) & (b_set_w == 1) & a_plus_w & (~b_plus_w)))
            observed_terms["N_0p_apb"] += int(np.sum((a_set_w == 1) & (b_set_w == 0) & (~a_plus_w) & b_plus_w))
            observed_terms["N_pp_apbp"] += int(np.sum((a_set_w == 1) & (b_set_w == 1) & a_plus_w & b_plus_w))

    n_phase = min(alice_phase.size, bob_phase.size)
    alice_rate = float(a_detect / n_total) if n_total else 0.0
    bob_rate = float(b_detect / n_total) if n_total else 0.0
    both_rate = float(both_detect / n_total) if n_total else 0.0
    cond_a = float(both_detect / a_detect) if a_detect else 0.0
    cond_b = float(both_detect / b_detect) if b_detect else 0.0
    cond_geom = float(math.sqrt(max(cond_a, 0.0) * max(cond_b, 0.0)))
    same_slot_frac = float(same_slot / both_detect) if both_detect else 0.0
    mean_abs_slot_diff = float(abs_slot_diff_sum / both_detect) if both_detect else 0.0

    detect_asym = float(abs(a_detect - b_detect) / max(a_detect + b_detect, 1))
    parity_bias_a = float((a_even - a_odd) / max(a_even + a_odd, 1))
    parity_bias_b = float((b_even - b_odd) / max(b_even + b_odd, 1))

    a_slot_mean = float(a_slot_sum / a_detect) if a_detect else 0.0
    b_slot_mean = float(b_slot_sum / b_detect) if b_detect else 0.0
    a_slot_std = math.sqrt(max(a_slot_sumsq / a_detect - a_slot_mean * a_slot_mean, 0.0)) if a_detect else 0.0
    b_slot_std = math.sqrt(max(b_slot_sumsq / b_detect - b_slot_mean * b_slot_mean, 0.0)) if b_detect else 0.0

    if n_phase:
        alice_phase_stats = _circular_stats(alice_phase)
        bob_phase_stats = _circular_stats(bob_phase)
        diff = _coerce_phase_radians(alice_phase[:n_phase]) - _coerce_phase_radians(bob_phase[:n_phase])
        diff_stats = _circular_stats(diff)
        phase_mode = "hdf5_phase_arrays"
        phase_meta = {
            "mode": phase_mode,
            "n_phase_pairs": int(n_phase),
        }
        phase_scale = max(
            float(np.nanmax(np.abs(alice_phase))) if alice_phase.size else 0.0,
            float(np.nanmax(np.abs(bob_phase))) if bob_phase.size else 0.0,
            1.0,
        )
        phase_scale_rad = max(
            float(np.nanmax(np.abs(_coerce_phase_radians(alice_phase)))) if alice_phase.size else 0.0,
            float(np.nanmax(np.abs(_coerce_phase_radians(bob_phase)))) if bob_phase.size else 0.0,
            1.0,
        )
    else:
        alice_phase_stats, bob_phase_stats, diff_stats, phase_meta = _phase_surrogate_stats(
            window=window,
            observed_terms=observed_terms,
            same_slot_frac=same_slot_frac,
            a_slot_mean=a_slot_mean,
            b_slot_mean=b_slot_mean,
            a_slot_std=a_slot_std,
            b_slot_std=b_slot_std,
        )
        phase_mode = str(phase_meta["mode"])
        phase_scale = math.pi / 4.0
        phase_scale_rad = math.pi / 4.0

    min_radius = max(1, min(config["alice_radius"], config["bob_radius"]))
    max_pk = max(1, config["alice_pk"], config["bob_pk"])

    O_s = _clip01(cond_geom * same_slot_frac)
    C_s = _clip01(diff_stats["resultant"])
    M_s = _clip01(0.5 * ((1.0 - C_s) + detect_asym))
    phi_s = float(diff_stats["mean"])
    tau_s = float(cond_geom)
    overlap_integral = float(both_detect)
    local_weight_mass = float(both_detect)

    tau_A = float(1.0 + cond_a)
    tau_B = float(1.0 + cond_b)
    sigma_A = _clip01(alice_phase_stats["std_linear"] / phase_scale_rad)
    sigma_B = _clip01(bob_phase_stats["std_linear"] / phase_scale_rad)
    omega_A = _clip01(float(np.mean(alice_phase)) / phase_scale) if alice_phase.size else 0.0
    omega_B = _clip01(float(np.mean(bob_phase)) / phase_scale) if bob_phase.size else 0.0
    b_A = float(0.5 * parity_bias_a)
    b_B = float(0.5 * parity_bias_b)
    c_A = _clip01(math.sqrt(max(alice_phase_stats["resultant"], 0.0) * max(same_slot_frac, 0.0)))
    c_B = _clip01(math.sqrt(max(bob_phase_stats["resultant"], 0.0) * max(same_slot_frac, 0.0)))
    ell_A = _clip01(1.0 - cond_a ** 0.25) if cond_a > 0.0 else 1.0
    ell_B = _clip01(1.0 - cond_b ** 0.25) if cond_b > 0.0 else 1.0
    a_A = _clip01(0.5 * ell_A)
    a_B = _clip01(0.5 * ell_B)
    kappa_A = _clip01(0.5 * C_s * math.sqrt(max(cond_a, 0.0)))
    kappa_B = _clip01(0.5 * C_s * math.sqrt(max(cond_b, 0.0)))
    length_A = float(config["alice_radius"] / min_radius)
    length_B = float(config["bob_radius"] / min_radius)

    source = SourceObservables(
        O_s=O_s,
        C_s=C_s,
        M_s=M_s,
        phi_s=phi_s,
        tau_s=tau_s,
        overlap_integral=overlap_integral,
        center_coords=np.array([0.0, 0.0], dtype=np.float64),
        center_index=(0, 0),
        local_weight_mass=local_weight_mass,
        metadata={
            "provenance": "realdata_effective_hdf5_v1_1",
            "note": "Deterministic effective observables from processed-compressed NIST HDF5; phase arrays are used when present and a CH/slot-moment surrogate is used when phase arrays are absent.",
            "window": window,
            "detect_rates": {
                "alice": alice_rate,
                "bob": bob_rate,
                "both": both_rate,
            },
            "phase_mode": phase_mode,
            "same_slot_fraction": same_slot_frac,
            "mean_abs_slot_diff": mean_abs_slot_diff,
            "phase_stats": {
                "alice": alice_phase_stats,
                "bob": bob_phase_stats,
                "diff": diff_stats,
                "metadata": phase_meta,
            },
            "mapping": {
                "O_s": "sqrt(cond_A * cond_B) * same_slot_fraction",
                "C_s": "phase difference resultant length when HDF5 phase arrays exist; otherwise CH-margin/slot-moment surrogate coherence",
                "M_s": "0.5 * ((1 - C_s) + detect_asymmetry)",
                "phi_s": "phase difference circular mean when HDF5 phase arrays exist; otherwise surrogate slot-center offset difference",
                "tau_s": "sqrt(cond_A * cond_B)",
            },
        },
    )

    path_A = PathObservables(
        side="A",
        tau=tau_A,
        sigma=sigma_A,
        omega=omega_A,
        b=b_A,
        a=a_A,
        c=c_A,
        ell=ell_A,
        kappa=kappa_A,
        length=length_A,
        num_points=3,
        end_coords=np.array([length_A, 0.0], dtype=np.float64),
        end_index=(2, 0),
        trace=_effective_trace("A", length_A),
    )

    path_B = PathObservables(
        side="B",
        tau=tau_B,
        sigma=sigma_B,
        omega=omega_B,
        b=b_B,
        a=a_B,
        c=c_B,
        ell=ell_B,
        kappa=kappa_B,
        length=length_B,
        num_points=3,
        end_coords=np.array([-length_B, 0.0], dtype=np.float64),
        end_index=(0, 2),
        trace=_effective_trace("B", length_B),
    )

    instance = BellInstanceObservables(source=source, path_A=path_A, path_B=path_B)
    payload = instance.to_dict()
    payload["builder"] = {
        "name": "bell_instance_observables_realdata_builder_v1_DROPIN.py",
        "mode": "nist_processed_compressed_hdf5_effective_v1_1",
        "h5_path": str(h5_file),
        "window": window,
        "chunk": int(chunk),
        "raw_array_lengths": lengths,
        "aligned_length_used": int(n_total),
        "config": config,
        "detect_counts": {
            "alice_window": int(a_detect),
            "bob_window": int(b_detect),
            "both_window": int(both_detect),
        },
        "settings_counts": settings_counts,
        "observed_terms": observed_terms,
        "J_observed": int(
            observed_terms["N_pp_ab"]
            - observed_terms["N_p0_abp"]
            - observed_terms["N_0p_apb"]
            - observed_terms["N_pp_apbp"]
        ),
        "dropped_invalid_settings": int(dropped_invalid),
        "derived_stats": {
            "phase_mode": phase_mode,
            "conditional_both": {"alice": cond_a, "bob": cond_b, "geom_mean": cond_geom},
            "same_slot_fraction": same_slot_frac,
            "mean_abs_slot_diff": mean_abs_slot_diff,
            "detect_asymmetry": detect_asym,
            "parity_bias": {"alice": parity_bias_a, "bob": parity_bias_b},
            "slot_mean": {"alice": a_slot_mean, "bob": b_slot_mean},
            "slot_std": {"alice": a_slot_std, "bob": b_slot_std},
            "phase_stats": {
                "alice": alice_phase_stats,
                "bob": bob_phase_stats,
                "diff": diff_stats,
                "metadata": phase_meta,
            },
        },
    }
    return payload


def main() -> None:
    ap = argparse.ArgumentParser(description="Build effective BellInstanceObservables from processed NIST build.hdf5 data.")
    ap.add_argument("--h5_path", required=True)
    ap.add_argument("--window", default="slots4-8", choices=tuple(WINDOW_TO_SLOTS.keys()))
    ap.add_argument("--out_json", required=True)
    ap.add_argument("--chunk", type=int, default=2_000_000)
    ap.add_argument("--print_summary", action="store_true")
    args = ap.parse_args()

    payload = build_instance_observables(args.h5_path, window=args.window, chunk=args.chunk)
    out_path = Path(args.out_json)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    if args.print_summary:
        summary = {
            "h5_path": args.h5_path,
            "window": args.window,
            "source": payload["source"],
            "path_A": {k: payload["path_A"][k] for k in ("tau", "sigma", "omega", "b", "a", "c", "ell", "kappa")},
            "path_B": {k: payload["path_B"][k] for k in ("tau", "sigma", "omega", "b", "a", "c", "ell", "kappa")},
            "builder": payload["builder"],
        }
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
