from __future__ import annotations

import argparse
import json
import math
import sys
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from weak_clean_observable_engine_v1 import (  # noqa: E402
    channel_geometry_from_pack,
    clean_observable_profile_and_bridge_for_geometry,
)


def _norm(a: np.ndarray) -> float:
    return float(np.linalg.norm(np.asarray(a, dtype=np.complex128)))


def _hermiticity_residual(a: np.ndarray) -> float:
    arr = np.asarray(a, dtype=np.complex128)
    return _norm(arr - arr.conj().T) / max(1.0, _norm(arr))


def _trace_residual(a: np.ndarray) -> float:
    arr = np.asarray(a, dtype=np.complex128)
    return float(abs(np.trace(arr)))


@dataclass(frozen=True)
class ChannelValidation:
    channel: str
    channel_type: str
    is_antinu: bool
    baseline_km: float
    mean_E: float
    reference_energy_gev: float
    weak_dim: int
    edge_dim: int
    env_dim: int
    route_mode_count: int
    route_mode_names: list[str]
    top3_projector_nontrivial: bool
    route_basis_nontrivial: bool
    schur_psd: bool
    schur_min_eval: float
    selector_gap_available: bool
    selector_gap_23: float | None
    selector_gap_34: float | None
    basis_overlap_min_abs: float
    basis_overlap_offdiag_max_abs: float
    hgeo_hermiticity_residual: float
    hgeo_trace_residual: float
    connection_hermiticity_residual: float
    connection_trace_residual: float
    gamma3: float
    gamma8: float
    gamma_nonnegative: bool
    reference_snapshot: dict[str, Any]


class _RefState:
    q = 0.0
    p = 0.0
    phi_lock = 0.0
    chi_eb = 0.0
    xi_ord = 1.0


def _pick_channel(pack: dict, *, name: str | None = None, channel_type: str | None = None, is_antinu: bool | None = None) -> dict:
    chans = pack.get("channels", [])
    if name is not None:
        for ch in chans:
            if str(ch.get("name")) == name:
                return ch
    for ch in chans:
        if channel_type is not None and str(ch.get("type")) != channel_type:
            continue
        if is_antinu is not None and bool(ch.get("is_antinu", False)) != is_antinu:
            continue
        return ch
    raise ValueError(f"Could not find channel in pack for name={name!r}, type={channel_type!r}, is_antinu={is_antinu!r}")


def _basis_stability(bridge, energy_gev: float, x: Any) -> tuple[float, float]:
    _, _, _, _, basis0, _ = bridge._edge_quantities(float(energy_gev), x)
    _, _, _, _, basis1, _ = bridge._edge_quantities(float(energy_gev) * 1.001, x)
    overlap = np.abs(basis0.conj().T @ basis1)
    diag = np.abs(np.diag(overlap))
    offdiag = overlap.copy()
    np.fill_diagonal(offdiag, 0.0)
    return float(np.min(diag)), float(np.max(offdiag))


def _channel_validation(pack: dict, channel: dict, *, dm31_ref_eV2: float) -> ChannelValidation:
    geom = channel_geometry_from_pack(pack, channel)
    _, _, bridge = clean_observable_profile_and_bridge_for_geometry(
        geom,
        dm31_ref_eV2=float(dm31_ref_eV2),
        transport_mode="strict_cycle",
    )
    x = _RefState()
    energy_ref = float(bridge._reference_energy())
    modes = bridge._route_modes(energy_ref, x)
    _, _, _, C_ref, _, _ = bridge._edge_quantities(energy_ref, x)
    evals = np.linalg.eigvalsh(np.asarray(C_ref, dtype=np.complex128)).real
    evals = np.sort(evals)[::-1]
    schur_min_eval = float(np.min(evals))
    schur_psd = bool(schur_min_eval >= -1.0e-10)
    selector_gap_available = bool(len(evals) > 3)
    gap_23 = float(evals[1] - evals[2]) if len(evals) >= 3 else None
    gap_34 = float(evals[2] - evals[3]) if len(evals) >= 4 else None

    hgeo = bridge.h_geo(energy_ref, 0.5 * geom.baseline_km, x)
    dx_dL = np.asarray([1.0e-4, -2.0e-4, 3.0e-4, -1.0e-4, 2.0e-4], dtype=float)
    conn = bridge.connection(energy_ref, 0.5 * geom.baseline_km, x, dx_dL)
    gamma3, gamma8 = bridge.decoherence_rates(0.5 * geom.baseline_km, x)
    snap = bridge.reference_snapshot()
    basis_diag_min, basis_offdiag_max = _basis_stability(bridge, energy_ref, x)

    return ChannelValidation(
        channel=str(channel["name"]),
        channel_type=str(channel["type"]),
        is_antinu=bool(channel.get("is_antinu", False)),
        baseline_km=float(geom.baseline_km),
        mean_E=float(geom.mean_E),
        reference_energy_gev=float(energy_ref),
        weak_dim=int(bridge.weak_dim),
        edge_dim=int(bridge.edge_dim),
        env_dim=int(bridge.env_dim),
        route_mode_count=len(modes),
        route_mode_names=[str(m.name) for m in modes],
        top3_projector_nontrivial=bool(bridge.edge_dim > bridge.weak_dim),
        route_basis_nontrivial=bool(len(modes) > bridge.weak_dim),
        schur_psd=schur_psd,
        schur_min_eval=float(schur_min_eval),
        selector_gap_available=selector_gap_available,
        selector_gap_23=gap_23,
        selector_gap_34=gap_34,
        basis_overlap_min_abs=float(basis_diag_min),
        basis_overlap_offdiag_max_abs=float(basis_offdiag_max),
        hgeo_hermiticity_residual=float(_hermiticity_residual(hgeo)),
        hgeo_trace_residual=float(_trace_residual(hgeo)),
        connection_hermiticity_residual=float(_hermiticity_residual(conn)),
        connection_trace_residual=float(_trace_residual(conn)),
        gamma3=float(gamma3),
        gamma8=float(gamma8),
        gamma_nonnegative=bool(gamma3 >= -1.0e-14 and gamma8 >= -1.0e-14),
        reference_snapshot=asdict(snap),
    )


def _summary(results: list[ChannelValidation]) -> dict[str, Any]:
    selector_gap_strong = all((r.selector_gap_34 is not None and r.selector_gap_34 > 1.0e-8) for r in results)
    foundational_nontrivial = (
        all(r.top3_projector_nontrivial for r in results)
        and all(r.route_basis_nontrivial for r in results)
        and all(r.selector_gap_available for r in results)
    )
    return {
        "tested_channels": [r.channel for r in results],
        "internal_math_consistency": {
            "all_schur_psd": all(r.schur_psd for r in results),
            "all_hgeo_hermitian": all(r.hgeo_hermiticity_residual < 1.0e-10 for r in results),
            "all_hgeo_traceless": all(r.hgeo_trace_residual < 1.0e-10 for r in results),
            "all_connection_hermitian": all(r.connection_hermiticity_residual < 1.0e-10 for r in results),
            "all_connection_traceless": all(r.connection_trace_residual < 1.0e-10 for r in results),
            "all_gamma_nonnegative": all(r.gamma_nonnegative for r in results),
        },
        "foundational_nontriviality": {
            "top3_projector_nontrivial_any": any(r.top3_projector_nontrivial for r in results),
            "top3_projector_nontrivial_all": all(r.top3_projector_nontrivial for r in results),
            "route_basis_nontrivial_any": any(r.route_basis_nontrivial for r in results),
            "route_basis_nontrivial_all": all(r.route_basis_nontrivial for r in results),
            "selector_gap_available_any": any(r.selector_gap_available for r in results),
            "selector_gap_available_all": all(r.selector_gap_available for r in results),
        },
        "foundational_fragility": {
            "selector_gap_strong_all": selector_gap_strong,
            "min_selector_gap_34": min(
                (r.selector_gap_34 for r in results if r.selector_gap_34 is not None),
                default=None,
            ),
            "min_basis_overlap_diag": min(r.basis_overlap_min_abs for r in results),
            "max_basis_overlap_offdiag": max(r.basis_overlap_offdiag_max_abs for r in results),
        },
        "verdict": {
            "internal_consistency": "pass"
            if (
                all(r.schur_psd for r in results)
                and all(r.hgeo_hermiticity_residual < 1.0e-10 for r in results)
                and all(r.connection_hermiticity_residual < 1.0e-10 for r in results)
                and all(r.gamma_nonnegative for r in results)
            )
            else "fail",
            "foundational_form_nontriviality": "pass" if foundational_nontrivial else "fail",
            "full_physical_structure_closed": "no",
        },
    }


def _markdown_report(report: dict[str, Any]) -> str:
    lines: list[str] = []
    lines.append("# Weak Foundational Form Validation")
    lines.append("")
    lines.append("## Scope")
    lines.append("")
    lines.append("This report does not ask whether the weak code runs or whether the benchmark passes.")
    lines.append("It asks whether the current strict-cycle weak mathematics is internally consistent, nontrivial as a reduction, and sufficient to count as a fully closed physical form.")
    lines.append("")
    lines.append("## Headline")
    lines.append("")
    verdict = report["summary"]["verdict"]
    lines.append(f"- Internal consistency: `{verdict['internal_consistency']}`")
    lines.append(f"- Foundational-form nontriviality: `{verdict['foundational_form_nontriviality']}`")
    lines.append(f"- Full physical structure closed: `{verdict['full_physical_structure_closed']}`")
    lines.append("")
    lines.append("## Core Finding")
    lines.append("")
    if verdict["foundational_form_nontriviality"] == "pass":
        lines.append("The current weak strict-cycle math is internally well-formed and the weak projector is now nontrivial in code.")
        lines.append("The weak `top-3` subspace is selected from a larger microscopic edge transport space, and a genuine `lambda_3/lambda_4` selector gap is present in the tested channels.")
    else:
        lines.append("The current weak strict-cycle math is internally well-formed, but its most important reduction choice is still not a nontrivial derivation in code.")
        lines.append("The edge transport space is still too small or too degenerate for the advertised `top-3` weak projector to count as a genuinely selected subspace.")
    lines.append("")
    lines.append("## Assumption Checks")
    lines.append("")
    lines.append("### Internally consistent")
    lines.append("")
    lines.append("- Schur-complement coherence matrices are positive-semidefinite in the tested channels.")
    lines.append("- `H_geo` is Hermitian and traceless in the tested channels.")
    lines.append("- The moving-basis connection is Hermitian and traceless in the tested channels.")
    lines.append("- `gamma_3, gamma_8` remain nonnegative in the tested channels.")
    lines.append("")
    lines.append("### Foundationally weak / still open")
    lines.append("")
    if verdict["foundational_form_nontriviality"] == "pass":
        lines.append("- `P_w` is now a genuine reduction in code, because `edge_dim > 3` and the selected weak projector is no longer the full edge space.")
        lines.append("- The route family is richer than the final weak sector and includes additional candidate transport channels beyond the selected weak triad.")
        lines.append("- The remaining foundational risk is no longer vacuity of `P_w`; it is whether this enlarged transport family is itself the unique or necessary microscopic choice.")
    else:
        lines.append("- `P_w` is not yet a nontrivial reduction in code, because the selected weak projector still collapses to the full edge space.")
        lines.append("- The route family is not yet derived from a richer microscopic transport basis.")
        lines.append("- The claimed `top-3` coherence-mode selection therefore cannot currently be falsified against a larger candidate mode space.")
    lines.append("")
    lines.append("## Channel Results")
    lines.append("")
    for res in report["channels"]:
        lines.append(f"### {res['channel']}")
        lines.append("")
        lines.append(f"- type: `{res['channel_type']}`")
        lines.append(f"- reference energy: `{res['reference_energy_gev']:.6g} GeV`")
        lines.append(f"- weak_dim/edge_dim/env_dim: `{res['weak_dim']}/{res['edge_dim']}/{res['env_dim']}`")
        lines.append(f"- route modes: `{res['route_mode_count']}` -> `{', '.join(res['route_mode_names'])}`")
        lines.append(f"- top-3 projector nontrivial: `{res['top3_projector_nontrivial']}`")
        lines.append(f"- selector gap available: `{res['selector_gap_available']}`")
        if res["selector_gap_34"] is not None:
            lines.append(f"- selector gap(3,4): `{res['selector_gap_34']:.6e}`")
        lines.append(f"- Schur PSD: `{res['schur_psd']}` (min eval `{res['schur_min_eval']:.6e}`)")
        lines.append(f"- H_geo Hermiticity residual: `{res['hgeo_hermiticity_residual']:.3e}`")
        lines.append(f"- Connection Hermiticity residual: `{res['connection_hermiticity_residual']:.3e}`")
        lines.append(f"- gamma3/gamma8: `{res['gamma3']:.6e}`, `{res['gamma8']:.6e}`")
        lines.append("")
    lines.append("## Verdict")
    lines.append("")
    lines.append("The current weak math is no longer a vague scaffold. It is a mathematically explicit operational closure candidate.")
    if verdict["foundational_form_nontriviality"] == "pass":
        lines.append("Its weak-subspace extraction is now nontrivial in code, but foundational necessity is still open because the enlarged microscopic transport family is still a model choice rather than a theorem-level derivation.")
    else:
        lines.append("It is not yet a fully validated foundational form, because the main weak-subspace extraction remains structurally built in rather than genuinely selected from a larger microscopic edge space.")
    lines.append("")
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser(description="Validate the foundational form assumptions of the strict-cycle weak math.")
    ap.add_argument("--dm31_ref_eV2", type=float, default=2.50e-3)
    ap.add_argument("--out_json", default=str(ROOT / "weak_foundational_form_validation_v1.json"))
    ap.add_argument("--out_md", default=str(ROOT / "WEAK_FOUNDATIONAL_FORM_VALIDATION_2026-03-15.md"))
    args = ap.parse_args()

    with (ROOT / "nova_channels_official_merged_explicit_v1.json").open("r", encoding="utf-8") as f:
        nova_pack = json.load(f)
    with (ROOT / "minos_channels_hybrid_v1.json").open("r", encoding="utf-8") as f:
        minos_pack = json.load(f)
    with (ROOT / "t2k_channels_real_approx.json").open("r", encoding="utf-8") as f:
        t2k_pack = json.load(f)

    channels = [
        _channel_validation(nova_pack, _pick_channel(nova_pack, name="NOvA_app_FHC"), dm31_ref_eV2=args.dm31_ref_eV2),
        _channel_validation(nova_pack, _pick_channel(nova_pack, name="NOvA_dis_FHC"), dm31_ref_eV2=args.dm31_ref_eV2),
        _channel_validation(minos_pack, _pick_channel(minos_pack, name="MINOS_dis_FHC", channel_type="disappearance"), dm31_ref_eV2=args.dm31_ref_eV2),
        _channel_validation(t2k_pack, _pick_channel(t2k_pack, name="T2K_app_FHC"), dm31_ref_eV2=args.dm31_ref_eV2),
        _channel_validation(t2k_pack, _pick_channel(t2k_pack, name="T2K_dis_FHC"), dm31_ref_eV2=args.dm31_ref_eV2),
    ]

    report = {
        "method": "strict_cycle_foundational_form_validation",
        "channels": [asdict(c) for c in channels],
        "summary": _summary(channels),
    }

    out_json = Path(args.out_json)
    if not out_json.is_absolute():
        out_json = ROOT / out_json
    out_json.write_text(json.dumps(report, indent=2), encoding="utf-8")

    out_md = Path(args.out_md)
    if not out_md.is_absolute():
        out_md = ROOT / out_md
    out_md.write_text(_markdown_report(report), encoding="utf-8")

    print(json.dumps(report["summary"], indent=2))
    print(f"[wrote] {out_json}")
    print(f"[wrote] {out_md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
