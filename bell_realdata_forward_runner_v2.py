from __future__ import annotations

"""
bell_realdata_forward_runner_v2.py
=================================

Real-data evaluation runner for the Bell forward model v2 stack.

Role
----
This file does NOT parse raw NIST/HDF5 event data.
It consumes:
- observed Bell summary (already built elsewhere),
- locked parameter JSON,
- Mode P: extracted instance observables JSON
  OR
- Mode F: substrate snapshots JSON,

then runs the Bell forward model and writes:
- *_summary.json
- *_state_audit.json
- *_telemetry.json

Honest scope
------------
This is an evaluation runner / connector layer.
It is not a raw-data parser and not a parameter-fitting script.
"""

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

from substrate_fields_v2 import SubstrateParams, SubstrateState
from substrate_observables_v2 import (
    BellInstanceObservables,
    PathObservables,
    PathTrace,
    SourceObservables,
)
from bell_source_builder_v2 import BellBridgeParams
from bell_hamiltonian_builder_v2 import BellHamiltonianParams
from bell_measurement_builder_v2 import (
    LocalDetectorEfficiencies,
    MeasurementInterfaceParams,
    coerce_setting_angle_map,
)
from bell_gate_builder_v2 import (
    BellSettingLayout,
    CoincidenceGateSpec,
    GateInterfaceParams,
    coerce_setting_pair_gate_map,
)
from bell_dynamic_forward_model_v2 import (
    BellForwardArtifacts,
    BellForwardInputs,
    EvolutionConfig,
    run_bell_forward_model_v2,
)


def _load_json(path: str | Path) -> Any:
    with Path(path).open("r", encoding="utf-8") as f:
        return json.load(f)


def _json_sanitize(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _json_sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_sanitize(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating,)):
        value = float(obj)
        return value if math.isfinite(value) else str(value)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, complex):
        return {"real": obj.real, "imag": obj.imag}
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else str(obj)
    return obj


def _write_json(path: str | Path, payload: Any) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        json.dump(_json_sanitize(payload), f, indent=2, ensure_ascii=False)


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(
        _json_sanitize(obj),
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
    ).encode("utf-8")


def _sha256_of_json_obj(obj: Any) -> str:
    return hashlib.sha256(_canonical_json_bytes(obj)).hexdigest()


def _sha256_of_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _require(mapping: Mapping[str, Any], key: str) -> Any:
    if key not in mapping:
        raise KeyError(f"Missing required key {key!r}.")
    return mapping[key]


def _coerce_float(x: Any, name: str) -> float:
    value = float(x)
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {x!r}.")
    return value


def _coerce_int(x: Any, name: str) -> int:
    value = int(x)
    return value


def _coerce_substrate_params(d: Mapping[str, Any]) -> SubstrateParams:
    return SubstrateParams(
        d_B=_coerce_float(_require(d, "d_B"), "d_B"),
        r_c=_coerce_float(_require(d, "r_c"), "r_c"),
        gamma_A=_coerce_float(_require(d, "gamma_A"), "gamma_A"),
        r_phi=_coerce_float(_require(d, "r_phi"), "r_phi"),
        gamma_C=_coerce_float(_require(d, "gamma_C"), "gamma_C"),
        lambda_L=_coerce_float(_require(d, "lambda_L"), "lambda_L"),
        eps_dir=_coerce_float(d.get("eps_dir", 1.0e-12), "eps_dir"),
        eps_den=_coerce_float(d.get("eps_den", 1.0e-12), "eps_den"),
    )


def _coerce_bridge_params(d: Mapping[str, Any]) -> BellBridgeParams:
    return BellBridgeParams(
        beta_C=_coerce_float(_require(d, "beta_C"), "beta_C"),
        r_M=_coerce_float(_require(d, "r_M"), "r_M"),
        r_kappa=_coerce_float(_require(d, "r_kappa"), "r_kappa"),
        r_LSigma=_coerce_float(_require(d, "r_LSigma"), "r_LSigma"),
        r_pb=_coerce_float(_require(d, "r_pb"), "r_pb"),
        eps=_coerce_float(d.get("eps", 1.0e-12), "eps"),
    )


def _coerce_hamiltonian_params(d: Mapping[str, Any]) -> BellHamiltonianParams:
    return BellHamiltonianParams(
        g_lock=_coerce_float(_require(d, "g_lock"), "g_lock"),
        g_shear=_coerce_float(_require(d, "g_shear"), "g_shear"),
        g_omega_bias=_coerce_float(d.get("g_omega_bias", 1.0), "g_omega_bias"),
        g_branch_bias=_coerce_float(d.get("g_branch_bias", 1.0), "g_branch_bias"),
        g_pair_phase=_coerce_float(d.get("g_pair_phase", 1.0), "g_pair_phase"),
        g_pair_exchange=_coerce_float(d.get("g_pair_exchange", 1.0), "g_pair_exchange"),
        g_same_exchange=_coerce_float(d.get("g_same_exchange", 1.0), "g_same_exchange"),
        g_cross_kappa=_coerce_float(d.get("g_cross_kappa", 1.0), "g_cross_kappa"),
        eps=_coerce_float(d.get("eps", 1.0e-12), "eps"),
    )


def _coerce_detector_efficiencies(d: Mapping[str, Any]) -> LocalDetectorEfficiencies:
    return LocalDetectorEfficiencies(
        eta_plus=_coerce_float(_require(d, "eta_plus"), "eta_plus"),
        eta_minus=_coerce_float(_require(d, "eta_minus"), "eta_minus"),
    )


def _coerce_measurement_params(d: Mapping[str, Any]) -> MeasurementInterfaceParams:
    map_A = coerce_setting_angle_map(_require(d, "setting_angle_map_A"))
    map_B = coerce_setting_angle_map(_require(d, "setting_angle_map_B"))
    det_A = _coerce_detector_efficiencies(_require(d, "detector_A"))
    det_B = _coerce_detector_efficiencies(_require(d, "detector_B"))
    return MeasurementInterfaceParams(
        setting_angle_map_A=map_A,
        setting_angle_map_B=map_B,
        detector_A=det_A,
        detector_B=det_B,
        eps=_coerce_float(d.get("eps", 1.0e-12), "measurement eps"),
    )


def _coerce_gate_spec(value: Any) -> CoincidenceGateSpec:
    if isinstance(value, Mapping):
        return CoincidenceGateSpec(
            mode=str(value.get("mode", "gaussian")),
            delta=_coerce_float(_require(value, "delta"), "gate delta"),
            t_center=_coerce_float(value.get("t_center", 0.0), "gate t_center"),
            clamp_q=bool(value.get("clamp_q", True)),
            asymmetry_gain=_coerce_float(value.get("asymmetry_gain", 1.0), "asymmetry_gain"),
            zero_share_scale=_coerce_float(value.get("zero_share_scale", 0.5), "zero_share_scale"),
        )
    if isinstance(value, (int, float)):
        return CoincidenceGateSpec(mode="gaussian", delta=float(value))
    raise TypeError(f"Unsupported gate spec value: {value!r}")


def _coerce_gate_params(d: Mapping[str, Any]) -> GateInterfaceParams:
    raw_map = _require(d, "setting_pair_gate_map")
    gate_map = coerce_setting_pair_gate_map(raw_map)
    default_spec = d.get("default_spec", None)
    return GateInterfaceParams(
        setting_pair_gate_map=gate_map,
        default_spec=None if default_spec is None else _coerce_gate_spec(default_spec),
        eps=_coerce_float(d.get("eps", 1.0e-12), "gate eps"),
    )


def _coerce_layout(d: Mapping[str, Any]) -> BellSettingLayout:
    return BellSettingLayout(
        ab=tuple(_require(d, "ab")),
        ab_prime=tuple(_require(d, "ab_prime")),
        a_prime_b=tuple(_require(d, "a_prime_b")),
        a_prime_b_prime=tuple(_require(d, "a_prime_b_prime")),
    )


def _coerce_evolution_config(d: Mapping[str, Any] | None) -> EvolutionConfig:
    d = {} if d is None else dict(d)
    return EvolutionConfig(
        t_final=None if d.get("t_final", None) is None else _coerce_float(d["t_final"], "t_final"),
        num_steps=_coerce_int(d.get("num_steps", 128), "num_steps"),
        method=str(d.get("method", "rk4")),
        renormalize_trace_each_step=bool(d.get("renormalize_trace_each_step", True)),
        enforce_hermiticity_each_step=bool(d.get("enforce_hermiticity_each_step", True)),
        eps=_coerce_float(d.get("eps", 1.0e-12), "evolution eps"),
    )


def _coerce_path_trace(d: Mapping[str, Any]) -> PathTrace:
    return PathTrace(
        side=str(_require(d, "side")),
        points=np.asarray(_require(d, "points"), dtype=np.float64),
        indices=np.asarray(_require(d, "indices"), dtype=np.int64),
        step_size=_coerce_float(_require(d, "step_size"), "path step_size"),
        total_length=_coerce_float(_require(d, "total_length"), "path total_length"),
        terminated_reason=str(_require(d, "terminated_reason")),
    )


def _coerce_path_observables(d: Mapping[str, Any]) -> PathObservables:
    return PathObservables(
        side=str(_require(d, "side")),
        tau=_coerce_float(_require(d, "tau"), "tau"),
        sigma=_coerce_float(_require(d, "sigma"), "sigma"),
        omega=_coerce_float(_require(d, "omega"), "omega"),
        b=_coerce_float(_require(d, "b"), "b"),
        a=_coerce_float(_require(d, "a"), "a"),
        c=_coerce_float(_require(d, "c"), "c"),
        ell=_coerce_float(_require(d, "ell"), "ell"),
        kappa=_coerce_float(_require(d, "kappa"), "kappa"),
        length=_coerce_float(_require(d, "length"), "length"),
        num_points=_coerce_int(_require(d, "num_points"), "num_points"),
        end_coords=np.asarray(_require(d, "end_coords"), dtype=np.float64),
        end_index=tuple(_require(d, "end_index")),
        trace=_coerce_path_trace(_require(d, "trace")),
    )


def _coerce_source_observables(d: Mapping[str, Any]) -> SourceObservables:
    return SourceObservables(
        O_s=_coerce_float(_require(d, "O_s"), "O_s"),
        C_s=_coerce_float(_require(d, "C_s"), "C_s"),
        M_s=_coerce_float(_require(d, "M_s"), "M_s"),
        phi_s=_coerce_float(_require(d, "phi_s"), "phi_s"),
        tau_s=_coerce_float(_require(d, "tau_s"), "tau_s"),
        overlap_integral=_coerce_float(_require(d, "overlap_integral"), "overlap_integral"),
        center_coords=np.asarray(_require(d, "center_coords"), dtype=np.float64),
        center_index=tuple(_require(d, "center_index")),
        local_weight_mass=_coerce_float(_require(d, "local_weight_mass"), "local_weight_mass"),
        metadata=dict(d.get("metadata", {})),
    )


def _coerce_instance_observables(d: Mapping[str, Any]) -> BellInstanceObservables:
    return BellInstanceObservables(
        source=_coerce_source_observables(_require(d, "source")),
        path_A=_coerce_path_observables(_require(d, "path_A")),
        path_B=_coerce_path_observables(_require(d, "path_B")),
    )


def _coerce_substrate_state(d: Mapping[str, Any]) -> SubstrateState:
    return SubstrateState(
        b1=np.asarray(_require(d, "b1"), dtype=np.float64),
        b2=np.asarray(_require(d, "b2"), dtype=np.float64),
        phi=np.asarray(_require(d, "phi"), dtype=np.float64),
        t=None if d.get("t", None) is None else _coerce_float(d["t"], "snapshot t"),
        metadata=dict(d.get("metadata", {})),
    )


def _coerce_snapshots(payload: Any) -> list[SubstrateState]:
    if not isinstance(payload, list) or not payload:
        raise ValueError("snapshots JSON must be a non-empty list.")
    return [_coerce_substrate_state(item) for item in payload]


def _extract_observed_terms(d: Mapping[str, Any]) -> dict[str, float] | None:
    needed = ("N_pp_ab", "N_p0_abp", "N_0p_apb", "N_pp_apbp")

    if "observed_terms" in d and isinstance(d["observed_terms"], Mapping):
        src = d["observed_terms"]
        if all(k in src for k in needed):
            return {k: _coerce_float(src[k], k) for k in needed}

    if all(k in d for k in needed):
        return {k: _coerce_float(d[k], k) for k in needed}

    return None


def _compute_J_observed_from_terms(terms: Mapping[str, float]) -> float:
    return float(
        terms["N_pp_ab"]
        - terms["N_p0_abp"]
        - terms["N_0p_apb"]
        - terms["N_pp_apbp"]
    )


def _extract_J_observed(d: Mapping[str, Any]) -> float:
    candidates = (
        "J_observed",
        "J_obs",
        "J",
    )
    for key in candidates:
        if key in d:
            return _coerce_float(d[key], key)

    terms = _extract_observed_terms(d)
    if terms is not None:
        return _compute_J_observed_from_terms(terms)

    raise KeyError(
        "Observed summary must contain J_observed (or alias) or the four observed terms "
        "{N_pp_ab, N_p0_abp, N_0p_apb, N_pp_apbp}."
    )


def _extract_run_window(d: Mapping[str, Any]) -> tuple[str, str]:
    run = str(d.get("run", d.get("run_id", "unknown_run")))
    window = str(d.get("window", d.get("slot_window", "unknown_window")))
    return run, window


def _sign(x: float, eps: float = 1.0e-15) -> int:
    if x > eps:
        return 1
    if x < -eps:
        return -1
    return 0


def _build_output_prefix(
    out_dir: Path,
    explicit_prefix: str | None,
    observed_summary: Mapping[str, Any],
) -> Path:
    if explicit_prefix is not None:
        return out_dir / explicit_prefix

    run, window = _extract_run_window(observed_summary)
    safe_run = "".join(ch if ch.isalnum() or ch in ("-", "_") else "_" for ch in run)
    safe_window = "".join(ch if ch.isalnum() or ch in ("-", "_") else "_" for ch in window)
    return out_dir / f"{safe_run}_{safe_window}"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Real-data evaluation runner for bell_dynamic_forward_model_v2.py. "
            "Consumes observed Bell summary + locked params + Mode P observables or Mode F snapshots. "
            "Does NOT parse raw HDF5/events."
        )
    )
    parser.add_argument("--observed_summary_json", required=True, help="Observed Bell summary JSON.")
    parser.add_argument("--params_json", required=True, help="Locked Bell parameter/config JSON.")
    parser.add_argument(
        "--instance_observables_json",
        default=None,
        help="Mode P input: extracted BellInstanceObservables JSON.",
    )
    parser.add_argument(
        "--snapshots_json",
        default=None,
        help="Mode F input: substrate snapshots JSON list.",
    )
    parser.add_argument(
        "--mode",
        choices=("P", "F"),
        default=None,
        help="Execution mode override. Defaults to params_json['mode'] if present, else inferred.",
    )
    parser.add_argument("--out_dir", default="out/bell_realdata_eval_v2", help="Output directory.")
    parser.add_argument("--out_prefix", default=None, help="Optional output prefix.")
    parser.add_argument(
        "--params_hash_mode",
        choices=("file", "canonical_json"),
        default="file",
        help="Hash raw params file bytes or canonicalized JSON payload.",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help=(
            "Return nonzero exit code if core audit checks fail "
            "(gate normalization, separation checks, etc.)."
        ),
    )
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    observed_summary_payload = _load_json(args.observed_summary_json)
    if not isinstance(observed_summary_payload, Mapping):
        raise TypeError("observed_summary_json must load to a JSON object.")

    params_payload = _load_json(args.params_json)
    if not isinstance(params_payload, Mapping):
        raise TypeError("params_json must load to a JSON object.")

    substrate_params = _coerce_substrate_params(_require(params_payload, "substrate_params"))
    bridge_params = _coerce_bridge_params(_require(params_payload, "bridge_params"))
    hamiltonian_params = _coerce_hamiltonian_params(_require(params_payload, "hamiltonian_params"))
    measurement_params = _coerce_measurement_params(_require(params_payload, "measurement_params"))
    gate_params = _coerce_gate_params(_require(params_payload, "gate_params"))
    layout = _coerce_layout(_require(params_payload, "layout"))
    evolution_cfg = _coerce_evolution_config(params_payload.get("evolution", None))

    mode = args.mode
    if mode is None:
        if "mode" in params_payload:
            mode = str(params_payload["mode"])
        elif args.instance_observables_json is not None:
            mode = "P"
        elif args.snapshots_json is not None:
            mode = "F"
        else:
            mode = "P"

    instance_observables = None
    snapshots = None

    if mode == "P":
        if args.instance_observables_json is None:
            raise ValueError("Mode P requires --instance_observables_json.")
        instance_payload = _load_json(args.instance_observables_json)
        if not isinstance(instance_payload, Mapping):
            raise TypeError("instance_observables_json must load to a JSON object.")
        instance_observables = _coerce_instance_observables(instance_payload)
    elif mode == "F":
        if args.snapshots_json is None:
            raise ValueError("Mode F requires --snapshots_json.")
        snapshots_payload = _load_json(args.snapshots_json)
        snapshots = _coerce_snapshots(snapshots_payload)
    else:
        raise ValueError(f"Unsupported mode {mode!r}.")

    spacing = params_payload.get("spacing", 1.0)
    times = params_payload.get("times", None)
    local_radius_cells = float(params_payload.get("local_radius_cells", 1.5))
    path_step_size = params_payload.get("path_step_size", None)
    path_max_steps = int(params_payload.get("path_max_steps", 256))
    path_min_flux_norm = float(params_payload.get("path_min_flux_norm", 1.0e-12))
    path_max_length = params_payload.get("path_max_length", None)

    inputs = BellForwardInputs(
        mode=mode,
        substrate_params=substrate_params,
        bridge_params=bridge_params,
        hamiltonian_params=hamiltonian_params,
        measurement_params=measurement_params,
        gate_params=gate_params,
        layout=layout,
        instance_observables=instance_observables,
        snapshots=snapshots,
        spacing=spacing,
        times=times,
        local_radius_cells=local_radius_cells,
        path_step_size=path_step_size,
        path_max_steps=path_max_steps,
        path_min_flux_norm=path_min_flux_norm,
        path_max_length=path_max_length,
    )

    artifacts: BellForwardArtifacts = run_bell_forward_model_v2(
        inputs=inputs,
        evolution_cfg=evolution_cfg,
    )

    J_observed = _extract_J_observed(observed_summary_payload)
    observed_terms = _extract_observed_terms(observed_summary_payload)
    J_model = float(artifacts.summary["J_model"])
    delta_J = float(J_model - J_observed)
    abs_delta_J = abs(delta_J)
    sign_match = bool(_sign(J_model) == _sign(J_observed))

    if args.params_hash_mode == "file":
        params_hash = _sha256_of_file(args.params_json)
    else:
        params_hash = _sha256_of_json_obj(params_payload)

    run, window = _extract_run_window(observed_summary_payload)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_prefix = _build_output_prefix(out_dir, args.out_prefix, observed_summary_payload)

    summary_payload = dict(artifacts.summary)
    summary_payload.update(
        {
            "run": run,
            "window": window,
            "J_observed": float(J_observed),
            "J_model": float(J_model),
            "delta_J": float(delta_J),
            "abs_delta_J": float(abs_delta_J),
            "sign_match": bool(sign_match),
            "params_hash": params_hash,
            "observed_summary_source": str(Path(args.observed_summary_json)),
            "params_source": str(Path(args.params_json)),
            "mode": mode,
        }
    )
    if observed_terms is not None:
        summary_payload["observed_terms"] = {k: float(v) for k, v in observed_terms.items()}

    state_audit_payload = dict(artifacts.state_audit)
    state_audit_payload["realdata_eval"] = {
        "run": run,
        "window": window,
        "J_observed": float(J_observed),
        "J_model": float(J_model),
        "delta_J": float(delta_J),
        "abs_delta_J": float(abs_delta_J),
        "sign_match": bool(sign_match),
        "params_hash": params_hash,
        "observed_summary_source": str(Path(args.observed_summary_json)),
        "params_source": str(Path(args.params_json)),
        "mode": mode,
    }
    if observed_terms is not None:
        state_audit_payload["realdata_eval"]["observed_terms"] = {
            k: float(v) for k, v in observed_terms.items()
        }

    telemetry_payload = dict(artifacts.telemetry)
    telemetry_payload["realdata_eval"] = {
        "run": run,
        "window": window,
        "J_observed": float(J_observed),
        "J_model": float(J_model),
        "delta_J": float(delta_J),
        "params_hash": params_hash,
        "mode": mode,
        "cli": {
            "observed_summary_json": str(Path(args.observed_summary_json)),
            "params_json": str(Path(args.params_json)),
            "instance_observables_json": None
            if args.instance_observables_json is None
            else str(Path(args.instance_observables_json)),
            "snapshots_json": None
            if args.snapshots_json is None
            else str(Path(args.snapshots_json)),
            "params_hash_mode": args.params_hash_mode,
            "strict": bool(args.strict),
        },
    }

    summary_path = Path(f"{out_prefix}_summary.json")
    audit_path = Path(f"{out_prefix}_state_audit.json")
    telemetry_path = Path(f"{out_prefix}_telemetry.json")

    _write_json(summary_path, summary_payload)
    _write_json(audit_path, state_audit_payload)
    _write_json(telemetry_path, telemetry_payload)

    print("=== bell_realdata_forward_runner_v2 ===")
    print(f"run         : {run}")
    print(f"window      : {window}")
    print(f"mode        : {mode}")
    print(f"J_observed  : {J_observed}")
    print(f"J_model     : {J_model}")
    print(f"delta_J     : {delta_J}")
    print(f"abs_delta_J : {abs_delta_J}")
    print(f"sign_match  : {sign_match}")
    print(f"params_hash : {params_hash}")
    print(f"[OK] wrote  : {summary_path}")
    print(f"[OK] wrote  : {audit_path}")
    print(f"[OK] wrote  : {telemetry_path}")

    issues: list[str] = []

    sep = state_audit_payload.get("separation_checks", {})
    if not bool(state_audit_payload.get("measurement_raw_normalization_ok", False)):
        issues.append("measurement_raw_normalization_ok=False")
    if not bool(state_audit_payload.get("gate_reclassification_ok", False)):
        issues.append("gate_reclassification_ok=False")
    if not bool(state_audit_payload.get("gated_probability_normalization_ok", False)):
        issues.append("gated_probability_normalization_ok=False")
    if not bool(sep.get("detector_inefficiency_absent_from_dissipator", False)):
        issues.append("detector_inefficiency_absent_from_dissipator=False")
    if not bool(sep.get("analyzer_settings_absent_from_propagation", False)):
        issues.append("analyzer_settings_absent_from_propagation=False")
    if not bool(sep.get("same_event_model_used_for_J_and_S", False)):
        issues.append("same_event_model_used_for_J_and_S=False")

    if issues:
        print()
        print("AUDIT ATTENTION:")
        for item in issues:
            print(f" - {item}")
        return 2 if args.strict else 0

    return 0


if __name__ == "__main__":
    raise SystemExit(main())