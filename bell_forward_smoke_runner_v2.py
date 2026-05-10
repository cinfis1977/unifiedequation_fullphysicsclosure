from __future__ import annotations

"""
bell_forward_smoke_runner_v2.py
===============================

Synthetic integration smoke runner for the Bell forward model v2 stack.

IMPORTANT
---------
This script is NOT a scientific evaluation and NOT a real-data scoring runner.
It exists only to verify that the full forward chain can be assembled and run:

    instance observables
      -> source builder
      -> Hamiltonian builder
      -> dissipator builder
      -> density-matrix evolution
      -> measurement map
      -> coincidence gate / reclassification
      -> J_model / S_model

Use this only for integration sanity checks.
Do not treat its outputs as evidence for or against the model.
"""

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

from substrate_fields_v2 import SubstrateParams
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
    EvolutionConfig,
    run_bell_forward_model_mode_p,
)


def _json_sanitize(obj: Any) -> Any:
    """Convert numpy / tuple / exotic values into JSON-safe primitives."""
    if isinstance(obj, dict):
        return {str(k): _json_sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_sanitize(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating,)):
        value = float(obj)
        if math.isfinite(value):
            return value
        return str(value)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, complex):
        return {"real": obj.real, "imag": obj.imag}
    if isinstance(obj, float):
        if math.isfinite(obj):
            return obj
        return str(obj)
    return obj


def _write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        json.dump(_json_sanitize(payload), f, indent=2, ensure_ascii=False)


def build_default_instance_observables(
    *,
    tau_A: float,
    tau_B: float,
    tau_s: float,
    O_s: float,
    C_s: float,
    M_s: float,
    phi_s: float,
) -> BellInstanceObservables:
    """Build a small synthetic BellInstanceObservables object for smoke usage.

    This is intentionally synthetic. It is only for integration sanity checks.
    """
    center_coords = np.array([0.0, 0.0], dtype=np.float64)
    center_index = (0, 0)

    source = SourceObservables(
        O_s=float(O_s),
        C_s=float(C_s),
        M_s=float(M_s),
        phi_s=float(phi_s),
        tau_s=float(tau_s),
        overlap_integral=1.0,
        center_coords=center_coords.copy(),
        center_index=center_index,
        local_weight_mass=1.0,
        metadata={
            "provenance": "synthetic_smoke",
            "note": "Not real data; integration sanity object only.",
        },
    )

    trace_A = PathTrace(
        side="A",
        points=np.array([[0.0, 0.0], [0.5, 0.0], [1.0, 0.0]], dtype=np.float64),
        indices=np.array([[0, 0], [1, 0], [2, 0]], dtype=np.int64),
        step_size=0.5,
        total_length=1.0,
        terminated_reason="synthetic_endpoint",
    )
    trace_B = PathTrace(
        side="B",
        points=np.array([[0.0, 0.0], [-0.5, 0.0], [-1.0, 0.0]], dtype=np.float64),
        indices=np.array([[0, 0], [0, 1], [0, 2]], dtype=np.int64),
        step_size=0.5,
        total_length=1.0,
        terminated_reason="synthetic_endpoint",
    )

    path_A = PathObservables(
        side="A",
        tau=float(tau_A),
        sigma=0.12,
        omega=0.30,
        b=0.10,
        a=0.08,
        c=0.88,
        ell=0.11,
        kappa=0.14,
        length=1.0,
        num_points=3,
        end_coords=np.array([1.0, 0.0], dtype=np.float64),
        end_index=(2, 0),
        trace=trace_A,
    )
    path_B = PathObservables(
        side="B",
        tau=float(tau_B),
        sigma=0.10,
        omega=0.28,
        b=0.09,
        a=0.07,
        c=0.90,
        ell=0.10,
        kappa=0.13,
        length=1.0,
        num_points=3,
        end_coords=np.array([-1.0, 0.0], dtype=np.float64),
        end_index=(0, 2),
        trace=trace_B,
    )

    return BellInstanceObservables(
        source=source,
        path_A=path_A,
        path_B=path_B,
    )


def build_default_substrate_params() -> SubstrateParams:
    """Build a fixed synthetic substrate parameter set for smoke usage."""
    return SubstrateParams(
        d_B=0.20,
        r_c=0.60,
        gamma_A=0.15,
        r_phi=0.80,
        gamma_C=0.18,
        lambda_L=0.25,
    )


def build_default_bridge_params() -> BellBridgeParams:
    """Build a fixed synthetic Bell bridge parameter set for smoke usage."""
    return BellBridgeParams(
        beta_C=0.70,
        r_M=0.80,
        r_kappa=0.60,
        r_LSigma=0.30,
        r_pb=0.20,
    )


def build_default_hamiltonian_params() -> BellHamiltonianParams:
    """Build a fixed synthetic Bell Hamiltonian parameter set for smoke usage."""
    return BellHamiltonianParams(
        g_lock=0.35,
        g_shear=0.22,
        g_omega_bias=1.00,
        g_branch_bias=0.90,
        g_pair_phase=0.50,
        g_pair_exchange=1.00,
        g_same_exchange=0.60,
        g_cross_kappa=0.50,
    )


def build_default_measurement_params(eta: float) -> MeasurementInterfaceParams:
    """Build a simple four-setting analyzer map for smoke usage."""
    setting_angle_map_A = coerce_setting_angle_map(
        {
            "a": 0.0,
            "a_prime": np.pi / 4.0,
        }
    )
    setting_angle_map_B = coerce_setting_angle_map(
        {
            "b": np.pi / 8.0,
            "b_prime": -np.pi / 8.0,
        }
    )

    return MeasurementInterfaceParams(
        setting_angle_map_A=setting_angle_map_A,
        setting_angle_map_B=setting_angle_map_B,
        detector_A=LocalDetectorEfficiencies.symmetric(eta),
        detector_B=LocalDetectorEfficiencies.symmetric(eta),
    )


def build_default_gate_params(delta: float) -> GateInterfaceParams:
    """Build one shared Gaussian coincidence gate for all setting pairs."""
    raw_gate_map = {
        ("a", "b"): {"mode": "gaussian", "delta": delta},
        ("a", "b_prime"): {"mode": "gaussian", "delta": delta},
        ("a_prime", "b"): {"mode": "gaussian", "delta": delta},
        ("a_prime", "b_prime"): {"mode": "gaussian", "delta": delta},
    }
    gate_map = coerce_setting_pair_gate_map(raw_gate_map)
    return GateInterfaceParams(
        setting_pair_gate_map=gate_map,
        default_spec=CoincidenceGateSpec(mode="gaussian", delta=delta),
    )


def build_default_layout() -> BellSettingLayout:
    """Build the four-setting Bell layout used by the smoke runner."""
    return BellSettingLayout(
        ab=("a", "b"),
        ab_prime=("a", "b_prime"),
        a_prime_b=("a_prime", "b"),
        a_prime_b_prime=("a_prime", "b_prime"),
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Synthetic integration smoke runner for bell_dynamic_forward_model_v2.py. "
            "This is NOT a real-data evaluation runner."
        )
    )
    parser.add_argument("--out_dir", type=str, default="out/bell_smoke_v2", help="Output directory.")
    parser.add_argument("--tag", type=str, default="smoke", help="Filename tag prefix.")
    parser.add_argument("--eta", type=float, default=0.82, help="Symmetric detector efficiency for smoke use.")
    parser.add_argument("--gate_delta", type=float, default=0.50, help="Shared Gaussian gate delta.")
    parser.add_argument("--steps", type=int, default=48, help="Evolution step count.")
    parser.add_argument("--t_final", type=float, default=1.00, help="Evolution final time.")
    parser.add_argument("--method", type=str, default="rk4", choices=("rk4", "euler"), help="Evolution integrator.")
    parser.add_argument("--tau_A", type=float, default=1.10, help="Synthetic path_A tau.")
    parser.add_argument("--tau_B", type=float, default=0.95, help="Synthetic path_B tau.")
    parser.add_argument("--tau_s", type=float, default=0.60, help="Synthetic source tau_s.")
    parser.add_argument("--O_s", type=float, default=0.88, help="Synthetic source overlap observable.")
    parser.add_argument("--C_s", type=float, default=0.84, help="Synthetic source coherence observable.")
    parser.add_argument("--M_s", type=float, default=0.12, help="Synthetic source mismatch observable.")
    parser.add_argument("--phi_s", type=float, default=0.20, help="Synthetic source phase observable.")
    parser.add_argument(
        "--strict",
        action="store_true",
        help=(
            "Return nonzero exit code if gate normalization/reclassification or "
            "other core audit checks fail."
        ),
    )
    return parser


def summarize_core_audit(artifacts: dict[str, Any]) -> dict[str, Any]:
    state_audit = artifacts["state_audit"]
    separation = state_audit["separation_checks"]

    return {
        "J_model": artifacts["summary"]["J_model"],
        "S_model": artifacts["summary"]["S_model"],
        "measurement_raw_normalization_ok": state_audit["measurement_raw_normalization_ok"],
        "gate_reclassification_ok": state_audit["gate_reclassification_ok"],
        "gated_probability_normalization_ok": state_audit["gated_probability_normalization_ok"],
        "detector_inefficiency_absent_from_dissipator": separation["detector_inefficiency_absent_from_dissipator"],
        "analyzer_settings_absent_from_propagation": separation["analyzer_settings_absent_from_propagation"],
        "same_event_model_used_for_J_and_S": separation["same_event_model_used_for_J_and_S"],
    }


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    instance_observables = build_default_instance_observables(
        tau_A=args.tau_A,
        tau_B=args.tau_B,
        tau_s=args.tau_s,
        O_s=args.O_s,
        C_s=args.C_s,
        M_s=args.M_s,
        phi_s=args.phi_s,
    )

    substrate_params = build_default_substrate_params()
    bridge_params = build_default_bridge_params()
    hamiltonian_params = build_default_hamiltonian_params()
    measurement_params = build_default_measurement_params(eta=args.eta)
    gate_params = build_default_gate_params(delta=args.gate_delta)
    layout = build_default_layout()

    evolution_cfg = EvolutionConfig(
        t_final=float(args.t_final),
        num_steps=int(args.steps),
        method=str(args.method),
        renormalize_trace_each_step=True,
        enforce_hermiticity_each_step=True,
    )

    artifacts = run_bell_forward_model_mode_p(
        substrate_params=substrate_params,
        bridge_params=bridge_params,
        hamiltonian_params=hamiltonian_params,
        measurement_params=measurement_params,
        gate_params=gate_params,
        layout=layout,
        instance_observables=instance_observables,
        evolution_cfg=evolution_cfg,
    ).to_dict()

    summary_path = out_dir / f"{args.tag}.summary.json"
    audit_path = out_dir / f"{args.tag}.state_audit.json"
    telemetry_path = out_dir / f"{args.tag}.telemetry.json"
    inputs_path = out_dir / f"{args.tag}.inputs.json"

    _write_json(summary_path, artifacts["summary"])
    _write_json(audit_path, artifacts["state_audit"])
    _write_json(telemetry_path, artifacts["telemetry"])
    _write_json(
        inputs_path,
        {
            "note": "Synthetic smoke inputs only. Not for scientific evaluation.",
            "eta": args.eta,
            "gate_delta": args.gate_delta,
            "steps": args.steps,
            "t_final": args.t_final,
            "method": args.method,
            "synthetic_observables": {
                "tau_A": args.tau_A,
                "tau_B": args.tau_B,
                "tau_s": args.tau_s,
                "O_s": args.O_s,
                "C_s": args.C_s,
                "M_s": args.M_s,
                "phi_s": args.phi_s,
            },
        },
    )

    core = summarize_core_audit(artifacts)

    print("=== bell_forward_smoke_runner_v2 ===")
    print(f"out_dir: {out_dir}")
    print(f"summary : {summary_path}")
    print(f"audit   : {audit_path}")
    print(f"telemetry: {telemetry_path}")
    print()
    print(json.dumps(_json_sanitize(core), indent=2, ensure_ascii=False))

    issues: list[str] = []
    if not core["measurement_raw_normalization_ok"]:
        issues.append("measurement_raw_normalization_ok=False")
    if not core["gate_reclassification_ok"]:
        issues.append("gate_reclassification_ok=False")
    if not core["gated_probability_normalization_ok"]:
        issues.append("gated_probability_normalization_ok=False")
    if not core["detector_inefficiency_absent_from_dissipator"]:
        issues.append("detector_inefficiency_absent_from_dissipator=False")
    if not core["analyzer_settings_absent_from_propagation"]:
        issues.append("analyzer_settings_absent_from_propagation=False")
    if not core["same_event_model_used_for_J_and_S"]:
        issues.append("same_event_model_used_for_J_and_S=False")

    if issues:
        print()
        print("ATTENTION:")
        for item in issues:
            print(f" - {item}")
        return 2 if args.strict else 0

    return 0


if __name__ == "__main__":
    raise SystemExit(main())