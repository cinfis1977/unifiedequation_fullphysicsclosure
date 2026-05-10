from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Mapping


THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import bell_dynamic_forward_model_v1 as forward_model


TEST_LABEL = "BELL_FORWARD_MECHANISM_TEST_V1"
DEFAULT_SYNTHETIC_COUNTS = {"00": 100000, "01": 100000, "10": 100000, "11": 100000}
DEFAULT_RUN_CTX = {
    "run_id": "synthetic_mechanism_gate",
    "window": "toy_smoketest_only",
    "settings_counts": DEFAULT_SYNTHETIC_COUNTS,
    "gap_metadata": {"gap_center": 0.0, "gap_spread": 0.0},
}


def _closed_ideal_delta() -> Dict[str, Any]:
    return {
        "creation_note": "Toy/smoketest only. Closed ideal singlet with fixed CHSH angles. Not a locked real-data parameter file.",
        "solver": {
            "n_steps": 1,
            "lambda_max": 0.0,
            "integrator": "rk4",
            "project_every": 0,
            "positivity_tol": 1e-10,
        },
        "source_state": {
            "family": "psi_minus",
            "mixing_visibility": 1.0,
            "alpha": math.pi / 4.0,
            "phase": 0.0,
        },
        "hamiltonian": {
            "omega_a": 0.0,
            "omega_b": 0.0,
            "couplings": {"xx": 0.0, "yy": 0.0, "zz": 0.0},
            "bias": {"a": 0.0, "ap": 0.0, "b": 0.0, "bp": 0.0},
            "external_map": {
                "gap_norm": 1.0,
                "spread_norm": 1.0,
                "gap_coupling_shift": 0.0,
                "spread_coupling_shift": 0.0,
                "common_phase_slope": 0.0,
            },
        },
        "dissipators": {
            "dephasing": {"gamma_a": 0.0, "gamma_b": 0.0},
            "amplitude_damping": {"gamma_a": 0.0, "gamma_b": 0.0},
            "common_memory": {"gamma": 0.0},
            "external_map": {
                "gap_norm": 1.0,
                "spread_norm": 1.0,
                "dephasing_boost": 0.0,
                "amplitude_boost": 0.0,
                "memory_boost": 0.0,
            },
        },
        "measurement": {
            "a": {"theta": 0.0, "phi": 0.0, "eta": 1.0},
            "ap": {"theta": math.pi / 2.0, "phi": 0.0, "eta": 1.0},
            "b": {"theta": math.pi / 4.0, "phi": 0.0, "eta": 1.0},
            "bp": {"theta": -math.pi / 4.0, "phi": 0.0, "eta": 1.0},
        },
    }


TOY_CASES: List[Dict[str, Any]] = [
    {
        "case_id": "toy_closed_ideal_singlet_chsh",
        "kind": "toy/smoketest-only",
        "rationale": "Closed-form singlet smoke test with fixed ideal measurements. Declared by construction; no search/tuning.",
        "params_delta": _closed_ideal_delta(),
    },
    {
        "case_id": "toy_closed_maximally_mixed_null",
        "kind": "toy/smoketest-only",
        "rationale": "Null-style contrast case. Same closed setting geometry, but maximally mixed source state should suppress CHSH signal.",
        "params_delta": {
            **_closed_ideal_delta(),
            "creation_note": "Toy/smoketest only. Closed maximally mixed null contrast. Not a locked real-data parameter file.",
            "source_state": {
                "family": "psi_minus",
                "mixing_visibility": 0.0,
                "alpha": math.pi / 4.0,
                "phase": 0.0,
            },
        },
    },
    {
        "case_id": "toy_current_engine_default_scaffold",
        "kind": "toy/smoketest-only",
        "rationale": "Current engine default scaffold as-is, evaluated once with fixed synthetic metadata and no parameter search.",
        "params_delta": {
            "creation_note": "Toy/smoketest only. Current engine default scaffold checked once as a fixed synthetic gate. Not a locked real-data parameter file.",
        },
    },
]


def canonicalize(obj: Any) -> Any:
    return forward_model.canonicalize_for_hash(obj)


def build_case_params(case: Mapping[str, Any]) -> Dict[str, Any]:
    return forward_model.deep_merge(forward_model.DEFAULT_PARAMS, case["params_delta"])


def mathematical_integrity_pass(result: Mapping[str, Any], trace_tol: float, herm_tol: float, min_eig_tol: float) -> bool:
    telemetry = result["__telemetry__"]
    return (
        float(telemetry["final_trace_error"]) <= trace_tol
        and float(telemetry["final_hermiticity_error"]) <= herm_tol
        and float(telemetry["final_min_eigenvalue"]) >= min_eig_tol
    )


def bell_direction_pass(result: Mapping[str, Any], j_threshold: float, abs_s_threshold: float) -> bool:
    j_ok = float(result["J_model_prob"]) > j_threshold
    s_ok = abs(float(result["S_model"])) > abs_s_threshold
    return bool(j_ok or s_ok)


def run_case(case: Mapping[str, Any], trace_tol: float, herm_tol: float, min_eig_tol: float, j_threshold: float, abs_s_threshold: float) -> Dict[str, Any]:
    params = build_case_params(case)
    result = forward_model.compute_bell_probabilities(DEFAULT_RUN_CTX, params)
    math_ok = mathematical_integrity_pass(result, trace_tol=trace_tol, herm_tol=herm_tol, min_eig_tol=min_eig_tol)
    bell_ok = bell_direction_pass(result, j_threshold=j_threshold, abs_s_threshold=abs_s_threshold)

    return {
        "case_id": case["case_id"],
        "kind": case["kind"],
        "rationale": case["rationale"],
        "is_real_data_eval": False,
        "is_performance_claim": False,
        "uses_parameter_search": False,
        "uses_observed_probability_injection": False,
        "uses_target_run_fit": False,
        "counts_per_setting": dict(DEFAULT_SYNTHETIC_COUNTS),
        "thresholds": {
            "J_model_prob_gt": float(j_threshold),
            "abs_S_model_gt": float(abs_s_threshold),
            "trace_tol": float(trace_tol),
            "hermiticity_tol": float(herm_tol),
            "min_eigenvalue_tol": float(min_eig_tol),
        },
        "pass_flags": {
            "mathematical_integrity": bool(math_ok),
            "bell_direction_viable": bool(bell_ok),
            "case_pass": bool(math_ok and bell_ok),
        },
        "summary": {
            "J_model_prob": float(result["J_model_prob"]),
            "J_model_count": float(result["J_model_count"]),
            "S_model": float(result["S_model"]),
            "locked_param_hash": str(result["__telemetry__"]["locked_param_hash"]),
            "positivity_repair_needed": bool(result["__telemetry__"]["positivity_repair_needed"]),
            "final_trace_error": float(result["__telemetry__"]["final_trace_error"]),
            "final_hermiticity_error": float(result["__telemetry__"]["final_hermiticity_error"]),
            "final_min_eigenvalue": float(result["__telemetry__"]["final_min_eigenvalue"]),
        },
        "result": result,
    }


def run_all_cases(trace_tol: float, herm_tol: float, min_eig_tol: float, j_threshold: float, abs_s_threshold: float) -> Dict[str, Any]:
    case_results = [
        run_case(
            case,
            trace_tol=trace_tol,
            herm_tol=herm_tol,
            min_eig_tol=min_eig_tol,
            j_threshold=j_threshold,
            abs_s_threshold=abs_s_threshold,
        )
        for case in TOY_CASES
    ]

    passed_case_ids = [case["case_id"] for case in case_results if case["pass_flags"]["case_pass"]]
    bell_viable_case_ids = [case["case_id"] for case in case_results if case["pass_flags"]["bell_direction_viable"]]
    integrity_fail_case_ids = [case["case_id"] for case in case_results if not case["pass_flags"]["mathematical_integrity"]]
    overall_pass = len(passed_case_ids) > 0
    out = {
        "test_label": TEST_LABEL,
        "purpose": "Synthetic mechanism gate only. Not a real-data eval, not a performance pass, not a locked-parameter claim.",
        "provider_under_test": forward_model.PROVIDER_LABEL,
        "is_real_data_eval": False,
        "is_performance_claim": False,
        "uses_parameter_search": False,
        "uses_target_run_fit": False,
        "uses_observed_probability_injection": False,
        "toy_case_count": len(TOY_CASES),
        "toy_case_manifest": [
            {
                "case_id": case["case_id"],
                "kind": case["kind"],
                "rationale": case["rationale"],
            }
            for case in TOY_CASES
        ],
        "default_run_ctx": dict(DEFAULT_RUN_CTX),
        "gate_summary": {
            "gate_A_mathematical_integrity_pass_for_all_cases": len(integrity_fail_case_ids) == 0,
            "gate_B_synthetic_bell_direction_viable": len(bell_viable_case_ids) > 0,
            "overall_synthetic_gate_pass": bool(overall_pass),
            "passed_case_ids": passed_case_ids,
            "bell_viable_case_ids": bell_viable_case_ids,
            "integrity_fail_case_ids": integrity_fail_case_ids,
            "policy_note": "Pass requires at least one fixed toy case with mathematical integrity and Bell-direction viability. No sweep/search/tuning is performed.",
        },
        "thresholds": {
            "J_model_prob_gt": float(j_threshold),
            "abs_S_model_gt": float(abs_s_threshold),
            "trace_tol": float(trace_tol),
            "hermiticity_tol": float(herm_tol),
            "min_eigenvalue_tol": float(min_eig_tol),
        },
        "case_results": case_results,
    }
    return out


def load_json(path: str | None) -> Dict[str, Any]:
    if not path:
        return {}
    return json.loads(Path(path).read_text(encoding="utf-8"))


def cli() -> None:
    ap = argparse.ArgumentParser(description="Synthetic mechanism gate for bell_dynamic_forward_model_v1 (fixed toy cases only; no search).")
    ap.add_argument("--out_json", help="Write the full synthetic-gate report JSON here.")
    ap.add_argument("--print_summary", action="store_true", help="Print a compact summary to stdout.")
    ap.add_argument("--fail_on_gate", action="store_true", help="Exit with code 1 if the overall synthetic gate fails.")
    ap.add_argument("--trace_tol", type=float, default=1e-8)
    ap.add_argument("--hermiticity_tol", type=float, default=1e-8)
    ap.add_argument("--min_eigenvalue_tol", type=float, default=-1e-8)
    ap.add_argument("--j_threshold", type=float, default=0.0)
    ap.add_argument("--abs_s_threshold", type=float, default=2.0)
    args = ap.parse_args()

    report = run_all_cases(
        trace_tol=args.trace_tol,
        herm_tol=args.hermiticity_tol,
        min_eig_tol=args.min_eigenvalue_tol,
        j_threshold=args.j_threshold,
        abs_s_threshold=args.abs_s_threshold,
    )

    if args.out_json:
        out_path = Path(args.out_json)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(canonicalize(report), indent=2), encoding="utf-8")

    if args.print_summary or not args.out_json:
        compact = {
            "test_label": report["test_label"],
            "overall_synthetic_gate_pass": report["gate_summary"]["overall_synthetic_gate_pass"],
            "gate_A_mathematical_integrity_pass_for_all_cases": report["gate_summary"]["gate_A_mathematical_integrity_pass_for_all_cases"],
            "gate_B_synthetic_bell_direction_viable": report["gate_summary"]["gate_B_synthetic_bell_direction_viable"],
            "passed_case_ids": report["gate_summary"]["passed_case_ids"],
            "bell_viable_case_ids": report["gate_summary"]["bell_viable_case_ids"],
            "case_summaries": [
                {
                    "case_id": case["case_id"],
                    "case_pass": case["pass_flags"]["case_pass"],
                    "J_model_prob": case["summary"]["J_model_prob"],
                    "S_model": case["summary"]["S_model"],
                    "locked_param_hash": case["summary"]["locked_param_hash"],
                }
                for case in report["case_results"]
            ],
        }
        print(json.dumps(compact, indent=2))

    if args.fail_on_gate and not report["gate_summary"]["overall_synthetic_gate_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    cli()
