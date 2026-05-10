from __future__ import annotations

"""
Locked current-truth synthetic gate for the Bell forward model.

This v3 gate is intentionally J-first:
- B1 = CHSH viability (secondary)
- B2 = J viability (primary)

If B2 fails, the next step is constrained:
- allowed: theory-motivated mechanism revision, or a predeclared theory-motivated toy case
- forbidden: search, tuning, fitting, or inventing a case purely to make B2 pass
"""

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict, Mapping


THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import test_bell_forward_mechanism_v1 as base_gate


forward_model = base_gate.forward_model
TEST_LABEL = "BELL_FORWARD_MECHANISM_TEST_V3"
DEFAULT_SYNTHETIC_COUNTS = base_gate.DEFAULT_SYNTHETIC_COUNTS
DEFAULT_RUN_CTX = base_gate.DEFAULT_RUN_CTX
TOY_CASES = base_gate.TOY_CASES
canonicalize = base_gate.canonicalize
build_case_params = base_gate.build_case_params
mathematical_integrity_pass = base_gate.mathematical_integrity_pass


def chsh_viability_pass(result: Mapping[str, Any], abs_s_threshold: float) -> bool:
    return abs(float(result["S_model"])) > abs_s_threshold


def j_viability_pass(result: Mapping[str, Any], j_threshold: float) -> bool:
    return float(result["J_model_prob"]) > j_threshold


def no_fit_audit_pass(case_result: Mapping[str, Any]) -> bool:
    telemetry = case_result["result"]["__telemetry__"]
    return (
        bool(telemetry.get("hash_verified", False))
        and bool(telemetry.get("no_target_run_fit", False))
        and bool(telemetry.get("no_observed_probability_injection", False))
        and not bool(case_result["uses_parameter_search"])
        and not bool(case_result["uses_parameter_tuning"])
        and not bool(case_result["uses_fitting"])
        and not bool(case_result["uses_target_run_fit"])
        and not bool(case_result["uses_observed_probability_injection"])
        and not bool(case_result["uses_case_invention_for_gate_pass"])
    )


def run_case(
    case: Mapping[str, Any],
    trace_tol: float,
    herm_tol: float,
    min_eig_tol: float,
    j_threshold: float,
    abs_s_threshold: float,
) -> Dict[str, Any]:
    params = build_case_params(case)
    result = forward_model.compute_bell_probabilities(DEFAULT_RUN_CTX, params)
    math_ok = mathematical_integrity_pass(
        result,
        trace_tol=trace_tol,
        herm_tol=herm_tol,
        min_eig_tol=min_eig_tol,
    )
    chsh_ok = chsh_viability_pass(result, abs_s_threshold=abs_s_threshold)
    j_ok = j_viability_pass(result, j_threshold=j_threshold)

    case_out = {
        "case_id": case["case_id"],
        "kind": case["kind"],
        "rationale": case["rationale"],
        "is_real_data_eval": False,
        "is_performance_claim": False,
        "uses_parameter_search": False,
        "uses_parameter_tuning": False,
        "uses_fitting": False,
        "uses_observed_probability_injection": False,
        "uses_target_run_fit": False,
        "uses_case_invention_for_gate_pass": False,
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
            "gate_B1_chsh_viable": bool(chsh_ok),
            "gate_B2_j_viable": bool(j_ok),
            "no_fit_audit": False,
            "case_pass": False,
        },
        "summary": {
            "J_model_prob": float(result["J_model_prob"]),
            "J_model_count": float(result["J_model_count"]),
            "S_model": float(result["S_model"]),
            "locked_param_hash": str(result["__telemetry__"]["locked_param_hash"]),
            "hash_verified": bool(result["__telemetry__"].get("hash_verified", False)),
            "positivity_repair_needed": bool(result["__telemetry__"]["positivity_repair_needed"]),
            "final_trace_error": float(result["__telemetry__"]["final_trace_error"]),
            "final_hermiticity_error": float(result["__telemetry__"]["final_hermiticity_error"]),
            "final_min_eigenvalue": float(result["__telemetry__"]["final_min_eigenvalue"]),
            "no_observed_probability_injection": bool(
                result["__telemetry__"].get("no_observed_probability_injection", False)
            ),
        },
        "result": result,
    }

    case_out["pass_flags"]["no_fit_audit"] = bool(no_fit_audit_pass(case_out))
    case_out["pass_flags"]["case_pass"] = bool(
        case_out["pass_flags"]["mathematical_integrity"]
        and case_out["pass_flags"]["gate_B2_j_viable"]
        and case_out["pass_flags"]["no_fit_audit"]
    )
    return case_out


def run_all_cases(
    trace_tol: float,
    herm_tol: float,
    min_eig_tol: float,
    j_threshold: float,
    abs_s_threshold: float,
) -> Dict[str, Any]:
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
    chsh_viable_case_ids = [case["case_id"] for case in case_results if case["pass_flags"]["gate_B1_chsh_viable"]]
    j_viable_case_ids = [case["case_id"] for case in case_results if case["pass_flags"]["gate_B2_j_viable"]]
    integrity_fail_case_ids = [
        case["case_id"] for case in case_results if not case["pass_flags"]["mathematical_integrity"]
    ]
    no_fit_fail_case_ids = [case["case_id"] for case in case_results if not case["pass_flags"]["no_fit_audit"]]
    null_case_ids = [case["case_id"] for case in case_results if "null" in case["case_id"]]
    null_case_fail_ids = [
        case["case_id"]
        for case in case_results
        if case["case_id"] in null_case_ids
        and (
            case["pass_flags"]["gate_B1_chsh_viable"]
            or case["pass_flags"]["gate_B2_j_viable"]
        )
    ]

    gate_a_ok = len(integrity_fail_case_ids) == 0
    gate_b1_ok = len(chsh_viable_case_ids) > 0
    gate_b2_ok = len(j_viable_case_ids) > 0
    gate_c_ok = len(no_fit_fail_case_ids) == 0
    null_contrast_ok = len(null_case_fail_ids) == 0
    overall_pass = bool(gate_a_ok and gate_b2_ok and gate_c_ok and null_contrast_ok)

    return {
        "test_label": TEST_LABEL,
        "purpose": "Synthetic mechanism gate only. Not a real-data eval, not a performance pass, not a locked-parameter claim.",
        "provider_under_test": forward_model.PROVIDER_LABEL,
        "is_real_data_eval": False,
        "is_performance_claim": False,
        "uses_parameter_search": False,
        "uses_parameter_tuning": False,
        "uses_fitting": False,
        "uses_target_run_fit": False,
        "uses_observed_probability_injection": False,
        "uses_case_invention_for_gate_pass": False,
        "current_truth_state": {
            "summary": "CHSH viability may be present while J viability is absent; overall acceptance is J-first.",
            "gate_A_mathematical_integrity_pass_for_all_cases": gate_a_ok,
            "gate_B1_chsh_viability_present": gate_b1_ok,
            "gate_B2_j_viability_present": gate_b2_ok,
            "gate_C_no_fit_audit_pass_for_all_cases": gate_c_ok,
            "toy_null_contrast_stays_subcritical": null_contrast_ok,
            "overall_synthetic_gate_pass": overall_pass,
        },
        "development_constraints": {
            "forbid_parameter_search": True,
            "forbid_parameter_tuning": True,
            "forbid_fitting": True,
            "forbid_target_run_fit": True,
            "forbid_observed_probability_injection": True,
            "forbid_case_invention_purely_to_make_B2_pass": True,
            "allow_only_theory_motivated_next_steps": True,
            "allowed_next_steps": [
                "theory_motivated_j_positive_toy_mechanism",
                "bell_dynamic_forward_model_v1_model_revision",
            ],
        },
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
            "gate_A_mathematical_integrity_pass_for_all_cases": gate_a_ok,
            "gate_B1_chsh_viability_present": gate_b1_ok,
            "gate_B2_j_viability_present": gate_b2_ok,
            "gate_C_no_fit_audit_pass_for_all_cases": gate_c_ok,
            "toy_null_contrast_stays_subcritical": null_contrast_ok,
            "overall_synthetic_gate_pass": overall_pass,
            "passed_case_ids": passed_case_ids,
            "chsh_viable_case_ids": chsh_viable_case_ids,
            "j_viable_case_ids": j_viable_case_ids,
            "integrity_fail_case_ids": integrity_fail_case_ids,
            "no_fit_fail_case_ids": no_fit_fail_case_ids,
            "null_case_fail_ids": null_case_fail_ids,
            "policy_note": "Gate B is split: B1 is secondary CHSH viability, B2 is primary J viability. Overall synthetic acceptance requires A, B2, C, and a subcritical null contrast. No search, no tuning, no fitting, and no case invention purely to make B2 pass.",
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


def cli() -> None:
    ap = argparse.ArgumentParser(
        description="Synthetic mechanism gate v3 for bell_dynamic_forward_model_v1 (J-first acceptance; fixed toy cases only; no search)."
    )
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
            "gate_B1_chsh_viability_present": report["gate_summary"]["gate_B1_chsh_viability_present"],
            "gate_B2_j_viability_present": report["gate_summary"]["gate_B2_j_viability_present"],
            "gate_C_no_fit_audit_pass_for_all_cases": report["gate_summary"]["gate_C_no_fit_audit_pass_for_all_cases"],
            "toy_null_contrast_stays_subcritical": report["gate_summary"]["toy_null_contrast_stays_subcritical"],
            "passed_case_ids": report["gate_summary"]["passed_case_ids"],
            "chsh_viable_case_ids": report["gate_summary"]["chsh_viable_case_ids"],
            "j_viable_case_ids": report["gate_summary"]["j_viable_case_ids"],
            "development_constraints": report["development_constraints"],
            "case_summaries": [
                {
                    "case_id": case["case_id"],
                    "case_pass": case["pass_flags"]["case_pass"],
                    "gate_B1_chsh_viable": case["pass_flags"]["gate_B1_chsh_viable"],
                    "gate_B2_j_viable": case["pass_flags"]["gate_B2_j_viable"],
                    "no_fit_audit": case["pass_flags"]["no_fit_audit"],
                    "uses_parameter_tuning": case["uses_parameter_tuning"],
                    "uses_fitting": case["uses_fitting"],
                    "uses_case_invention_for_gate_pass": case["uses_case_invention_for_gate_pass"],
                    "J_model_prob": case["summary"]["J_model_prob"],
                    "S_model": case["summary"]["S_model"],
                    "locked_param_hash": case["summary"]["locked_param_hash"],
                    "hash_verified": case["summary"]["hash_verified"],
                }
                for case in report["case_results"]
            ],
        }
        print(json.dumps(compact, indent=2))

    if args.fail_on_gate and not report["gate_summary"]["overall_synthetic_gate_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    cli()
