from __future__ import annotations

import json
import hashlib
from pathlib import Path
from typing import Any

from weak_route_free_active_theorem_path_v1 import (
    ACTIVE_THEOREM_MODULES,
    assert_active_theorem_path_clean,
)


ROOT = Path.cwd()
OUT_DIR = ROOT / "out" / "weak_batch17_eval_20260401"

ACTIVE_ENTRYPOINT = "weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime"
ACTIVE_SUBSTRATE_FRAGMENT = "sin(2 theta)"

REQUIRED_DOCS = (
    "CLOSURE_ONLY_PROTOCOL.md",
    "WEAK_ROUTE_FREE_ACTIVE_THEOREM_PATH_2026-05-08.md",
    "WEAK_ROUTE_FREE_ACTIVE_THEOREM_STATEMENT_2026-05-08.md",
    "WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_ACCEPTANCE_2026-05-08.md",
    "WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_DYNAMICS_2026-05-08.md",
    "WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_VARIATIONAL_DERIVATION_2026-05-08.md",
    "WEAK_ROUTE_FREE_CONTINUOUS_NONAUTONOMOUS_GKSL_THEOREM_2026-05-08.md",
    "WEAK_ROUTE_FREE_FROZEN_STEP_ERROR_BOUND_2026-05-08.md",
    "WEAK_ROUTE_FREE_LEGACY_QUARANTINE_BOUNDARY_2026-05-08.md",
    "WEAK_ROUTE_FREE_PAPER_FINAL_INSERT_2026-05-08.md",
    "WEAK_ROUTE_FREE_PHYSICAL_UNIT_HANDOFF_AUDIT_2026-05-08.md",
    "WEAK_ROUTE_FREE_PHYSICAL_FEATURE_PULLBACK_FIX_2026-05-08.md",
    "WEAK_ROUTE_FREE_RUNTIME_CORRELATION_SEPARATION_2026-05-08.md",
    "WEAK_ROUTE_FREE_STABLE_LIOUVILLIAN_STEP_2026-05-09.md",
    "WEAK_ROUTE_FREE_NUMERICAL_RUNTIME_STATUS_2026-05-09.md",
)

REQUIRED_JSON = {
    "active_path": OUT_DIR / "route_free_active_theorem_path_probe.json",
    "intrinsic_dynamics": OUT_DIR / "route_free_intrinsic_substrate_dynamics_probe.json",
    "variational": OUT_DIR / "route_free_intrinsic_substrate_variational_probe.json",
    "frozen_bound": OUT_DIR / "route_free_frozen_step_bound_probe.json",
    "frozen_refinement": OUT_DIR / "route_free_frozen_step_refinement_probe.json",
}

PRODUCER_SCRIPTS = {
    "active_path": ROOT / "tmp_route_free_active_theorem_path_probe.py",
    "intrinsic_dynamics": ROOT / "tmp_route_free_intrinsic_substrate_dynamics_probe.py",
    "variational": ROOT / "tmp_route_free_intrinsic_substrate_variational_probe.py",
    "frozen_bound": ROOT / "tmp_route_free_frozen_step_bound_probe.py",
    "frozen_refinement": ROOT / "tmp_route_free_frozen_step_refinement_probe.py",
}

ARTIFACT_SOURCE_GROUPS = {
    "active_path": tuple(ROOT / name for name in ACTIVE_THEOREM_MODULES) + (PRODUCER_SCRIPTS["active_path"],),
    "intrinsic_dynamics": tuple(ROOT / name for name in ACTIVE_THEOREM_MODULES)
    + (PRODUCER_SCRIPTS["intrinsic_dynamics"],),
    "variational": (
        ROOT / "weak_route_free_intrinsic_substrate_variational_v1.py",
        ROOT / "weak_route_free_intrinsic_substrate_dynamics_v1.py",
        PRODUCER_SCRIPTS["variational"],
    ),
    "frozen_bound": tuple(ROOT / name for name in ACTIVE_THEOREM_MODULES) + (PRODUCER_SCRIPTS["frozen_bound"],),
    "frozen_refinement": tuple(ROOT / name for name in ACTIVE_THEOREM_MODULES)
    + (PRODUCER_SCRIPTS["frozen_refinement"],),
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_record(path: Path) -> dict[str, Any]:
    return {
        "path": str(path.relative_to(ROOT)),
        "exists": path.exists(),
        "mtime_ns": None if not path.exists() else int(path.stat().st_mtime_ns),
        "sha256": None if not path.exists() else sha256_file(path),
    }


def freshness_record(artifact_name: str, artifact_path: Path, source_paths: tuple[Path, ...]) -> dict[str, Any]:
    existing_sources = tuple(path for path in source_paths if path.exists())
    missing_sources = tuple(path for path in source_paths if not path.exists())
    artifact_exists = artifact_path.exists()
    artifact_mtime = int(artifact_path.stat().st_mtime_ns) if artifact_exists else None
    newest_source_mtime = max((int(path.stat().st_mtime_ns) for path in existing_sources), default=None)
    is_fresh = (
        artifact_exists
        and not missing_sources
        and newest_source_mtime is not None
        and artifact_mtime is not None
        and artifact_mtime >= newest_source_mtime
    )
    return {
        "artifact": artifact_name,
        "artifact_path": str(artifact_path.relative_to(ROOT)),
        "artifact_exists": artifact_exists,
        "artifact_mtime_ns": artifact_mtime,
        "newest_source_mtime_ns": newest_source_mtime,
        "is_fresh": bool(is_fresh),
        "missing_sources": [str(path.relative_to(ROOT)) for path in missing_sources],
        "source_count": len(source_paths),
    }


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def check_active_path(data: dict[str, Any]) -> list[str]:
    failures: list[str] = []
    if data.get("canonical_entrypoint") != ACTIVE_ENTRYPOINT:
        failures.append("active path canonical entrypoint mismatch")
    if ACTIVE_SUBSTRATE_FRAGMENT not in str(data.get("canonical_substrate_law", "")):
        failures.append("active path canonical substrate law missing intrinsic fragment")
    if int(data.get("source_audit", {}).get("finding_count", -1)) != 0:
        failures.append("active source audit has findings")
    for key in ("appearance", "disappearance"):
        summary = data.get(key, {})
        if float(summary.get("max_reduced_trace_error", 1.0)) > 1.0e-10:
            failures.append(f"{key} reduced trace error exceeds numerical tolerance")
        if float(summary.get("max_joint_trace_error", 1.0)) > 1.0e-10:
            failures.append(f"{key} joint trace error exceeds numerical tolerance")
        if float(summary.get("min_reduced_density_eig", -1.0)) < -1.0e-10:
            failures.append(f"{key} reduced density has negative eigenvalue beyond numerical tolerance")
        if float(summary.get("min_joint_density_eig", -1.0)) < -1.0e-10:
            failures.append(f"{key} joint density has negative eigenvalue beyond numerical tolerance")
    return failures


def check_intrinsic_dynamics(data: dict[str, Any]) -> list[str]:
    failures: list[str] = []
    if int(data.get("source_audit", {}).get("finding_count", -1)) != 0:
        failures.append("intrinsic dynamics source audit has findings")
    grid = data.get("intrinsic_admissibility_grid", {})
    if not bool(grid.get("all_points_admissible", False)):
        failures.append("intrinsic grid is not fully admissible")
    if not bool(grid.get("all_points_energy_contracting", False)):
        failures.append("intrinsic grid is not fully energy contracting")
    for key in ("appearance_passivity_path", "disappearance_passivity_path"):
        if not bool(data.get(key, {}).get("all_points_passive", False)):
            failures.append(f"{key} is not passive")
    return failures


def check_variational(data: dict[str, Any]) -> list[str]:
    failures: list[str] = []
    grid = data.get("variational_grid", {})
    if not bool(grid.get("all_potential_derivatives_nonpositive", False)):
        failures.append("variational potential derivative is not nonpositive")
    if float(grid.get("max_rhs_residual", 1.0)) > 1.0e-12:
        failures.append("variational RHS residual exceeds numerical tolerance")
    if float(grid.get("max_potential_identity_residual", 1.0)) > 1.0e-12:
        failures.append("variational potential identity residual exceeds numerical tolerance")
    return failures


def check_frozen_bound(data: dict[str, Any]) -> list[str]:
    failures: list[str] = []
    if data.get("canonical_entrypoint") != ACTIVE_ENTRYPOINT:
        failures.append("frozen bound canonical entrypoint mismatch")
    for key in ("appearance", "disappearance"):
        channel = data.get(key, {})
        if float(channel.get("M_estimate", 0.0)) <= 0.0:
            failures.append(f"{key} M estimate is not positive")
        if float(channel.get("K_estimate", 0.0)) < 0.0:
            failures.append(f"{key} K estimate is negative")
        if str(channel.get("global_error_bound", {}).get("status", "")) != "finite":
            failures.append(f"{key} conservative global error bound is not finite")
    return failures


def check_refinement(data: dict[str, Any]) -> list[str]:
    failures: list[str] = []
    if data.get("canonical_entrypoint") != ACTIVE_ENTRYPOINT:
        failures.append("refinement canonical entrypoint mismatch")
    for key in ("appearance", "disappearance"):
        channel = data.get(key, {})
        pair_errors = channel.get("pair_errors", [])
        if len(pair_errors) < 2:
            failures.append(f"{key} refinement has insufficient nested-grid pairs")
            continue
        first = float(pair_errors[0].get("max_reduced_rho_fro_error", 0.0))
        second = float(pair_errors[1].get("max_reduced_rho_fro_error", first))
        if not (0.0 < second < first):
            failures.append(f"{key} reduced density error is not decreasing under grid halving")
        orders = channel.get("empirical_orders", [])
        if not orders or float(orders[0].get("max_error_order_base2", 0.0)) <= 0.0:
            failures.append(f"{key} empirical refinement order is not positive")
    return failures


def main() -> None:
    required_doc_status = {name: (ROOT / name).exists() for name in REQUIRED_DOCS}
    required_json_status = {name: path.exists() for name, path in REQUIRED_JSON.items()}
    required_probe_status = {name: path.exists() for name, path in PRODUCER_SCRIPTS.items()}
    failures: list[str] = []
    failures.extend([f"missing doc: {name}" for name, exists in required_doc_status.items() if not exists])
    failures.extend([f"missing json: {name}" for name, exists in required_json_status.items() if not exists])
    failures.extend([f"missing producer script: {name}" for name, exists in required_probe_status.items() if not exists])

    source_audit = assert_active_theorem_path_clean(ROOT)
    if int(source_audit.get("finding_count", -1)) != 0:
        failures.append("live active theorem source audit has findings")

    source_records = {
        path.name: file_record(path)
        for path in tuple(ROOT / name for name in ACTIVE_THEOREM_MODULES)
    }
    producer_records = {name: file_record(path) for name, path in PRODUCER_SCRIPTS.items()}
    artifact_records = {name: file_record(path) for name, path in REQUIRED_JSON.items()}
    freshness_records = {
        name: freshness_record(name, REQUIRED_JSON[name], ARTIFACT_SOURCE_GROUPS[name])
        for name in REQUIRED_JSON
    }
    for name, record in freshness_records.items():
        if not bool(record["is_fresh"]):
            failures.append(f"stale or missing artifact: {name}")

    loaded = {name: read_json(path) for name, path in REQUIRED_JSON.items() if path.exists()}
    if "active_path" in loaded:
        failures.extend(check_active_path(loaded["active_path"]))
    if "intrinsic_dynamics" in loaded:
        failures.extend(check_intrinsic_dynamics(loaded["intrinsic_dynamics"]))
    if "variational" in loaded:
        failures.extend(check_variational(loaded["variational"]))
    if "frozen_bound" in loaded:
        failures.extend(check_frozen_bound(loaded["frozen_bound"]))
    if "frozen_refinement" in loaded:
        failures.extend(check_refinement(loaded["frozen_refinement"]))

    out = {
        "current_label": "route-free active weak theorem candidate with accepted intrinsic substrate law",
        "full_physics_closure": False,
        "benchmark_result": None,
        "benchmark_ran": False,
        "canonical_entrypoint": ACTIVE_ENTRYPOINT,
        "source_audit": source_audit,
        "required_doc_status": required_doc_status,
        "required_json_status": required_json_status,
        "required_probe_status": required_probe_status,
        "source_hashes": source_records,
        "producer_hashes": producer_records,
        "artifact_hashes": artifact_records,
        "artifact_freshness": freshness_records,
        "gate_pass": len(failures) == 0,
        "failure_count": len(failures),
        "failures": failures,
        "checked_objects": {
            "active_path": "canonical entrypoint, source audit, trace, positivity",
            "intrinsic_dynamics": "admissibility, energy contraction, passivity",
            "variational": "gradient-flow identity and nonpositive potential derivative",
            "frozen_bound": "finite sample M/K/h and conservative global bound",
            "frozen_refinement": "nested-grid self-convergence",
            "legacy_quarantine": "documented boundary; no legacy imports in active source graph",
        },
    }
    out_path = OUT_DIR / "route_free_closure_gate_probe.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
