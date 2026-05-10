from __future__ import annotations

"""
bell_dynamic_forward_model_v2.py
================================

Main Bell forward engine for the entanglement v2 stack.

Locked pipeline
---------------
1. source build
2. Hamiltonian build
3. dissipator build
4. density matrix evolution
5. measurement map
6. gate / coarse-grain
7. compute J_model, S_model

Inputs
------
- locked universal constants
- locked Bell bridge constants
- external experiment interface inputs
- extracted instance observables

Outputs
-------
- summary dict
- state audit
- telemetry

Honest status
-------------
This file is an implementation-ready forward-engine scaffold, not a validated
first-principles Bell closure. It deliberately keeps separation checks visible.
The gate layer is now expected to return normalized gated probabilities with
explicit reclassification. The audit reports that status directly instead of
assuming it.
"""

from dataclasses import dataclass
from typing import Any, Mapping, Sequence

import numpy as np
from numpy.typing import NDArray

from substrate_fields_v2 import SubstrateParams, SubstrateState
from substrate_observables_v2 import (
    BellInstanceObservables,
    extract_bell_instance_observables,
)
from bell_source_builder_v2 import BellBridgeParams
from bell_hamiltonian_builder_v2 import (
    BellHamiltonianParams,
    HamiltonianBuildResult,
    build_total_hamiltonian,
)
from bell_dissipator_builder_v2 import (
    DissipatorBuildResult,
    LindbladChannel,
    build_dissipator_channels,
    apply_dissipator,
)
from bell_measurement_builder_v2 import (
    MeasurementInterfaceParams,
    JointMeasurementResult,
    build_measurement_result,
)
from bell_gate_builder_v2 import (
    BellObservableSummary,
    BellSettingLayout,
    GateInterfaceParams,
    GatedSettingResult,
    build_bell_observable_summary,
    build_gated_setting_result,
)

ComplexArray = NDArray[np.complex128]


@dataclass(frozen=True)
class EvolutionConfig:
    """Time-evolution configuration for the Bell forward engine.

    Parameters
    ----------
    t_final:
        Final evolution time. If None, inferred from observables.
    num_steps:
        Number of integration steps.
    method:
        "rk4" or "euler".
    renormalize_trace_each_step:
        If True, divide by Tr(rho) after each step when trace stays nonzero.
    enforce_hermiticity_each_step:
        If True, symmetrize rho after each step.
    eps:
        Positive numerical regularizer.
    """

    t_final: float | None = None
    num_steps: int = 128
    method: str = "rk4"
    renormalize_trace_each_step: bool = True
    enforce_hermiticity_each_step: bool = True
    eps: float = 1.0e-12

    def __post_init__(self) -> None:
        if self.t_final is not None:
            if not np.isfinite(self.t_final):
                raise ValueError(f"t_final must be finite when provided, got {self.t_final!r}.")
            if self.t_final < 0.0:
                raise ValueError(f"t_final must be >= 0, got {self.t_final!r}.")
        if not isinstance(self.num_steps, int) or self.num_steps <= 0:
            raise ValueError(f"num_steps must be a positive integer, got {self.num_steps!r}.")
        if self.method not in {"rk4", "euler"}:
            raise ValueError(f"method must be 'rk4' or 'euler', got {self.method!r}.")
        if not np.isfinite(self.eps) or self.eps <= 0.0:
            raise ValueError(f"eps must be positive and finite, got {self.eps!r}.")

    def to_dict(self) -> dict[str, Any]:
        return {
            "t_final": None if self.t_final is None else float(self.t_final),
            "num_steps": int(self.num_steps),
            "method": self.method,
            "renormalize_trace_each_step": bool(self.renormalize_trace_each_step),
            "enforce_hermiticity_each_step": bool(self.enforce_hermiticity_each_step),
            "eps": float(self.eps),
        }


@dataclass(frozen=True)
class BellForwardInputs:
    """Top-level Bell forward model inputs.

    Mode P
    ------
    - provide `instance_observables`
    - do not provide substrate source injection here

    Mode F
    ------
    - provide external substrate snapshots
    - this file extracts observables from those snapshots
    - PDE evolution itself still belongs to substrate_solver_v2.py

    Notes
    -----
    This file does not parse raw real-data Bell counts and does not tune
    parameters to a target run.
    """

    mode: str
    substrate_params: SubstrateParams
    bridge_params: BellBridgeParams
    hamiltonian_params: BellHamiltonianParams
    measurement_params: MeasurementInterfaceParams
    gate_params: GateInterfaceParams
    layout: BellSettingLayout

    instance_observables: BellInstanceObservables | None = None
    snapshots: Sequence[SubstrateState] | None = None

    spacing: float | Sequence[float] = 1.0
    times: Sequence[float] | None = None
    local_radius_cells: float = 1.5
    path_step_size: float | None = None
    path_max_steps: int = 256
    path_min_flux_norm: float = 1.0e-12
    path_max_length: float | None = None

    def __post_init__(self) -> None:
        if self.mode not in {"P", "F"}:
            raise ValueError(f"mode must be 'P' or 'F', got {self.mode!r}.")

        if self.mode == "P":
            if self.instance_observables is None:
                raise ValueError("Mode P requires instance_observables.")
            if self.snapshots is not None:
                raise ValueError("Mode P must not use snapshots as its primary input.")
        else:
            if self.snapshots is None:
                raise ValueError("Mode F requires external substrate snapshots.")
            if not isinstance(self.path_max_steps, int) or self.path_max_steps <= 0:
                raise ValueError(f"path_max_steps must be a positive integer, got {self.path_max_steps!r}.")
            if not np.isfinite(self.path_min_flux_norm) or self.path_min_flux_norm < 0.0:
                raise ValueError(
                    f"path_min_flux_norm must be finite and >= 0, got {self.path_min_flux_norm!r}."
                )
            if not np.isfinite(self.local_radius_cells) or self.local_radius_cells <= 0.0:
                raise ValueError(
                    f"local_radius_cells must be positive and finite, got {self.local_radius_cells!r}."
                )
            if self.path_max_length is not None:
                if not np.isfinite(self.path_max_length) or self.path_max_length <= 0.0:
                    raise ValueError(
                        f"path_max_length must be positive and finite when provided, got {self.path_max_length!r}."
                    )

    def to_dict(self) -> dict[str, Any]:
        return {
            "mode": self.mode,
            "substrate_params": self.substrate_params.to_dict(),
            "bridge_params": self.bridge_params.to_dict(),
            "hamiltonian_params": self.hamiltonian_params.to_dict(),
            "measurement_params": self.measurement_params.to_dict(),
            "gate_params": self.gate_params.to_dict(),
            "layout": self.layout.to_dict(),
            "spacing": self.spacing if isinstance(self.spacing, (int, float)) else list(self.spacing),
            "local_radius_cells": float(self.local_radius_cells),
            "path_step_size": None if self.path_step_size is None else float(self.path_step_size),
            "path_max_steps": int(self.path_max_steps),
            "path_min_flux_norm": float(self.path_min_flux_norm),
            "path_max_length": None if self.path_max_length is None else float(self.path_max_length),
        }


@dataclass(slots=True)
class BellForwardArtifacts:
    """Return object holding the three required artifact payloads."""

    summary: dict[str, Any]
    state_audit: dict[str, Any]
    telemetry: dict[str, Any]

    def to_dict(self) -> dict[str, Any]:
        return {
            "summary": self.summary,
            "state_audit": self.state_audit,
            "telemetry": self.telemetry,
        }


def resolve_instance_observables(
    inputs: BellForwardInputs,
) -> BellInstanceObservables:
    """Resolve Bell instance observables according to the selected legal mode."""
    if inputs.mode == "P":
        assert inputs.instance_observables is not None
        return inputs.instance_observables

    assert inputs.snapshots is not None
    return extract_bell_instance_observables(
        snapshots=inputs.snapshots,
        params=inputs.substrate_params,
        spacing=inputs.spacing,
        times=inputs.times,
        local_radius_cells=inputs.local_radius_cells,
        step_size=inputs.path_step_size,
        max_steps=inputs.path_max_steps,
        min_flux_norm=inputs.path_min_flux_norm,
        max_length=inputs.path_max_length,
    )


def infer_t_final(
    obs: BellInstanceObservables,
    cfg: EvolutionConfig,
) -> float:
    """Infer the final propagation time if not explicitly provided."""
    if cfg.t_final is not None:
        return float(cfg.t_final)

    candidates = [
        float(obs.source.tau_s),
        float(obs.path_A.tau),
        float(obs.path_B.tau),
    ]
    finite_nonneg = [x for x in candidates if np.isfinite(x) and x >= 0.0]
    if not finite_nonneg:
        return 1.0

    inferred = max(finite_nonneg)
    return float(max(inferred, 1.0))


def gksl_rhs(
    rho: ComplexArray,
    H: ComplexArray,
    channels: Sequence[LindbladChannel],
) -> ComplexArray:
    """Return d rho / dt = -i[H, rho] + D[rho]."""
    comm = H @ rho - rho @ H
    return (-1j * comm) + apply_dissipator(rho, channels)


def advance_density_matrix(
    rho: ComplexArray,
    H: ComplexArray,
    channels: Sequence[LindbladChannel],
    dt: float,
    method: str,
) -> ComplexArray:
    """Advance rho by one step using the selected method."""
    if method == "euler":
        return rho + dt * gksl_rhs(rho, H, channels)

    if method == "rk4":
        k1 = gksl_rhs(rho, H, channels)
        k2 = gksl_rhs(rho + 0.5 * dt * k1, H, channels)
        k3 = gksl_rhs(rho + 0.5 * dt * k2, H, channels)
        k4 = gksl_rhs(rho + dt * k3, H, channels)
        return rho + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    raise ValueError(f"Unsupported evolution method {method!r}.")


def stabilize_density_matrix(
    rho: ComplexArray,
    cfg: EvolutionConfig,
) -> ComplexArray:
    """Apply explicit numerical stabilization without hidden PSD projection."""
    out = np.array(rho, dtype=np.complex128, copy=True)

    if cfg.enforce_hermiticity_each_step:
        out = 0.5 * (out + out.conj().T)

    if cfg.renormalize_trace_each_step:
        tr = np.trace(out)
        tr_real = float(np.real_if_close(tr).real)
        if abs(tr_real) > cfg.eps:
            out = out / tr_real

    return out


def density_matrix_stats(
    rho: ComplexArray,
) -> dict[str, float]:
    """Return audit-friendly matrix statistics."""
    herm = 0.5 * (rho + rho.conj().T)
    eigvals = np.linalg.eigvalsh(herm)
    trace_val = float(np.trace(rho).real)
    purity = float(np.real(np.trace(rho @ rho)))
    herm_err = float(np.max(np.abs(rho - rho.conj().T)))
    return {
        "trace": trace_val,
        "min_eigenvalue": float(np.min(eigvals).real),
        "max_eigenvalue": float(np.max(eigvals).real),
        "purity": purity,
        "hermiticity_error": herm_err,
    }


def evolve_density_matrix(
    rho0: ComplexArray,
    H: ComplexArray,
    channels: Sequence[LindbladChannel],
    cfg: EvolutionConfig,
    t_final: float,
) -> tuple[ComplexArray, dict[str, Any]]:
    """Evolve rho from t=0 to t=t_final and return final state + telemetry."""
    if rho0.shape != (9, 9):
        raise ValueError(f"rho0 must have shape (9, 9), got {rho0.shape}.")
    if H.shape != (9, 9):
        raise ValueError(f"H must have shape (9, 9), got {H.shape}.")
    if not np.isfinite(t_final) or t_final < 0.0:
        raise ValueError(f"t_final must be finite and >= 0, got {t_final!r}.")

    rho = np.array(rho0, dtype=np.complex128, copy=True)
    dt = float(t_final / cfg.num_steps) if cfg.num_steps > 0 else 0.0
    time_grid = np.linspace(0.0, float(t_final), cfg.num_steps + 1, dtype=np.float64)

    trace_series: list[float] = []
    min_eig_series: list[float] = []
    purity_series: list[float] = []
    herm_err_series: list[float] = []

    def record_stats(current: ComplexArray) -> None:
        stats = density_matrix_stats(current)
        trace_series.append(float(stats["trace"]))
        min_eig_series.append(float(stats["min_eigenvalue"]))
        purity_series.append(float(stats["purity"]))
        herm_err_series.append(float(stats["hermiticity_error"]))

    record_stats(rho)

    for _ in range(cfg.num_steps):
        rho = advance_density_matrix(rho, H, channels, dt=dt, method=cfg.method)
        rho = stabilize_density_matrix(rho, cfg=cfg)
        record_stats(rho)

    telemetry = {
        "t_final": float(t_final),
        "dt": float(dt),
        "num_steps": int(cfg.num_steps),
        "method": cfg.method,
        "time_grid": time_grid.tolist(),
        "trace_series": trace_series,
        "min_eigenvalue_series": min_eig_series,
        "purity_series": purity_series,
        "hermiticity_error_series": herm_err_series,
    }
    return rho, telemetry


def _layout_setting_pairs(
    layout: BellSettingLayout,
) -> dict[str, tuple[Any, Any]]:
    return {
        "ab": layout.ab,
        "ab_prime": layout.ab_prime,
        "a_prime_b": layout.a_prime_b,
        "a_prime_b_prime": layout.a_prime_b_prime,
    }


def _gate_normalization_status(
    gated_results: Mapping[str, GatedSettingResult],
    tol: float = 1.0e-10,
) -> tuple[bool, dict[str, float]]:
    sums: dict[str, float] = {}
    okay = True
    for name, result in gated_results.items():
        s = float(sum(result.gated_probabilities.values()))
        sums[name] = s
        if abs(s - 1.0) > tol:
            okay = False
    return okay, sums


def _gate_reclassification_status(
    gated_results: Mapping[str, GatedSettingResult],
) -> tuple[bool, dict[str, bool]]:
    flags: dict[str, bool] = {}
    okay = True
    for name, result in gated_results.items():
        flag = bool(result.diagnostics.gate_reclassification_complete)
        flags[name] = flag
        if not flag:
            okay = False
    return okay, flags


def _raw_normalization_status(
    measurement_results: Mapping[str, JointMeasurementResult],
    tol: float = 1.0e-10,
) -> tuple[bool, dict[str, float]]:
    sums: dict[str, float] = {}
    okay = True
    for name, result in measurement_results.items():
        s = float(sum(result.probabilities.values()))
        sums[name] = s
        if abs(s - 1.0) > tol:
            okay = False
    return okay, sums


def build_summary_payload(
    inputs: BellForwardInputs,
    evolution_cfg: EvolutionConfig,
    obs: BellInstanceObservables,
    ham_build: HamiltonianBuildResult,
    diss_build: DissipatorBuildResult,
    measurement_results: Mapping[str, JointMeasurementResult],
    gated_results: Mapping[str, GatedSettingResult],
    bell_summary: BellObservableSummary,
) -> dict[str, Any]:
    """Build the required summary dict."""
    per_setting: dict[str, Any] = {}
    for name, gated in gated_results.items():
        raw = measurement_results[name]
        per_setting[name] = {
            "setting_A": raw.setting_A,
            "setting_B": raw.setting_B,
            "q_ab": float(gated.q_ab),
            "delta_t": float(gated.delta_t),
            "raw_Eab": float(raw.diagnostics.raw_Eab),
            "gated_Eab": float(gated.diagnostics.gated_Eab),
            "gated_probability_sum": float(sum(gated.gated_probabilities.values())),
            "reclassification": gated.reclassification.to_dict(),
            "raw_probabilities": {k: float(v) for k, v in raw.probabilities.items()},
            "gated_probabilities": {k: float(v) for k, v in gated.gated_probabilities.items()},
        }

    return {
        "mode": inputs.mode,
        "J_model": float(bell_summary.J_model),
        "S_model": float(bell_summary.S_model),
        "E_ab": float(bell_summary.E_ab),
        "E_ab_prime": float(bell_summary.E_ab_prime),
        "E_a_prime_b": float(bell_summary.E_a_prime_b),
        "E_a_prime_b_prime": float(bell_summary.E_a_prime_b_prime),
        "layout": inputs.layout.to_dict(),
        "source_observables": obs.source.to_dict(),
        "path_A": obs.path_A.to_dict(),
        "path_B": obs.path_B.to_dict(),
        "universal_constants": inputs.substrate_params.to_dict(),
        "bell_bridge_constants": inputs.bridge_params.to_dict(),
        "hamiltonian_constants": inputs.hamiltonian_params.to_dict(),
        "evolution": evolution_cfg.to_dict(),
        "source_coefficients": ham_build.source_build.coeffs.to_dict(),
        "source_diagnostics": ham_build.source_build.diagnostics.to_dict(),
        "hamiltonian_diagnostics": ham_build.diagnostics.to_dict(),
        "dissipator_rates": diss_build.rates.to_dict(),
        "per_setting": per_setting,
    }


def build_state_audit_payload(
    inputs: BellForwardInputs,
    evolution_cfg: EvolutionConfig,
    rho0: ComplexArray,
    rho_final: ComplexArray,
    ham_build: HamiltonianBuildResult,
    diss_build: DissipatorBuildResult,
    measurement_results: Mapping[str, JointMeasurementResult],
    gated_results: Mapping[str, GatedSettingResult],
    bell_summary: BellObservableSummary,
) -> dict[str, Any]:
    """Build the required state-audit dict."""
    raw_norm_ok, raw_sums = _raw_normalization_status(measurement_results)
    gate_norm_ok, gate_sums = _gate_normalization_status(gated_results)
    gate_reclass_ok, gate_reclass_flags = _gate_reclassification_status(gated_results)

    separation_checks = {
        "mode_entry_validated": True,
        "detector_inefficiency_absent_from_dissipator": bool(
            diss_build.diagnostics.no_detector_channel_confirmed
        ),
        "analyzer_settings_absent_from_propagation": True,
        "gate_reclassification_complete": bool(gate_reclass_ok),
        "gated_probabilities_normalized": bool(gate_norm_ok),
        "same_event_model_used_for_J_and_S": True,
    }

    measurement_diag = {name: result.diagnostics.to_dict() for name, result in measurement_results.items()}
    gate_diag = {name: result.diagnostics.to_dict() for name, result in gated_results.items()}

    return {
        "mode": inputs.mode,
        "entry_contract": inputs.to_dict(),
        "evolution": evolution_cfg.to_dict(),
        "rho0_stats": density_matrix_stats(rho0),
        "rho_final_stats": density_matrix_stats(rho_final),
        "hamiltonian_diagnostics": ham_build.diagnostics.to_dict(),
        "dissipator_diagnostics": diss_build.diagnostics.to_dict(),
        "measurement_diagnostics": measurement_diag,
        "gate_diagnostics": gate_diag,
        "measurement_raw_normalization_ok": bool(raw_norm_ok),
        "measurement_raw_probability_sums": raw_sums,
        "gate_reclassification_ok": bool(gate_reclass_ok),
        "gate_reclassification_flags": gate_reclass_flags,
        "gated_probability_normalization_ok": bool(gate_norm_ok),
        "gated_probability_sums": gate_sums,
        "separation_checks": separation_checks,
        "limits_visible": {
            "gate_builder_minimal_only": not (gate_reclass_ok and gate_norm_ok),
            "gate_builder_note": (
                "If either gate_reclassification_ok=False or "
                "gated_probability_normalization_ok=False, the gate layer is not yet "
                "closing the full normalized reclassification contract."
            ),
        },
        "bell_observable_summary": bell_summary.to_dict(),
    }


def build_telemetry_payload(
    evolution_telemetry: Mapping[str, Any],
    ham_build: HamiltonianBuildResult,
    diss_build: DissipatorBuildResult,
    measurement_results: Mapping[str, JointMeasurementResult],
    gated_results: Mapping[str, GatedSettingResult],
) -> dict[str, Any]:
    """Build the required telemetry dict."""
    return {
        "evolution": dict(evolution_telemetry),
        "hamiltonian_component_fro_norms": {
            "H_src": float(np.linalg.norm(ham_build.H_src)),
            "H_prop": float(np.linalg.norm(ham_build.H_prop)),
            "H_lock": float(np.linalg.norm(ham_build.H_lock)),
            "H_shear": float(np.linalg.norm(ham_build.H_shear)),
            "H_total": float(np.linalg.norm(ham_build.H_total)),
        },
        "dissipator_component_rates": diss_build.rates.to_dict(),
        "per_setting_measurement": {
            name: {
                "setting_A": result.setting_A,
                "setting_B": result.setting_B,
                "raw_double_click_mass": float(result.diagnostics.raw_double_click_mass),
                "raw_Eab": float(result.diagnostics.raw_Eab),
            }
            for name, result in measurement_results.items()
        },
        "per_setting_gate": {
            name: {
                "q_ab": float(result.q_ab),
                "delta_t": float(result.delta_t),
                "gated_Eab": float(result.diagnostics.gated_Eab),
                "gated_probability_sum": float(sum(result.gated_probabilities.values())),
                "normalization_error": float(result.diagnostics.normalization_error),
                "reclassification": result.reclassification.to_dict(),
                "gate_reclassification_complete": bool(result.diagnostics.gate_reclassification_complete),
            }
            for name, result in gated_results.items()
        },
    }


def run_bell_forward_model_v2(
    inputs: BellForwardInputs,
    evolution_cfg: EvolutionConfig | None = None,
) -> BellForwardArtifacts:
    """Run the full Bell forward pipeline and return the three required artifacts."""
    cfg = evolution_cfg if evolution_cfg is not None else EvolutionConfig()

    obs = resolve_instance_observables(inputs)

    ham_build = build_total_hamiltonian(
        obs=obs,
        bridge=inputs.bridge_params,
        ham_params=inputs.hamiltonian_params,
        validate=True,
    )

    diss_build = build_dissipator_channels(
        obs=obs,
        uparams=inputs.substrate_params,
        bridge=inputs.bridge_params,
        path_scalars=ham_build.path_scalars,
    )

    t_final = infer_t_final(obs, cfg=cfg)

    rho_final, evolution_telemetry = evolve_density_matrix(
        rho0=ham_build.source_build.rho0,
        H=ham_build.H_total,
        channels=diss_build.channels,
        cfg=cfg,
        t_final=t_final,
    )

    measurement_results: dict[str, JointMeasurementResult] = {}
    gated_results: dict[str, GatedSettingResult] = {}

    for name, (setting_A, setting_B) in _layout_setting_pairs(inputs.layout).items():
        measurement = build_measurement_result(
            rho_pre_measurement=rho_final,
            setting_A=setting_A,
            setting_B=setting_B,
            params=inputs.measurement_params,
            validate=True,
        )
        gated = build_gated_setting_result(
            measurement_result=measurement,
            obs=obs,
            gate_params=inputs.gate_params,
            validate=True,
        )
        measurement_results[name] = measurement
        gated_results[name] = gated

    bell_summary = build_bell_observable_summary(
        results=list(gated_results.values()),
        layout=inputs.layout,
    )

    summary = build_summary_payload(
        inputs=inputs,
        evolution_cfg=cfg,
        obs=obs,
        ham_build=ham_build,
        diss_build=diss_build,
        measurement_results=measurement_results,
        gated_results=gated_results,
        bell_summary=bell_summary,
    )
    state_audit = build_state_audit_payload(
        inputs=inputs,
        evolution_cfg=cfg,
        rho0=ham_build.source_build.rho0,
        rho_final=rho_final,
        ham_build=ham_build,
        diss_build=diss_build,
        measurement_results=measurement_results,
        gated_results=gated_results,
        bell_summary=bell_summary,
    )
    telemetry = build_telemetry_payload(
        evolution_telemetry=evolution_telemetry,
        ham_build=ham_build,
        diss_build=diss_build,
        measurement_results=measurement_results,
        gated_results=gated_results,
    )

    return BellForwardArtifacts(
        summary=summary,
        state_audit=state_audit,
        telemetry=telemetry,
    )


def run_bell_forward_model_mode_p(
    *,
    substrate_params: SubstrateParams,
    bridge_params: BellBridgeParams,
    hamiltonian_params: BellHamiltonianParams,
    measurement_params: MeasurementInterfaceParams,
    gate_params: GateInterfaceParams,
    layout: BellSettingLayout,
    instance_observables: BellInstanceObservables,
    evolution_cfg: EvolutionConfig | None = None,
) -> BellForwardArtifacts:
    """Convenience wrapper for the default post-contact Bell mode."""
    inputs = BellForwardInputs(
        mode="P",
        substrate_params=substrate_params,
        bridge_params=bridge_params,
        hamiltonian_params=hamiltonian_params,
        measurement_params=measurement_params,
        gate_params=gate_params,
        layout=layout,
        instance_observables=instance_observables,
    )
    return run_bell_forward_model_v2(inputs=inputs, evolution_cfg=evolution_cfg)


def run_bell_forward_model_mode_f(
    *,
    substrate_params: SubstrateParams,
    bridge_params: BellBridgeParams,
    hamiltonian_params: BellHamiltonianParams,
    measurement_params: MeasurementInterfaceParams,
    gate_params: GateInterfaceParams,
    layout: BellSettingLayout,
    snapshots: Sequence[SubstrateState],
    spacing: float | Sequence[float] = 1.0,
    times: Sequence[float] | None = None,
    local_radius_cells: float = 1.5,
    path_step_size: float | None = None,
    path_max_steps: int = 256,
    path_min_flux_norm: float = 1.0e-12,
    path_max_length: float | None = None,
    evolution_cfg: EvolutionConfig | None = None,
) -> BellForwardArtifacts:
    """Convenience wrapper for the full-source external-snapshot mode.

    Note
    ----
    PDE time evolution itself still belongs to substrate_solver_v2.py. This
    wrapper only consumes already-produced substrate snapshots.
    """
    inputs = BellForwardInputs(
        mode="F",
        substrate_params=substrate_params,
        bridge_params=bridge_params,
        hamiltonian_params=hamiltonian_params,
        measurement_params=measurement_params,
        gate_params=gate_params,
        layout=layout,
        snapshots=snapshots,
        spacing=spacing,
        times=times,
        local_radius_cells=local_radius_cells,
        path_step_size=path_step_size,
        path_max_steps=path_max_steps,
        path_min_flux_norm=path_min_flux_norm,
        path_max_length=path_max_length,
    )
    return run_bell_forward_model_v2(inputs=inputs, evolution_cfg=evolution_cfg)


__all__ = [
    "EvolutionConfig",
    "BellForwardInputs",
    "BellForwardArtifacts",
    "resolve_instance_observables",
    "infer_t_final",
    "gksl_rhs",
    "advance_density_matrix",
    "stabilize_density_matrix",
    "density_matrix_stats",
    "evolve_density_matrix",
    "build_summary_payload",
    "build_state_audit_payload",
    "build_telemetry_payload",
    "run_bell_forward_model_v2",
    "run_bell_forward_model_mode_p",
    "run_bell_forward_model_mode_f",
]