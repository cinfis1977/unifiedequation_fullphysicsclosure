from __future__ import annotations

"""
bell_measurement_builder_v2.py
==============================

Measurement / instrument-map builder for the entanglement v2 stack.

This module intentionally stops at the *ungated* measurement layer. It contains:
- setting-to-angle map
- local rotated basis
- local three-outcome Kraus sets
- joint Kraus construction
- ungated joint outcome probabilities

It must not contain:
- gate / coarse-graining reclassification
- J/S score assembly
- observed Bell counts

Design choices
--------------
1. Local Hilbert space is ordered as |0>, |+>, |->.
2. Analyzer settings rotate only the local +/- subspace.
3. Detector inefficiency enters only here, via the no-click Kraus family.
4. No-click is a real local outcome (0), not a post-hoc patch.
5. The output of this module is ungated joint outcome probabilities for:
   ++, +-, +0, -+, --, -0, 0+, 0-, 00

Honest status
-------------
This file is an implementation-ready measurement scaffold, not a validated final
microscopic detector model.
"""

from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence

import numpy as np
from numpy.typing import NDArray

from bell_source_builder_v2 import BASIS_9

ComplexArray = NDArray[np.complex128]

LOCAL_OUTCOMES = ("+", "-", "0")
JOINT_OUTCOMES = ("++", "+-", "+0", "-+", "--", "-0", "0+", "0-", "00")


def _local_basis_kets() -> tuple[ComplexArray, ComplexArray, ComplexArray]:
    """Return the fixed local basis kets |0>, |+>, |-> in that order."""
    e0 = np.array([1.0, 0.0, 0.0], dtype=np.complex128)
    ep = np.array([0.0, 1.0, 0.0], dtype=np.complex128)
    em = np.array([0.0, 0.0, 1.0], dtype=np.complex128)
    return e0, ep, em


@dataclass(frozen=True)
class AnalyzerAngleSpec:
    """One local analyzer setting expressed as angle + optional phase."""

    angle: float
    phase: float = 0.0

    def __post_init__(self) -> None:
        if not np.isfinite(self.angle):
            raise ValueError(f"angle must be finite, got {self.angle!r}.")
        if not np.isfinite(self.phase):
            raise ValueError(f"phase must be finite, got {self.phase!r}.")

    def to_dict(self) -> dict[str, float]:
        return {"angle": float(self.angle), "phase": float(self.phase)}


@dataclass(frozen=True)
class LocalDetectorEfficiencies:
    """Detector efficiencies for the local +/- click branches."""

    eta_plus: float
    eta_minus: float

    def __post_init__(self) -> None:
        for name in ("eta_plus", "eta_minus"):
            value = getattr(self, name)
            if not np.isfinite(value):
                raise ValueError(f"{name} must be finite, got {value!r}.")
            if not (0.0 <= value <= 1.0):
                raise ValueError(f"{name} must lie in [0, 1], got {value!r}.")

    @classmethod
    def symmetric(cls, eta: float) -> "LocalDetectorEfficiencies":
        return cls(eta_plus=float(eta), eta_minus=float(eta))

    def to_dict(self) -> dict[str, float]:
        return {"eta_plus": float(self.eta_plus), "eta_minus": float(self.eta_minus)}


@dataclass(frozen=True)
class MeasurementInterfaceParams:
    """External experiment-interface inputs for the measurement layer.

    Parameters
    ----------
    setting_angle_map_A:
        Mapping from Alice setting labels to analyzer angles/phases.
    setting_angle_map_B:
        Mapping from Bob setting labels to analyzer angles/phases.
    detector_A:
        Alice detector efficiencies.
    detector_B:
        Bob detector efficiencies.
    eps:
        Numerical regularizer / tolerance.
    """

    setting_angle_map_A: Mapping[Any, AnalyzerAngleSpec]
    setting_angle_map_B: Mapping[Any, AnalyzerAngleSpec]
    detector_A: LocalDetectorEfficiencies
    detector_B: LocalDetectorEfficiencies
    eps: float = 1.0e-12

    def __post_init__(self) -> None:
        if not self.setting_angle_map_A:
            raise ValueError("setting_angle_map_A must be non-empty.")
        if not self.setting_angle_map_B:
            raise ValueError("setting_angle_map_B must be non-empty.")
        if not np.isfinite(self.eps) or self.eps <= 0.0:
            raise ValueError(f"eps must be positive and finite, got {self.eps!r}.")

    def to_dict(self) -> dict[str, Any]:
        return {
            "setting_angle_map_A": {str(k): v.to_dict() for k, v in self.setting_angle_map_A.items()},
            "setting_angle_map_B": {str(k): v.to_dict() for k, v in self.setting_angle_map_B.items()},
            "detector_A": self.detector_A.to_dict(),
            "detector_B": self.detector_B.to_dict(),
            "eps": float(self.eps),
        }


@dataclass(slots=True)
class LocalRotatedBasis:
    """Rotated local analyzer basis in the +/- subspace."""

    spec: AnalyzerAngleSpec
    ket_plus_rot: ComplexArray
    ket_minus_rot: ComplexArray
    proj_plus_rot: ComplexArray
    proj_minus_rot: ComplexArray

    def to_dict(self) -> dict[str, Any]:
        return {
            "spec": self.spec.to_dict(),
            "orthogonality_error": float(abs(np.vdot(self.ket_plus_rot, self.ket_minus_rot))),
            "norm_plus": float(np.linalg.norm(self.ket_plus_rot)),
            "norm_minus": float(np.linalg.norm(self.ket_minus_rot)),
        }


@dataclass(slots=True)
class LocalKrausSet:
    """Grouped local Kraus operators for outcomes +, -, 0."""

    side: str
    basis: LocalRotatedBasis
    efficiencies: LocalDetectorEfficiencies
    outcomes: dict[str, tuple[ComplexArray, ...]]

    def __post_init__(self) -> None:
        if self.side not in {"A", "B"}:
            raise ValueError(f"side must be 'A' or 'B', got {self.side!r}.")
        if set(self.outcomes) != set(LOCAL_OUTCOMES):
            raise ValueError(f"outcomes must have keys {LOCAL_OUTCOMES!r}, got {tuple(self.outcomes)!r}.")
        for outcome, ops in self.outcomes.items():
            if not ops:
                raise ValueError(f"Outcome group {outcome!r} must contain at least one Kraus operator.")
            for op in ops:
                if op.shape != (3, 3):
                    raise ValueError(f"Local Kraus operator must have shape (3, 3), got {op.shape}.")
                if not np.all(np.isfinite(op.real)) or not np.all(np.isfinite(op.imag)):
                    raise ValueError(f"Non-finite entries in Kraus operator for outcome {outcome!r}.")

    def all_kraus(self) -> tuple[ComplexArray, ...]:
        return tuple(op for outcome in LOCAL_OUTCOMES for op in self.outcomes[outcome])

    def povm_effects(self) -> dict[str, ComplexArray]:
        effects: dict[str, ComplexArray] = {}
        for outcome, ops in self.outcomes.items():
            eff = np.zeros((3, 3), dtype=np.complex128)
            for op in ops:
                eff += op.conj().T @ op
            effects[outcome] = eff
        return effects

    def cptp_error(self) -> float:
        total = np.zeros((3, 3), dtype=np.complex128)
        for op in self.all_kraus():
            total += op.conj().T @ op
        return float(np.max(np.abs(total - np.eye(3, dtype=np.complex128))))

    def to_dict(self) -> dict[str, Any]:
        return {
            "side": self.side,
            "basis": self.basis.to_dict(),
            "efficiencies": self.efficiencies.to_dict(),
            "num_kraus_by_outcome": {k: len(v) for k, v in self.outcomes.items()},
            "cptp_error": float(self.cptp_error()),
        }


@dataclass(slots=True)
class MeasurementDiagnostics:
    """Audit-friendly diagnostics for the measurement layer."""

    setting_A: Any
    setting_B: Any
    angle_A: AnalyzerAngleSpec
    angle_B: AnalyzerAngleSpec
    cptp_error_A: float
    cptp_error_B: float
    probability_sum: float
    normalization_error: float
    min_probability: float
    max_probability: float
    raw_double_click_mass: float
    raw_Eab: float
    detector_efficiency_only_here_confirmed: bool
    metadata: Mapping[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "setting_A": self.setting_A,
            "setting_B": self.setting_B,
            "angle_A": self.angle_A.to_dict(),
            "angle_B": self.angle_B.to_dict(),
            "cptp_error_A": float(self.cptp_error_A),
            "cptp_error_B": float(self.cptp_error_B),
            "probability_sum": float(self.probability_sum),
            "normalization_error": float(self.normalization_error),
            "min_probability": float(self.min_probability),
            "max_probability": float(self.max_probability),
            "raw_double_click_mass": float(self.raw_double_click_mass),
            "raw_Eab": float(self.raw_Eab),
            "detector_efficiency_only_here_confirmed": bool(self.detector_efficiency_only_here_confirmed),
            "metadata": dict(self.metadata),
        }


@dataclass(slots=True)
class JointMeasurementResult:
    """Ungated joint measurement result for one setting pair."""

    setting_A: Any
    setting_B: Any
    local_A: LocalKrausSet
    local_B: LocalKrausSet
    joint_kraus: dict[str, tuple[ComplexArray, ...]]
    probabilities: dict[str, float]
    diagnostics: MeasurementDiagnostics

    def to_dict(self) -> dict[str, Any]:
        return {
            "setting_A": self.setting_A,
            "setting_B": self.setting_B,
            "basis": list(BASIS_9),
            "local_A": self.local_A.to_dict(),
            "local_B": self.local_B.to_dict(),
            "probabilities": {k: float(v) for k, v in self.probabilities.items()},
            "diagnostics": self.diagnostics.to_dict(),
        }


def coerce_setting_angle_map(
    raw_map: Mapping[Any, AnalyzerAngleSpec | float | tuple[float, float] | list[float]],
) -> dict[Any, AnalyzerAngleSpec]:
    """Coerce a user-facing raw setting map into AnalyzerAngleSpec entries.

    Accepted value forms
    --------------------
    - AnalyzerAngleSpec(angle, phase)
    - float: interpreted as angle, with phase = 0
    - (angle, phase) tuple/list of length 2
    """
    out: dict[Any, AnalyzerAngleSpec] = {}
    for key, value in raw_map.items():
        if isinstance(value, AnalyzerAngleSpec):
            out[key] = value
        elif isinstance(value, (int, float)):
            out[key] = AnalyzerAngleSpec(angle=float(value), phase=0.0)
        elif isinstance(value, (tuple, list)) and len(value) == 2:
            out[key] = AnalyzerAngleSpec(angle=float(value[0]), phase=float(value[1]))
        else:
            raise TypeError(
                f"Unsupported setting-map value for key {key!r}: {value!r}. "
                "Use AnalyzerAngleSpec, float, or (angle, phase)."
            )
    if not out:
        raise ValueError("raw_map must be non-empty.")
    return out


def resolve_setting_spec(
    setting: Any,
    side: str,
    params: MeasurementInterfaceParams,
) -> AnalyzerAngleSpec:
    """Resolve a setting label to its analyzer angle specification.

    Resolution strategy:
    1. direct key lookup
    2. fallback via str(setting)
    """
    if side == "A":
        table = params.setting_angle_map_A
    elif side == "B":
        table = params.setting_angle_map_B
    else:
        raise ValueError(f"side must be 'A' or 'B', got {side!r}.")

    if setting in table:
        return table[setting]
    as_str = str(setting)
    if as_str in table:
        return table[as_str]
    raise KeyError(f"Setting {setting!r} not found in setting_angle_map_{side}.")


def build_local_rotated_basis(spec: AnalyzerAngleSpec) -> LocalRotatedBasis:
    """Build the rotated local +/- basis for one analyzer setting.

    Rotation convention on span{|+>, |->}:
        |theta,+> = cos(theta)|+> + exp(i phi) sin(theta)|->
        |theta,-> = -exp(-i phi) sin(theta)|+> + cos(theta)|->
    """
    e0, ep, em = _local_basis_kets()
    _ = e0  # explicit: rotation acts only in the +/- subspace

    c = np.cos(spec.angle)
    s = np.sin(spec.angle)
    ph = np.exp(1j * spec.phase)

    ket_plus_rot = (c * ep) + (ph * s * em)
    ket_minus_rot = (-np.conjugate(ph) * s * ep) + (c * em)

    proj_plus_rot = np.outer(ket_plus_rot, ket_plus_rot.conj())
    proj_minus_rot = np.outer(ket_minus_rot, ket_minus_rot.conj())

    return LocalRotatedBasis(
        spec=spec,
        ket_plus_rot=ket_plus_rot,
        ket_minus_rot=ket_minus_rot,
        proj_plus_rot=proj_plus_rot,
        proj_minus_rot=proj_minus_rot,
    )


def build_local_three_outcome_kraus(
    spec: AnalyzerAngleSpec,
    efficiencies: LocalDetectorEfficiencies,
    side: str,
) -> LocalKrausSet:
    """Build the local grouped Kraus set for outcomes +, -, 0.

    Output semantics
    ----------------
    - '+' outcome: click in the positive branch
    - '-' outcome: click in the negative branch
    - '0' outcome: no-click / lost / undetected local event

    Detector inefficiency enters *only* here:
    - successful clicks are weighted by sqrt(eta_±)
    - missed detections are routed into the local |0> sector
    """
    basis = build_local_rotated_basis(spec)
    e0, ep, em = _local_basis_kets()

    K_plus = np.sqrt(efficiencies.eta_plus) * np.outer(ep, basis.ket_plus_rot.conj())
    K_minus = np.sqrt(efficiencies.eta_minus) * np.outer(em, basis.ket_minus_rot.conj())

    K0_vac = np.outer(e0, e0.conj())
    K0_from_plus = np.sqrt(1.0 - efficiencies.eta_plus) * np.outer(e0, basis.ket_plus_rot.conj())
    K0_from_minus = np.sqrt(1.0 - efficiencies.eta_minus) * np.outer(e0, basis.ket_minus_rot.conj())

    out = LocalKrausSet(
        side=side,
        basis=basis,
        efficiencies=efficiencies,
        outcomes={
            "+": (K_plus,),
            "-": (K_minus,),
            "0": (K0_vac, K0_from_plus, K0_from_minus),
        },
    )

    # Immediate CPTP sanity check
    if out.cptp_error() > 1.0e-10:
        raise RuntimeError(
            f"Local Kraus set for side {side!r} is not CPTP within tolerance; "
            f"error={out.cptp_error():.3e}"
        )
    return out


def build_joint_kraus(
    local_A: LocalKrausSet,
    local_B: LocalKrausSet,
) -> dict[str, tuple[ComplexArray, ...]]:
    """Build grouped joint Kraus operators by tensoring local Kraus sets."""
    joint: dict[str, tuple[ComplexArray, ...]] = {}
    for oa in LOCAL_OUTCOMES:
        for ob in LOCAL_OUTCOMES:
            label = oa + ob
            ops: list[ComplexArray] = []
            for KA in local_A.outcomes[oa]:
                for KB in local_B.outcomes[ob]:
                    ops.append(np.kron(KA, KB))
            joint[label] = tuple(ops)
    return joint


def probability_from_kraus_group(
    rho: ComplexArray,
    kraus_group: Sequence[ComplexArray],
) -> float:
    """Return p = sum_i Tr(K_i rho K_i^dagger) for one grouped outcome."""
    _validate_density_matrix_shape(rho)
    total = 0.0
    for K in kraus_group:
        if K.shape != (9, 9):
            raise ValueError(f"Joint Kraus operator must have shape (9, 9), got {K.shape}.")
        val = np.trace(K @ rho @ K.conj().T)
        total += float(np.real_if_close(val).real)
    return float(total)


def build_joint_probabilities(
    rho: ComplexArray,
    local_A: LocalKrausSet,
    local_B: LocalKrausSet,
) -> dict[str, float]:
    """Build ungated joint probabilities for all 9 local-outcome pairs."""
    joint_kraus = build_joint_kraus(local_A, local_B)
    probs = {label: probability_from_kraus_group(rho, ops) for label, ops in joint_kraus.items()}
    return probs


def compute_raw_double_click_mass(
    probabilities: Mapping[str, float],
) -> float:
    """Return the total ungated double-click probability mass."""
    return float(sum(probabilities[label] for label in ("++", "+-", "-+", "--")))


def compute_raw_Eab(
    probabilities: Mapping[str, float],
    eps: float = 1.0e-12,
) -> float:
    """Return the ungated double-click correlator.

    Uses the usual double-click conditional form:
        E_ab = (P++ + P-- - P+- - P-+) / (P++ + P-- + P+- + P-+)
    If the denominator is numerically zero, returns 0.
    """
    p_pp = float(probabilities["++"])
    p_pm = float(probabilities["+-"])
    p_mp = float(probabilities["-+"])
    p_mm = float(probabilities["--"])

    denom = p_pp + p_pm + p_mp + p_mm
    if denom <= eps:
        return 0.0
    numer = p_pp + p_mm - p_pm - p_mp
    return float(numer / denom)


def build_measurement_result(
    rho_pre_measurement: ComplexArray,
    setting_A: Any,
    setting_B: Any,
    params: MeasurementInterfaceParams,
    validate: bool = True,
) -> JointMeasurementResult:
    """Build the full ungated measurement result for one setting pair."""
    _validate_density_matrix_shape(rho_pre_measurement)

    spec_A = resolve_setting_spec(setting_A, side="A", params=params)
    spec_B = resolve_setting_spec(setting_B, side="B", params=params)

    local_A = build_local_three_outcome_kraus(
        spec=spec_A,
        efficiencies=params.detector_A,
        side="A",
    )
    local_B = build_local_three_outcome_kraus(
        spec=spec_B,
        efficiencies=params.detector_B,
        side="B",
    )

    joint_kraus = build_joint_kraus(local_A, local_B)
    probabilities = {label: probability_from_kraus_group(rho_pre_measurement, ops) for label, ops in joint_kraus.items()}

    prob_sum = float(sum(probabilities.values()))
    norm_err = abs(prob_sum - 1.0)
    min_prob = float(min(probabilities.values()))
    max_prob = float(max(probabilities.values()))
    raw_double = compute_raw_double_click_mass(probabilities)
    raw_E = compute_raw_Eab(probabilities, eps=params.eps)

    diagnostics = MeasurementDiagnostics(
        setting_A=setting_A,
        setting_B=setting_B,
        angle_A=spec_A,
        angle_B=spec_B,
        cptp_error_A=float(local_A.cptp_error()),
        cptp_error_B=float(local_B.cptp_error()),
        probability_sum=prob_sum,
        normalization_error=float(norm_err),
        min_probability=min_prob,
        max_probability=max_prob,
        raw_double_click_mass=float(raw_double),
        raw_Eab=float(raw_E),
        detector_efficiency_only_here_confirmed=True,
        metadata={
            "basis": list(BASIS_9),
            "joint_outcomes": list(JOINT_OUTCOMES),
            "note": "This is ungated measurement output; gate/coarse-grain belongs to bell_gate_builder_v2.py.",
        },
    )

    if validate:
        _validate_probability_table(probabilities, eps=max(1.0e-10, 100.0 * params.eps))

    return JointMeasurementResult(
        setting_A=setting_A,
        setting_B=setting_B,
        local_A=local_A,
        local_B=local_B,
        joint_kraus=joint_kraus,
        probabilities=probabilities,
        diagnostics=diagnostics,
    )


def _validate_density_matrix_shape(rho: ComplexArray) -> None:
    if rho.shape != (9, 9):
        raise ValueError(f"rho must have shape (9, 9), got {rho.shape}.")
    if not np.all(np.isfinite(rho.real)) or not np.all(np.isfinite(rho.imag)):
        raise ValueError("rho contains non-finite entries.")


def _validate_probability_table(
    probabilities: Mapping[str, float],
    eps: float = 1.0e-10,
) -> None:
    if set(probabilities.keys()) != set(JOINT_OUTCOMES):
        raise ValueError(
            f"Probability table must have keys {JOINT_OUTCOMES!r}, got {tuple(probabilities.keys())!r}."
        )
    vals = np.asarray([float(probabilities[k]) for k in JOINT_OUTCOMES], dtype=np.float64)
    if not np.all(np.isfinite(vals)):
        raise ValueError("Probability table contains non-finite values.")
    if np.min(vals) < -eps:
        raise ValueError(f"Probability table has value below 0 beyond tolerance: min={np.min(vals)!r}.")
    if np.max(vals) > 1.0 + eps:
        raise ValueError(f"Probability table has value above 1 beyond tolerance: max={np.max(vals)!r}.")
    total = float(np.sum(vals))
    if abs(total - 1.0) > eps:
        raise ValueError(f"Probability table is not normalized within tolerance; sum={total!r}.")


__all__ = [
    "LOCAL_OUTCOMES",
    "JOINT_OUTCOMES",
    "AnalyzerAngleSpec",
    "LocalDetectorEfficiencies",
    "MeasurementInterfaceParams",
    "LocalRotatedBasis",
    "LocalKrausSet",
    "MeasurementDiagnostics",
    "JointMeasurementResult",
    "coerce_setting_angle_map",
    "resolve_setting_spec",
    "build_local_rotated_basis",
    "build_local_three_outcome_kraus",
    "build_joint_kraus",
    "probability_from_kraus_group",
    "build_joint_probabilities",
    "compute_raw_double_click_mass",
    "compute_raw_Eab",
    "build_measurement_result",
]