from __future__ import annotations

"""
bell_gate_builder_v2.py
=======================

Coincidence-gate / coarse-graining builder for the entanglement v2 stack.

This module sits after the ungated measurement layer and before final Bell
observable scoring. It contains:
- setting-pair gate specification
- hard / Gaussian coincidence acceptance
- ungated -> gated joint probability transformation
- explicit rejected-coincidence reclassification
- gated E_ab computation
- shared Bell-observable assembly helpers for J_model and S_model

It must not contain:
- analyzer / detector construction
- density-matrix dynamics
- observed Bell counts

Honest status
-------------
This file closes the *structural* gap that the previous minimal gate had:
rejected double-click mass is now redistributed to the relevant single / no-click
channels, so the gated probability table stays normalized and both J and S are
derived from the same gated event family.

However, the exact split_a / split_b law is still a transparent implementation
choice, not a validated final microscopic timing model.
"""

from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence

import numpy as np

from substrate_observables_v2 import BellInstanceObservables
from bell_measurement_builder_v2 import (
    JOINT_OUTCOMES,
    JointMeasurementResult,
)

DOUBLE_CLICK_OUTCOMES = ("++", "+-", "-+", "--")
SINGLE_OR_ZERO_OUTCOMES = ("+0", "-0", "0+", "0-", "00")


@dataclass(frozen=True)
class CoincidenceGateSpec:
    """One setting-pair coincidence gate specification.

    Parameters
    ----------
    mode:
        Either "hard" or "gaussian".
    delta:
        Effective coincidence-window scale. Must be positive.
        - hard: accept iff |delta_t - t_center| <= delta
        - gaussian: q = exp(-0.5 * ((delta_t - t_center)/delta)^2)
    t_center:
        Optional timing-offset center for the gate.
    clamp_q:
        Whether to clamp q into [0, 1].
    asymmetry_gain:
        Gain used in the split_a / split_b asymmetry map.
    zero_share_scale:
        Controls how much of rejected coincidence mass is sent to 00.
        Effective split_00 = clip(zero_share_scale * (1 - q_ab), 0, 1).
        The rest is distributed between split_a and split_b.
    """

    mode: str
    delta: float
    t_center: float = 0.0
    clamp_q: bool = True
    asymmetry_gain: float = 1.0
    zero_share_scale: float = 0.5

    def __post_init__(self) -> None:
        if self.mode not in {"hard", "gaussian"}:
            raise ValueError(f"mode must be 'hard' or 'gaussian', got {self.mode!r}.")
        if not np.isfinite(self.delta) or self.delta <= 0.0:
            raise ValueError(f"delta must be positive and finite, got {self.delta!r}.")
        if not np.isfinite(self.t_center):
            raise ValueError(f"t_center must be finite, got {self.t_center!r}.")
        if not np.isfinite(self.asymmetry_gain) or self.asymmetry_gain < 0.0:
            raise ValueError(
                f"asymmetry_gain must be finite and >= 0, got {self.asymmetry_gain!r}."
            )
        if not np.isfinite(self.zero_share_scale) or self.zero_share_scale < 0.0:
            raise ValueError(
                f"zero_share_scale must be finite and >= 0, got {self.zero_share_scale!r}."
            )

    def to_dict(self) -> dict[str, Any]:
        return {
            "mode": self.mode,
            "delta": float(self.delta),
            "t_center": float(self.t_center),
            "clamp_q": bool(self.clamp_q),
            "asymmetry_gain": float(self.asymmetry_gain),
            "zero_share_scale": float(self.zero_share_scale),
        }


@dataclass(frozen=True)
class GateInterfaceParams:
    """External interface for setting-pair-specific coincidence gates.

    Parameters
    ----------
    setting_pair_gate_map:
        Mapping from setting-pair keys to CoincidenceGateSpec.
        Accepted keys are resolved flexibly:
        - (setting_A, setting_B)
        - (str(setting_A), str(setting_B))
        - "A|B"
        - str((A, B))
    default_spec:
        Fallback gate spec if the pair is not explicitly present.
    eps:
        Numerical regularizer.
    """

    setting_pair_gate_map: Mapping[Any, CoincidenceGateSpec]
    default_spec: CoincidenceGateSpec | None = None
    eps: float = 1.0e-12

    def __post_init__(self) -> None:
        if not self.setting_pair_gate_map and self.default_spec is None:
            raise ValueError("Provide at least one gate spec or a default_spec.")
        if not np.isfinite(self.eps) or self.eps <= 0.0:
            raise ValueError(f"eps must be positive and finite, got {self.eps!r}.")

    def to_dict(self) -> dict[str, Any]:
        return {
            "setting_pair_gate_map": {
                str(k): v.to_dict() for k, v in self.setting_pair_gate_map.items()
            },
            "default_spec": None if self.default_spec is None else self.default_spec.to_dict(),
            "eps": float(self.eps),
        }


@dataclass(slots=True)
class ReclassificationSplits:
    """Rejected-coincidence reclassification fractions.

    Semantics
    ---------
    For a rejected double-click outcome mn:
    - split_a fraction goes to 0n   (Alice side lost)
    - split_b fraction goes to m0   (Bob side lost)
    - split_00 fraction goes to 00  (both sides lost / fully rejected)

    The three fractions always sum to 1.
    """

    split_a: float
    split_b: float
    split_00: float
    asymmetry_score: float
    severity_score: float
    loss_bias_A: float
    loss_bias_B: float

    def __post_init__(self) -> None:
        vals = (self.split_a, self.split_b, self.split_00)
        for name, value in zip(("split_a", "split_b", "split_00"), vals):
            if not np.isfinite(value):
                raise ValueError(f"{name} must be finite, got {value!r}.")
            if value < 0.0 or value > 1.0:
                raise ValueError(f"{name} must lie in [0,1], got {value!r}.")
        total = self.split_a + self.split_b + self.split_00
        if abs(total - 1.0) > 1.0e-10:
            raise ValueError(f"split_a + split_b + split_00 must be 1, got {total!r}.")

    def to_dict(self) -> dict[str, float]:
        return {
            "split_a": float(self.split_a),
            "split_b": float(self.split_b),
            "split_00": float(self.split_00),
            "asymmetry_score": float(self.asymmetry_score),
            "severity_score": float(self.severity_score),
            "loss_bias_A": float(self.loss_bias_A),
            "loss_bias_B": float(self.loss_bias_B),
        }


@dataclass(slots=True)
class GatedSettingDiagnostics:
    """Audit-friendly diagnostics for one gated setting pair."""

    setting_A: Any
    setting_B: Any
    gate_spec: CoincidenceGateSpec
    delta_t: float
    q_ab: float
    reclassification: ReclassificationSplits
    raw_probability_sum: float
    gated_probability_sum: float
    normalization_error: float
    raw_double_click_mass: float
    gated_double_click_mass: float
    discarded_double_click_mass: float
    redistributed_to_singles_mass: float
    redistributed_to_00_mass: float
    gated_Eab: float
    gate_reclassification_complete: bool
    metadata: Mapping[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "setting_A": self.setting_A,
            "setting_B": self.setting_B,
            "gate_spec": self.gate_spec.to_dict(),
            "delta_t": float(self.delta_t),
            "q_ab": float(self.q_ab),
            "reclassification": self.reclassification.to_dict(),
            "raw_probability_sum": float(self.raw_probability_sum),
            "gated_probability_sum": float(self.gated_probability_sum),
            "normalization_error": float(self.normalization_error),
            "raw_double_click_mass": float(self.raw_double_click_mass),
            "gated_double_click_mass": float(self.gated_double_click_mass),
            "discarded_double_click_mass": float(self.discarded_double_click_mass),
            "redistributed_to_singles_mass": float(self.redistributed_to_singles_mass),
            "redistributed_to_00_mass": float(self.redistributed_to_00_mass),
            "gated_Eab": float(self.gated_Eab),
            "gate_reclassification_complete": bool(self.gate_reclassification_complete),
            "metadata": dict(self.metadata),
        }


@dataclass(slots=True)
class GatedSettingResult:
    """Gated result for one setting pair."""

    setting_A: Any
    setting_B: Any
    gate_spec: CoincidenceGateSpec
    delta_t: float
    q_ab: float
    reclassification: ReclassificationSplits
    raw_probabilities: dict[str, float]
    gated_probabilities: dict[str, float]
    diagnostics: GatedSettingDiagnostics

    def to_dict(self) -> dict[str, Any]:
        return {
            "setting_A": self.setting_A,
            "setting_B": self.setting_B,
            "gate_spec": self.gate_spec.to_dict(),
            "delta_t": float(self.delta_t),
            "q_ab": float(self.q_ab),
            "reclassification": self.reclassification.to_dict(),
            "raw_probabilities": {k: float(v) for k, v in self.raw_probabilities.items()},
            "gated_probabilities": {k: float(v) for k, v in self.gated_probabilities.items()},
            "diagnostics": self.diagnostics.to_dict(),
        }


@dataclass(frozen=True)
class BellSettingLayout:
    """Frozen mapping from symbolic Bell slots to actual setting-pair keys."""

    ab: tuple[Any, Any]
    ab_prime: tuple[Any, Any]
    a_prime_b: tuple[Any, Any]
    a_prime_b_prime: tuple[Any, Any]

    def to_dict(self) -> dict[str, Any]:
        return {
            "ab": [self.ab[0], self.ab[1]],
            "ab_prime": [self.ab_prime[0], self.ab_prime[1]],
            "a_prime_b": [self.a_prime_b[0], self.a_prime_b[1]],
            "a_prime_b_prime": [self.a_prime_b_prime[0], self.a_prime_b_prime[1]],
        }


@dataclass(slots=True)
class BellObservableSummary:
    """Common gated Bell-observable summary."""

    layout: BellSettingLayout
    J_model: float
    S_model: float
    E_ab: float
    E_ab_prime: float
    E_a_prime_b: float
    E_a_prime_b_prime: float
    per_setting_q: dict[str, float]
    per_setting_gate_sum: dict[str, float]
    metadata: Mapping[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "layout": self.layout.to_dict(),
            "J_model": float(self.J_model),
            "S_model": float(self.S_model),
            "E_ab": float(self.E_ab),
            "E_ab_prime": float(self.E_ab_prime),
            "E_a_prime_b": float(self.E_a_prime_b),
            "E_a_prime_b_prime": float(self.E_a_prime_b_prime),
            "per_setting_q": {k: float(v) for k, v in self.per_setting_q.items()},
            "per_setting_gate_sum": {k: float(v) for k, v in self.per_setting_gate_sum.items()},
            "metadata": dict(self.metadata),
        }


def coerce_setting_pair_gate_map(
    raw_map: Mapping[Any, CoincidenceGateSpec | float | Mapping[str, Any]],
    default_mode: str = "gaussian",
) -> dict[Any, CoincidenceGateSpec]:
    """Coerce user-facing gate-map values into CoincidenceGateSpec entries."""
    out: dict[Any, CoincidenceGateSpec] = {}
    for key, value in raw_map.items():
        if isinstance(value, CoincidenceGateSpec):
            out[key] = value
        elif isinstance(value, (int, float)):
            out[key] = CoincidenceGateSpec(mode=default_mode, delta=float(value))
        elif isinstance(value, Mapping):
            mode = str(value.get("mode", default_mode))
            if "delta" not in value:
                raise KeyError(f"Gate map entry for {key!r} is missing required key 'delta'.")
            out[key] = CoincidenceGateSpec(
                mode=mode,
                delta=float(value["delta"]),
                t_center=float(value.get("t_center", 0.0)),
                clamp_q=bool(value.get("clamp_q", True)),
                asymmetry_gain=float(value.get("asymmetry_gain", 1.0)),
                zero_share_scale=float(value.get("zero_share_scale", 0.5)),
            )
        else:
            raise TypeError(
                f"Unsupported gate-map value for key {key!r}: {value!r}. "
                "Use CoincidenceGateSpec, float, or a mapping."
            )
    return out


def resolve_gate_spec(
    setting_A: Any,
    setting_B: Any,
    params: GateInterfaceParams,
) -> CoincidenceGateSpec:
    """Resolve a setting pair to its gate specification."""
    table = params.setting_pair_gate_map
    candidates = (
        (setting_A, setting_B),
        (str(setting_A), str(setting_B)),
        f"{setting_A}|{setting_B}",
        f"{str(setting_A)}|{str(setting_B)}",
        str((setting_A, setting_B)),
        str((str(setting_A), str(setting_B))),
    )
    for key in candidates:
        if key in table:
            return table[key]
    if params.default_spec is not None:
        return params.default_spec
    raise KeyError(f"No gate spec found for setting pair ({setting_A!r}, {setting_B!r}).")


def compute_delta_t_from_observables(
    obs: BellInstanceObservables,
) -> float:
    """Return the path timing mismatch delta_t = tau_A - tau_B."""
    return float(obs.path_A.tau - obs.path_B.tau)


def compute_coincidence_factor(
    delta_t: float,
    spec: CoincidenceGateSpec,
) -> float:
    """Compute coincidence acceptance q_ab for one setting pair."""
    x = float(delta_t - spec.t_center)
    if spec.mode == "hard":
        q = 1.0 if abs(x) <= spec.delta else 0.0
    elif spec.mode == "gaussian":
        q = float(np.exp(-0.5 * (x / spec.delta) ** 2))
    else:
        raise ValueError(f"Unsupported gate mode {spec.mode!r}.")

    if spec.clamp_q:
        q = float(np.clip(q, 0.0, 1.0))
    return q


def compute_reclassification_splits(
    obs: BellInstanceObservables,
    spec: CoincidenceGateSpec,
    q_ab: float,
    eps: float = 1.0e-12,
) -> ReclassificationSplits:
    """Build split_a / split_b / split_00 for rejected coincidences.

    Transparent implementation choice
    ---------------------------------
    - split_00 grows with rejection severity (1 - q_ab)
    - the remaining mass is divided between Alice-loss and Bob-loss branches
      using a path-based asymmetry score from timing and local loss proxies

    This keeps the gate:
    - explicit,
    - normalized,
    - outcome-resolved,
    while still exposing that the exact split law is not final microphysics.
    """
    delta_t = float(obs.path_A.tau - obs.path_B.tau)
    delta_scale = max(float(spec.delta), eps)

    # Path-side asymmetry proxy: timing mismatch + local pre-detector loss skew.
    loss_bias_A = float(obs.path_A.a + (1.0 - obs.path_A.c))
    loss_bias_B = float(obs.path_B.a + (1.0 - obs.path_B.c))
    timing_asym = (delta_t - spec.t_center) / delta_scale
    loss_asym = loss_bias_A - loss_bias_B

    asymmetry_score = float(
        np.tanh(spec.asymmetry_gain * (timing_asym + loss_asym))
    )

    severity_score = float(np.clip(1.0 - q_ab, 0.0, 1.0))
    split_00 = float(np.clip(spec.zero_share_scale * severity_score, 0.0, 1.0))
    remainder = float(max(0.0, 1.0 - split_00))

    # split_a = Alice-loss branch -> outcome 0n
    # split_b = Bob-loss branch    -> outcome m0
    split_a = 0.5 * remainder * (1.0 + asymmetry_score)
    split_b = remainder - split_a

    # Numerical clip/renormalize for safety.
    split_a = float(np.clip(split_a, 0.0, 1.0))
    split_b = float(np.clip(split_b, 0.0, 1.0))
    split_00 = float(np.clip(split_00, 0.0, 1.0))
    total = split_a + split_b + split_00
    if total <= eps:
        split_a = 0.5
        split_b = 0.5
        split_00 = 0.0
    else:
        split_a /= total
        split_b /= total
        split_00 /= total

    return ReclassificationSplits(
        split_a=float(split_a),
        split_b=float(split_b),
        split_00=float(split_00),
        asymmetry_score=asymmetry_score,
        severity_score=severity_score,
        loss_bias_A=loss_bias_A,
        loss_bias_B=loss_bias_B,
    )


def apply_coincidence_gate_to_probabilities(
    probabilities: Mapping[str, float],
    q_ab: float,
    reclassification: ReclassificationSplits,
) -> dict[str, float]:
    """Apply coincidence gate + explicit reclassification.

    Rule
    ----
    For each raw double-click outcome mn:
      accepted mass      = q_ab * P(mn)
      rejected mass      = (1-q_ab) * P(mn)

    Rejected mass is redistributed as:
      split_b * rejected -> m0
      split_a * rejected -> 0n
      split_00 * rejected -> 00

    This preserves total probability exactly.
    """
    _validate_probability_keys(probabilities)
    if not np.isfinite(q_ab) or q_ab < 0.0 or q_ab > 1.0 + 1.0e-12:
        raise ValueError(f"q_ab must be finite and approximately in [0,1], got {q_ab!r}.")

    out = {label: float(probabilities[label]) for label in JOINT_OUTCOMES}

    for label in DOUBLE_CLICK_OUTCOMES:
        p_raw = float(probabilities[label])
        accepted = float(q_ab * p_raw)
        rejected = float((1.0 - q_ab) * p_raw)

        m, n = label[0], label[1]
        out[label] = accepted
        out["0" + n] += rejected * reclassification.split_a
        out[m + "0"] += rejected * reclassification.split_b
        out["00"] += rejected * reclassification.split_00

    return out


def compute_gated_Eab(
    gated_probabilities: Mapping[str, float],
    eps: float = 1.0e-12,
) -> float:
    """Compute E_ab from gated double-click branches."""
    _validate_probability_keys(gated_probabilities)

    p_pp = float(gated_probabilities["++"])
    p_pm = float(gated_probabilities["+-"])
    p_mp = float(gated_probabilities["-+"])
    p_mm = float(gated_probabilities["--"])

    denom = p_pp + p_pm + p_mp + p_mm
    if denom <= eps:
        return 0.0
    numer = p_pp + p_mm - p_pm - p_mp
    return float(numer / denom)


def build_gated_setting_result(
    measurement_result: JointMeasurementResult,
    obs: BellInstanceObservables,
    gate_params: GateInterfaceParams,
    validate: bool = True,
) -> GatedSettingResult:
    """Build the gated setting result from an ungated measurement result."""
    raw_probs = {k: float(v) for k, v in measurement_result.probabilities.items()}
    _validate_probability_keys(raw_probs)

    delta_t = compute_delta_t_from_observables(obs)
    spec = resolve_gate_spec(
        setting_A=measurement_result.setting_A,
        setting_B=measurement_result.setting_B,
        params=gate_params,
    )
    q_ab = compute_coincidence_factor(delta_t=delta_t, spec=spec)
    reclassification = compute_reclassification_splits(
        obs=obs,
        spec=spec,
        q_ab=q_ab,
        eps=gate_params.eps,
    )
    gated_probs = apply_coincidence_gate_to_probabilities(
        raw_probs,
        q_ab=q_ab,
        reclassification=reclassification,
    )

    raw_sum = float(sum(raw_probs.values()))
    gated_sum = float(sum(gated_probs.values()))
    raw_double = float(sum(raw_probs[k] for k in DOUBLE_CLICK_OUTCOMES))
    gated_double = float(sum(gated_probs[k] for k in DOUBLE_CLICK_OUTCOMES))
    discarded_double = float(raw_double - gated_double)
    redistributed_to_00 = float(sum(gated_probs[k] - raw_probs[k] for k in ("00",)))
    redistributed_to_singles = float(
        sum(gated_probs[k] - raw_probs[k] for k in ("+0", "-0", "0+", "0-"))
    )
    gated_E = compute_gated_Eab(gated_probs, eps=gate_params.eps)

    diagnostics = GatedSettingDiagnostics(
        setting_A=measurement_result.setting_A,
        setting_B=measurement_result.setting_B,
        gate_spec=spec,
        delta_t=delta_t,
        q_ab=q_ab,
        reclassification=reclassification,
        raw_probability_sum=raw_sum,
        gated_probability_sum=gated_sum,
        normalization_error=float(abs(gated_sum - 1.0)),
        raw_double_click_mass=raw_double,
        gated_double_click_mass=gated_double,
        discarded_double_click_mass=discarded_double,
        redistributed_to_singles_mass=redistributed_to_singles,
        redistributed_to_00_mass=redistributed_to_00,
        gated_Eab=gated_E,
        gate_reclassification_complete=True,
        metadata={
            "joint_outcomes": list(JOINT_OUTCOMES),
            "double_click_outcomes": list(DOUBLE_CLICK_OUTCOMES),
            "single_or_zero_outcomes": list(SINGLE_OR_ZERO_OUTCOMES),
            "gate_rule": (
                "All double-click outcomes are gated; rejected coincidence mass is "
                "redistributed to relevant singles and 00 via split_a/split_b/split_00."
            ),
        },
    )

    if validate:
        _validate_gated_probability_table(gated_probs, eps=max(1.0e-10, 100.0 * gate_params.eps))

    return GatedSettingResult(
        setting_A=measurement_result.setting_A,
        setting_B=measurement_result.setting_B,
        gate_spec=spec,
        delta_t=delta_t,
        q_ab=q_ab,
        reclassification=reclassification,
        raw_probabilities=raw_probs,
        gated_probabilities=gated_probs,
        diagnostics=diagnostics,
    )


def index_gated_results(
    results: Sequence[GatedSettingResult],
) -> dict[tuple[Any, Any], GatedSettingResult]:
    """Index gated setting results by (setting_A, setting_B)."""
    out: dict[tuple[Any, Any], GatedSettingResult] = {}
    for item in results:
        key = (item.setting_A, item.setting_B)
        if key in out:
            raise ValueError(f"Duplicate gated result for key {key!r}.")
        out[key] = item
    return out


def compute_J_model(
    result_map: Mapping[tuple[Any, Any], GatedSettingResult],
    layout: BellSettingLayout,
) -> float:
    """Compute the primary Bell observable J from gated probabilities.

    Locked minimal CH/Eberhard form used here:
        J = P(++|ab) - P(+0|ab') - P(0+|a'b) - P(++|a'b')
    """
    _require_layout_keys(result_map, layout)

    p_pp_ab = float(result_map[layout.ab].gated_probabilities["++"])
    p_p0_abp = float(result_map[layout.ab_prime].gated_probabilities["+0"])
    p_0p_apb = float(result_map[layout.a_prime_b].gated_probabilities["0+"])
    p_pp_apbp = float(result_map[layout.a_prime_b_prime].gated_probabilities["++"])

    return float(p_pp_ab - p_p0_abp - p_0p_apb - p_pp_apbp)


def compute_S_model(
    result_map: Mapping[tuple[Any, Any], GatedSettingResult],
    layout: BellSettingLayout,
) -> float:
    """Compute the secondary CHSH-like S observable from gated E_ab values.

    Convention used here:
        S = E(ab) - E(ab') + E(a'b) + E(a'b')
    """
    _require_layout_keys(result_map, layout)

    E_ab = float(result_map[layout.ab].diagnostics.gated_Eab)
    E_abp = float(result_map[layout.ab_prime].diagnostics.gated_Eab)
    E_apb = float(result_map[layout.a_prime_b].diagnostics.gated_Eab)
    E_apbp = float(result_map[layout.a_prime_b_prime].diagnostics.gated_Eab)

    return float(E_ab - E_abp + E_apb + E_apbp)


def build_bell_observable_summary(
    results: Sequence[GatedSettingResult] | Mapping[tuple[Any, Any], GatedSettingResult],
    layout: BellSettingLayout,
) -> BellObservableSummary:
    """Build the shared Bell observable summary from gated setting results."""
    result_map = results if isinstance(results, Mapping) else index_gated_results(results)
    _require_layout_keys(result_map, layout)

    E_ab = float(result_map[layout.ab].diagnostics.gated_Eab)
    E_abp = float(result_map[layout.ab_prime].diagnostics.gated_Eab)
    E_apb = float(result_map[layout.a_prime_b].diagnostics.gated_Eab)
    E_apbp = float(result_map[layout.a_prime_b_prime].diagnostics.gated_Eab)

    J_model = compute_J_model(result_map=result_map, layout=layout)
    S_model = compute_S_model(result_map=result_map, layout=layout)

    per_setting_q = {
        "ab": float(result_map[layout.ab].q_ab),
        "ab_prime": float(result_map[layout.ab_prime].q_ab),
        "a_prime_b": float(result_map[layout.a_prime_b].q_ab),
        "a_prime_b_prime": float(result_map[layout.a_prime_b_prime].q_ab),
    }
    per_setting_gate_sum = {
        "ab": float(sum(result_map[layout.ab].gated_probabilities.values())),
        "ab_prime": float(sum(result_map[layout.ab_prime].gated_probabilities.values())),
        "a_prime_b": float(sum(result_map[layout.a_prime_b].gated_probabilities.values())),
        "a_prime_b_prime": float(sum(result_map[layout.a_prime_b_prime].gated_probabilities.values())),
    }

    return BellObservableSummary(
        layout=layout,
        J_model=float(J_model),
        S_model=float(S_model),
        E_ab=E_ab,
        E_ab_prime=E_abp,
        E_a_prime_b=E_apb,
        E_a_prime_b_prime=E_apbp,
        per_setting_q=per_setting_q,
        per_setting_gate_sum=per_setting_gate_sum,
        metadata={
            "J_rule": "P(++|ab) - P(+0|ab') - P(0+|a'b) - P(++|a'b')",
            "S_rule": "E(ab) - E(ab') + E(a'b) + E(a'b')",
            "gate_rule": (
                "All double-click outcomes are gated and rejected coincidence mass "
                "is reclassified into singles/no-click channels before J and S."
            ),
        },
    )


def _require_layout_keys(
    result_map: Mapping[tuple[Any, Any], GatedSettingResult],
    layout: BellSettingLayout,
) -> None:
    needed = (
        layout.ab,
        layout.ab_prime,
        layout.a_prime_b,
        layout.a_prime_b_prime,
    )
    missing = [key for key in needed if key not in result_map]
    if missing:
        raise KeyError(f"Missing gated results for layout keys: {missing!r}")


def _validate_probability_keys(probabilities: Mapping[str, float]) -> None:
    if set(probabilities.keys()) != set(JOINT_OUTCOMES):
        raise ValueError(
            f"Probability table must have keys {JOINT_OUTCOMES!r}, got {tuple(probabilities.keys())!r}."
        )
    vals = np.asarray([float(probabilities[k]) for k in JOINT_OUTCOMES], dtype=np.float64)
    if not np.all(np.isfinite(vals)):
        raise ValueError("Probability table contains non-finite values.")
    if np.min(vals) < -1.0e-12:
        raise ValueError(f"Probability table has value below 0: min={np.min(vals)!r}.")


def _validate_gated_probability_table(
    probabilities: Mapping[str, float],
    eps: float = 1.0e-10,
) -> None:
    _validate_probability_keys(probabilities)
    vals = np.asarray([float(probabilities[k]) for k in JOINT_OUTCOMES], dtype=np.float64)
    if np.max(vals) > 1.0 + eps:
        raise ValueError(f"Gated probability table has value above 1: max={np.max(vals)!r}.")
    total = float(np.sum(vals))
    if abs(total - 1.0) > eps:
        raise ValueError(
            f"Gated probability table must be normalized after reclassification; sum={total!r}."
        )


__all__ = [
    "DOUBLE_CLICK_OUTCOMES",
    "SINGLE_OR_ZERO_OUTCOMES",
    "CoincidenceGateSpec",
    "GateInterfaceParams",
    "ReclassificationSplits",
    "GatedSettingDiagnostics",
    "GatedSettingResult",
    "BellSettingLayout",
    "BellObservableSummary",
    "coerce_setting_pair_gate_map",
    "resolve_gate_spec",
    "compute_delta_t_from_observables",
    "compute_coincidence_factor",
    "compute_reclassification_splits",
    "apply_coincidence_gate_to_probabilities",
    "compute_gated_Eab",
    "build_gated_setting_result",
    "index_gated_results",
    "compute_J_model",
    "compute_S_model",
    "build_bell_observable_summary",
]