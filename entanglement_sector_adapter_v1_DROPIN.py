from __future__ import annotations

"""
Entanglement sector adapter for UnifiedGKSLv2.

Honesty notes:
- This adapter reuses the full-reset dynamic-time entanglement microphysics from
  entanglement_fullreset_runner_v2_DROPIN.py.
- It does NOT claim the sector is physically validated.
- It does NOT perform fitting.
- Its purpose is architectural: connect the 9x9 entanglement sector to the
  dimension-agnostic UnifiedGKSLv2 host and reproduce the same Bell observables
  as the standalone v2 runner.
"""

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Tuple

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from unified_gksl_v2_dimension_agnostic_core_v1_DROPIN import EvolutionConfig, UnifiedGKSLv2
import entanglement_fullreset_runner_v2_DROPIN as ent

PROVIDER_LABEL = "ENTANGLEMENT_SECTOR_ADAPTER_V1"
EPS = 1e-12


def _jsonable(obj: Any) -> Any:
    if isinstance(obj, Mapping):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _jsonable(obj.tolist())
    if isinstance(obj, complex):
        return {"real": float(np.real(obj)), "imag": float(np.imag(obj))}
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    if isinstance(obj, (float, int, str, bool)) or obj is None:
        return obj
    return str(obj)


def merged_params(params: Optional[Mapping[str, Any]]) -> Dict[str, Any]:
    return ent.deep_merge(ent.DEFAULT_PARAMS, params or {})


class EntanglementUnifiedAdapter:
    def __init__(self, run_ctx: Mapping[str, Any], params: Optional[Mapping[str, Any]] = None) -> None:
        self.run_ctx = dict(run_ctx)
        self.params = merged_params(params)
        self.param_hash, self.declared_hash, self.computed_hash = ent.resolve_locked_param_hash(self.params)

    def _ctx_for_setting(self, setting_pair: str) -> Dict[str, Any]:
        return {**self.run_ctx, "setting_pair": setting_pair}

    def make_model(self, setting_pair: str) -> Tuple[UnifiedGKSLv2, ent.TimingControls, ent.GeometryControls, Dict[str, Any]]:
        if setting_pair not in ent.SETTING_LABELS:
            raise ValueError(f"Unknown setting_pair: {setting_pair}")
        ctx_setting = self._ctx_for_setting(setting_pair)
        merged = self.params
        timing = ent.build_timing_controls(setting_pair, self.run_ctx, merged)
        controls = ent.build_geometry_controls(ctx_setting, merged)
        solver = merged.get("solver", {})
        min_time_span_s = max(float(solver.get("min_time_span_s", 1e-15)), 0.0)
        raw_span = max(0.0, timing.t_read_s - timing.t_emit_s)
        t_span = max(raw_span, min_time_span_s)

        model = UnifiedGKSLv2(dim=9, evolution_variable="t_s", rho0_fn=lambda _ctx: ent.build_initial_state(merged))

        def h_term(t_s: float, _ctx: Mapping[str, Any]) -> np.ndarray:
            return ent.build_hamiltonian_at_time(float(t_s), controls, timing, merged)

        def d_term(t_s: float, rho: np.ndarray, _ctx: Mapping[str, Any]) -> np.ndarray:
            D, _rates = ent.lindblad_term_at_time(float(t_s), rho, timing, merged)
            return D

        def final_probs(rho: np.ndarray, _ctx: Mapping[str, Any]) -> Dict[str, float]:
            base = ent.base_probabilities_for_setting(setting_pair, rho, self.run_ctx, merged)
            obs = ent.timing_observed_probabilities(setting_pair, base, timing)
            return {
                "P_pp": float(obs["P_pp"]),
                "P_pm": float(obs["P_pm"]),
                "P_mp": float(obs["P_mp"]),
                "P_mm": float(obs["P_mm"]),
                "P_p0": float(obs["P_p0"]),
                "P_m0": float(obs["P_m0"]),
                "P_0p": float(obs["P_0p"]),
                "P_0m": float(obs["P_0m"]),
                "P_00": float(obs["P_00"]),
                "P_sum_all": float(obs["P_sum_all"]),
                "P_coinc_acc": float(obs["P_coinc_acc"]),
                "gate_acceptance": float(obs["gate_acceptance"]),
                "gate_reject": float(obs["gate_reject"]),
                "E_cond_obs": float(obs["E_cond_obs"]),
            }

        model.add_hamiltonian_term(h_term)
        model.add_dissipator_term(d_term)
        model.add_final_observable("observed_probabilities", final_probs)
        model.set_metadata(
            provider_label=PROVIDER_LABEL,
            sector="entanglement",
            setting_pair=setting_pair,
            locked_param_hash=self.param_hash,
            declared_locked_param_hash=self.declared_hash,
            computed_locked_param_hash=self.computed_hash,
            hash_verified=bool(self.declared_hash is None or self.declared_hash == self.computed_hash),
            dynamic_time_model=True,
            state_dimension=9,
            t_emit_s=float(timing.t_emit_s),
            t_read_s=float(timing.t_read_s),
            raw_span_s=float(raw_span),
            integration_span_s=float(t_span),
        )
        return model, timing, controls, ctx_setting

    def solve_setting(self, setting_pair: str) -> Dict[str, Any]:
        model, timing, controls, ctx_setting = self.make_model(setting_pair)
        solver = self.params.get("solver", {})
        n_steps = int(solver.get("n_steps", 256))
        project_every = int(solver.get("project_every", 0))
        positivity_tol = float(solver.get("positivity_tol", 0.0))
        min_time_span_s = max(float(solver.get("min_time_span_s", 1e-15)), 0.0)
        raw_span = max(0.0, timing.t_read_s - timing.t_emit_s)
        t_span = max(raw_span, min_time_span_s)

        out = model.evolve(
            float(timing.t_emit_s),
            float(timing.t_emit_s + t_span),
            ctx=ctx_setting,
            config=EvolutionConfig(
                n_steps=n_steps,
                project_positive_every=project_every,
                renormalize_trace_every=1,
                store_trajectory=False,
                positivity_floor=max(0.0, positivity_tol),
            ),
        )
        rho_final = np.asarray(out["rho_final"], dtype=complex)
        base = ent.base_probabilities_for_setting(setting_pair, rho_final, self.run_ctx, self.params)
        obs = ent.timing_observed_probabilities(setting_pair, base, timing)
        h_now = ent.build_hamiltonian_at_time(float(timing.t_read_s), controls, timing, self.params)
        _d_now, active_rates = ent.lindblad_term_at_time(float(timing.t_read_s), rho_final, timing, self.params)
        return {
            "setting_pair": setting_pair,
            "engine_output": out,
            "base_probabilities": {k: float(base[k]) for k in ["P_pp", "P_pm", "P_mp", "P_mm", "P_p0", "P_m0", "P_0p", "P_0m", "P_00", "P_sum_all", "P_coinc_all"]},
            "observed_probabilities": {k: float(obs[k]) for k in ["P_pp", "P_pm", "P_mp", "P_mm", "P_p0", "P_m0", "P_0p", "P_0m", "P_00", "P_sum_all", "P_coinc_acc", "gate_acceptance", "gate_reject"]},
            "measurement": ent.measurement_audit(setting_pair, self.run_ctx, self.params),
            "timing": _jsonable(timing.__dict__),
            "hamiltonian_readout_norm_fro": float(ent.matrix_fro_norm(h_now)),
            "active_rates_at_readout": {k: float(v) for k, v in active_rates.items()},
            "state_audit": _jsonable(model.state_audit(rho_final).__dict__),
        }

    def compute_bell_probabilities(self) -> Dict[str, Any]:
        per_setting = {sp: self.solve_setting(sp) for sp in ["00", "01", "10", "11"]}
        probs = {sp: per_setting[sp]["observed_probabilities"] for sp in ["00", "01", "10", "11"]}
        counts = self.run_ctx.get("settings_counts", {}) or {}
        nab = ent.read_setting_count(counts, "00", 1.0)
        nabp = ent.read_setting_count(counts, "01", 1.0)
        napb = ent.read_setting_count(counts, "10", 1.0)
        napbp = ent.read_setting_count(counts, "11", 1.0)

        j_prob = probs["00"]["P_pp"] - probs["01"]["P_p0"] - probs["10"]["P_0p"] - probs["11"]["P_pp"]
        j_count = nab * probs["00"]["P_pp"] - nabp * probs["01"]["P_p0"] - napb * probs["10"]["P_0p"] - napbp * probs["11"]["P_pp"]

        e00 = float(probs["00"].get("E_cond_obs", np.nan))
        e01 = float(probs["01"].get("E_cond_obs", np.nan))
        e10 = float(probs["10"].get("E_cond_obs", np.nan))
        e11 = float(probs["11"].get("E_cond_obs", np.nan))
        s_model = float("nan") if any(math.isnan(v) for v in [e00, e01, e10, e11]) else float(e00 + e01 + e10 - e11)

        state_audit = {
            "provider_label": PROVIDER_LABEL,
            "run_id": self.run_ctx.get("run_id"),
            "window": self.run_ctx.get("window"),
            "per_setting": {sp: per_setting[sp] for sp in ["00", "01", "10", "11"]},
        }

        telemetry = {
            "provider_label": PROVIDER_LABEL,
            "locked_param_hash": self.param_hash,
            "declared_locked_param_hash": self.declared_hash,
            "computed_locked_param_hash": self.computed_hash,
            "hash_verified": bool(self.declared_hash is None or self.declared_hash == self.computed_hash),
            "state_dimension": 9,
            "dynamic_time_model": True,
            "engine": "UnifiedGKSLv2",
            "run_id": self.run_ctx.get("run_id"),
            "window": self.run_ctx.get("window"),
            "gate_acceptance_by_setting": {sp: float(probs[sp]["gate_acceptance"]) for sp in ["00", "01", "10", "11"]},
            "no_target_run_fit": bool(self.params.get("no_target_run_fit", False)),
            "no_observed_probability_injection": True,
        }

        return {
            "P_pp": {sp: float(probs[sp]["P_pp"]) for sp in ["00", "01", "10", "11"]},
            "P_pm": {sp: float(probs[sp]["P_pm"]) for sp in ["00", "01", "10", "11"]},
            "P_mp": {sp: float(probs[sp]["P_mp"]) for sp in ["00", "01", "10", "11"]},
            "P_mm": {sp: float(probs[sp]["P_mm"]) for sp in ["00", "01", "10", "11"]},
            "P_p0": {sp: float(probs[sp]["P_p0"]) for sp in ["00", "01", "10", "11"]},
            "P_m0": {sp: float(probs[sp]["P_m0"]) for sp in ["00", "01", "10", "11"]},
            "P_0p": {sp: float(probs[sp]["P_0p"]) for sp in ["00", "01", "10", "11"]},
            "P_0m": {sp: float(probs[sp]["P_0m"]) for sp in ["00", "01", "10", "11"]},
            "P_00": {sp: float(probs[sp]["P_00"]) for sp in ["00", "01", "10", "11"]},
            "P_coinc_acc": {sp: float(probs[sp]["P_coinc_acc"]) for sp in ["00", "01", "10", "11"]},
            "gate_acceptance": {sp: float(probs[sp]["gate_acceptance"]) for sp in ["00", "01", "10", "11"]},
            "E_model_cond": {sp: float(probs[sp].get("E_cond_obs", np.nan)) for sp in ["00", "01", "10", "11"]},
            "J_model_prob": float(j_prob),
            "J_model_count": float(j_count),
            "S_model_cond": float(s_model),
            "__state_audit__": state_audit,
            "__telemetry__": telemetry,
            "__provider_label__": PROVIDER_LABEL,
        }


def compare_with_standalone(run_ctx: Mapping[str, Any], params: Optional[Mapping[str, Any]] = None) -> Dict[str, Any]:
    adapter = EntanglementUnifiedAdapter(run_ctx, params)
    via_adapter = adapter.compute_bell_probabilities()
    standalone = ent.compute_entanglement_bell_probabilities(run_ctx, params)

    keys_scalar = ["J_model_prob", "J_model_count", "S_model_cond"]
    keys_map = ["P_pp", "P_pm", "P_mp", "P_mm", "P_p0", "P_m0", "P_0p", "P_0m", "P_00", "P_coinc_acc", "gate_acceptance", "E_model_cond"]

    diff_scalars = {}
    max_abs_diff = 0.0
    for key in keys_scalar:
        a = float(via_adapter[key])
        b = float(standalone[key])
        if math.isnan(a) and math.isnan(b):
            diff = float("nan")
        else:
            diff = abs(a - b)
            max_abs_diff = max(max_abs_diff, 0.0 if math.isnan(diff) else diff)
        diff_scalars[key] = diff

    diff_maps = {}
    for key in keys_map:
        diff_maps[key] = {}
        for sp in ["00", "01", "10", "11"]:
            a = float(via_adapter[key][sp])
            b = float(standalone[key][sp])
            if math.isnan(a) and math.isnan(b):
                diff = float("nan")
            else:
                diff = abs(a - b)
                max_abs_diff = max(max_abs_diff, 0.0 if math.isnan(diff) else diff)
            diff_maps[key][sp] = diff

    return {
        "adapter_provider": via_adapter["__provider_label__"],
        "standalone_provider": standalone["__provider_label__"],
        "max_abs_diff": float(max_abs_diff),
        "scalar_abs_diffs": diff_scalars,
        "map_abs_diffs": diff_maps,
        "adapter_summary": {
            "J_model_prob": via_adapter["J_model_prob"],
            "J_model_count": via_adapter["J_model_count"],
            "S_model_cond": via_adapter["S_model_cond"],
            "gate_acceptance": via_adapter["gate_acceptance"],
        },
        "standalone_summary": {
            "J_model_prob": standalone["J_model_prob"],
            "J_model_count": standalone["J_model_count"],
            "S_model_cond": standalone["S_model_cond"],
            "gate_acceptance": standalone["gate_acceptance"],
        },
    }


def load_json(path: Optional[str]) -> Dict[str, Any]:
    if not path:
        return {}
    return json.loads(Path(path).read_text(encoding="utf-8"))


def main() -> None:
    ap = argparse.ArgumentParser(description="Entanglement 9x9 sector adapter for UnifiedGKSLv2")
    ap.add_argument("--run_ctx_json", help="Path to run_ctx JSON file")
    ap.add_argument("--params_json", help="Path to params JSON file")
    ap.add_argument("--out_json", help="Write adapter Bell output JSON here")
    ap.add_argument("--compare_out_json", help="Write comparison-vs-standalone JSON here")
    ap.add_argument("--print_summary", action="store_true", help="Print compact summary to stdout")
    args = ap.parse_args()

    run_ctx = load_json(args.run_ctx_json)
    params = load_json(args.params_json)

    adapter = EntanglementUnifiedAdapter(run_ctx, params)
    result = adapter.compute_bell_probabilities()
    compare = compare_with_standalone(run_ctx, params)

    if args.out_json:
        out_path = Path(args.out_json)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(_jsonable(result), indent=2), encoding="utf-8")

    if args.compare_out_json:
        cmp_path = Path(args.compare_out_json)
        cmp_path.parent.mkdir(parents=True, exist_ok=True)
        cmp_path.write_text(json.dumps(_jsonable(compare), indent=2), encoding="utf-8")

    if args.print_summary or not args.out_json:
        summary = {
            "provider": result["__provider_label__"],
            "engine": result["__telemetry__"]["engine"],
            "J_model_prob": result["J_model_prob"],
            "J_model_count": result["J_model_count"],
            "S_model_cond": result["S_model_cond"],
            "locked_param_hash": result["__telemetry__"]["locked_param_hash"],
            "state_dimension": result["__telemetry__"]["state_dimension"],
            "dynamic_time_model": result["__telemetry__"]["dynamic_time_model"],
            "gate_acceptance": result["gate_acceptance"],
            "compare_max_abs_diff": compare["max_abs_diff"],
        }
        print(json.dumps(_jsonable(summary), indent=2))


if __name__ == "__main__":
    main()
