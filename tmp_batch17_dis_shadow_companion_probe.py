from __future__ import annotations

import argparse
import json
import math
import sys
import types
from pathlib import Path

import numpy as np


def _c128(a):
    return np.asarray(a, dtype=np.complex128)


def _hermitize(a):
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def _psd_clip(a, *, tol=1.0e-12):
    herm = _hermitize(a)
    vals, vecs = np.linalg.eigh(herm)
    vals = np.clip(vals.real, tol, None)
    return _c128(vecs @ np.diag(vals) @ vecs.conj().T)


def _trace_normalize_psd(a, *, tol=1.0e-12):
    psd = _psd_clip(a, tol=tol)
    tr = max(float(np.trace(psd).real), tol)
    return _c128(psd / tr)


def _patch_dis_shadow(exact_bridge, shadow_kind: str):
    def _disappearance_theorem_object(self, R_E, Sigma_E, Pi_ret, Pi_shadow):
        beta, A_dis, C_env, C_sup, C_ret = self._disappearance_structural_envelope(R_E, Pi_ret)
        T_ret_raw = _hermitize(R_E @ Pi_ret @ R_E)
        T_ret_B_raw = _hermitize(R_E @ Pi_ret @ Sigma_E @ R_E)
        T_ret = _hermitize(A_dis @ T_ret_raw @ A_dis)
        T_ret_B = _hermitize(A_dis @ T_ret_B_raw @ A_dis)
        C_dis = _hermitize(T_ret.conj().T @ T_ret)

        if shadow_kind == "sigma_psd":
            C_shadow = _trace_normalize_psd(_hermitize(Sigma_E.conj().T @ Sigma_E))
        elif shadow_kind == "ret_sigma_psd":
            Sigma_ret = _hermitize(Pi_ret @ Sigma_E @ Pi_ret)
            C_shadow = _trace_normalize_psd(_hermitize(Sigma_ret.conj().T @ Sigma_ret))
        elif shadow_kind == "ret_footprint":
            C_shadow = _trace_normalize_psd(_hermitize(Pi_ret.conj().T @ Pi_ret))
        elif shadow_kind == "transport_secondary_psd":
            C_shadow = _trace_normalize_psd(_hermitize(T_ret_B_raw.conj().T @ T_ret_B_raw))
        elif shadow_kind == "conversion_psd":
            C_shadow = _trace_normalize_psd(_hermitize(Pi_shadow.conj().T @ Pi_shadow))
        else:
            raise ValueError(f"unknown shadow kind: {shadow_kind}")

        _vals, basis_seed = self._disappearance_intrinsic_basis(C_dis, T_ret_B, C_shadow)
        return beta, A_dis, C_env, C_sup, C_ret, T_ret_raw, T_ret_B_raw, T_ret, T_ret_B, C_dis, C_shadow, basis_seed

    exact_bridge._disappearance_theorem_object = types.MethodType(_disappearance_theorem_object, exact_bridge)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bridge-dir", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument(
        "--shadow-kind",
        action="append",
        default=[],
        choices=("sigma_psd", "ret_sigma_psd", "ret_footprint", "transport_secondary_psd", "conversion_psd"),
    )
    args = ap.parse_args()

    root = Path(__file__).resolve().parent
    sys.path.insert(0, str(root / args.bridge_dir))
    sys.path.insert(1, str(root / ".tmp_weak_batch_20260322"))
    sys.path.insert(2, str(root))
    sys.path.insert(3, str(root / "integration_artifacts"))

    from weak_clean_math_hook_v1 import clean_config_from_profile
    from weak_clean_observable_engine_v1 import clean_observable_profile_and_bridge_for_geometry
    from weak_clean_physical_topology_v1 import channel_geometry_from_pack
    from weak_full_closure_core_v1_DROPIN import (
        MatterProfile,
        OscillationParameters,
        closure_environment_from_observable_profile,
        initial_substrate_from_observable_profile,
        observable_profile_from_mapping,
        propagate_weak_closure,
        pure_flavor_density,
    )

    pack = json.loads((root / "nova_channels_official_merged_explicit_v1.json").read_text(encoding="utf-8"))
    channel = next(ch for ch in pack["channels"] if ch["name"] == "NOvA_dis_FHC")
    geometry = channel_geometry_from_pack(pack, channel)
    matter_dict = channel.get("matter", {}) if isinstance(channel.get("matter"), dict) else {}
    matter_density = float(
        matter_dict.get(
            "density_gcm3",
            pack.get("meta", {}).get(
                "matter_density_g_cm3",
                pack.get("meta", {}).get("matter_default", {}).get("density_gcm3", 2.6),
            ),
        )
    )
    ye = float(matter_dict.get("Ye", 0.5))
    osc = OscillationParameters(
        theta12=math.radians(33.44),
        theta13=math.radians(8.57),
        theta23=math.radians(47.8695852386334),
        delta_cp=math.radians(-85.94366926962348),
        dm21=7.53e-5,
        dm31=2.5e-3,
    )

    shadow_kinds = args.shadow_kind or ["sigma_psd", "ret_sigma_psd", "ret_footprint", "transport_secondary_psd", "conversion_psd"]
    energies = (1.25, 1.35, 1.45, 1.95, 2.125, 2.75)
    out = {}
    for shadow_kind in shadow_kinds:
        profile_map, _, exact_bridge = clean_observable_profile_and_bridge_for_geometry(
            geometry,
            dm31_ref_eV2=2.5e-3,
            matter_density_gcc=matter_density,
            electron_fraction=ye,
            transport_mode="strict_cycle",
            k_common_scale=1.0,
            aux_v2_scale=1.0,
        )
        _patch_dis_shadow(exact_bridge, shadow_kind)

        profile = observable_profile_from_mapping(profile_map)
        matter = MatterProfile(density_gcc=matter_density, electron_fraction=ye, is_antinu=bool(geometry.is_antinu))
        cfg_geo = clean_config_from_profile(profile, osc=osc, matter=matter, baseline_km=float(geometry.baseline_km), exact_bridge=exact_bridge)
        cfg_geo.density_mode = "non_markovian_raw_operator_exact_history"
        cfg_sm = clean_config_from_profile(profile, osc=osc, matter=matter, baseline_km=float(geometry.baseline_km), exact_bridge=None)
        cfg_sm.g2 = cfg_sm.g3 = cfg_sm.g5 = cfg_sm.g7 = cfg_sm.g8 = 0.0
        cfg_sm.gamma3_0 = cfg_sm.gamma8_0 = cfg_sm.gamma3_p2 = cfg_sm.gamma3_xi = cfg_sm.gamma8_chi2 = 0.0
        cfg_sm.a2_conn = cfg_sm.a5_conn = cfg_sm.a8_conn = 0.0
        cfg_sm.density_mode = "gksl"
        env_geo = closure_environment_from_observable_profile(profile, baseline_km=float(geometry.baseline_km))
        env_sm = closure_environment_from_observable_profile(observable_profile_from_mapping({}), baseline_km=float(geometry.baseline_km))
        x0 = initial_substrate_from_observable_profile(profile)
        rho0 = pure_flavor_density(1)
        l_grid = np.linspace(0.0, float(geometry.baseline_km), 7, dtype=float)

        rows = []
        for energy in energies:
            res_sm = propagate_weak_closure(energy_gev=float(energy), L_grid=l_grid, cfg=cfg_sm, x0=x0, rho0=rho0, env=env_sm)
            res_geo = propagate_weak_closure(energy_gev=float(energy), L_grid=l_grid, cfg=cfg_geo, x0=x0, rho0=rho0, env=env_geo)
            p_sm = float(np.clip(res_sm.probabilities()[-1][1], 0.0, 1.0))
            p_geo = float(np.clip(res_geo.probabilities()[-1][1], 0.0, 1.0))
            modes, kernel = exact_bridge._quadratic_kernel(float(energy), x0)
            _D_E, _D_Q, Sigma_E, R_E = exact_bridge._dynamic_blocks(kernel)
            Pi_ret = exact_bridge._return_selector(modes, kernel, float(energy))
            Pi_shadow = exact_bridge._conversion_selector(modes, kernel, float(energy))
            _beta, _A_dis, _C_env, _C_sup, _C_ret, T_raw, T_B_raw, T_ret, T_ret_B, C_dis, C_shadow, _basis = exact_bridge._disappearance_theorem_object(
                R_E, Sigma_E, Pi_ret, Pi_shadow
            )
            rows.append(
                {
                    "E": float(energy),
                    "p_sm": p_sm,
                    "p_geo": p_geo,
                    "ratio": float(p_geo / max(p_sm, 1.0e-12)),
                    "T_raw_norm": float(np.linalg.norm(T_raw)),
                    "T_B_raw_norm": float(np.linalg.norm(T_B_raw)),
                    "T_ret_norm": float(np.linalg.norm(T_ret)),
                    "T_ret_B_norm": float(np.linalg.norm(T_ret_B)),
                    "C_dis_norm": float(np.linalg.norm(C_dis)),
                    "C_shadow_norm": float(np.linalg.norm(C_shadow)),
                }
            )
        out[shadow_kind] = rows

    out_path = root / args.out_json
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
