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


def _top_eigs(a, n=3):
    vals = np.linalg.eigvalsh(_hermitize(a)).real
    vals = np.sort(vals)[::-1]
    return [float(x) for x in vals[:n]]


def _patch_sigma_branch_with_shadow(exact_bridge, shadow_kind: str):
    def _appearance_theorem_object(self, modes, R_E, Sigma_E, Pi_conv, Pi_shadow):
        plus, minus = self._conversion_branch_support(modes)
        s_plus = np.diag(np.sqrt(np.clip(plus, 0.0, None))).astype(np.complex128)
        s_minus = np.diag(np.sqrt(np.clip(minus, 0.0, None))).astype(np.complex128)
        Sigma_branch = _hermitize(s_plus @ Sigma_E @ s_minus + s_minus @ Sigma_E @ s_plus)
        beta, A_app, C_env, _C_basis_env, C_sup, C_conv = self._appearance_structural_envelope(modes, R_E, Sigma_branch)
        T_conv_raw = _hermitize(R_E @ Sigma_branch @ R_E)
        T_conv_B_raw = _hermitize(R_E @ Sigma_branch @ Sigma_E @ R_E)
        T_conv = _hermitize(A_app @ T_conv_raw @ A_app)
        T_conv_B = _hermitize(A_app @ T_conv_B_raw @ A_app)
        C_app = _hermitize(T_conv.conj().T @ T_conv)

        if shadow_kind == "zero":
            C_shadow = np.eye(self.edge_dim, dtype=np.complex128) * 1.0e-12
        elif shadow_kind == "primary_psd":
            C_shadow = _trace_normalize_psd(_hermitize(Sigma_branch.conj().T @ Sigma_branch))
        elif shadow_kind == "support_psd":
            C_shadow = _trace_normalize_psd(C_sup)
        elif shadow_kind == "branch_balance":
            balance = np.diag(np.asarray(plus - minus, dtype=float)).astype(np.complex128)
            C_shadow = _trace_normalize_psd(_hermitize(balance.conj().T @ balance))
        elif shadow_kind == "selector_footprint":
            C_shadow = _trace_normalize_psd(_hermitize(Pi_conv.conj().T @ Pi_conv))
        elif shadow_kind == "sigma_diag":
            Sigma_diag = _hermitize(s_plus @ Sigma_E @ s_plus + s_minus @ Sigma_E @ s_minus)
            C_shadow = _trace_normalize_psd(_hermitize(Sigma_diag.conj().T @ Sigma_diag))
        else:
            raise ValueError(f"unknown shadow kind: {shadow_kind}")

        _vals, basis_seed = self._appearance_intrinsic_basis(C_app, T_conv_B, C_shadow)
        return beta, A_app, C_env, C_sup, C_conv, T_conv_raw, T_conv_B_raw, T_conv, T_conv_B, C_app, C_shadow, basis_seed

    exact_bridge._appearance_theorem_object = types.MethodType(_appearance_theorem_object, exact_bridge)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bridge-dir", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument(
        "--shadow-kind",
        action="append",
        default=[],
        choices=("zero", "primary_psd", "support_psd", "branch_balance", "selector_footprint", "sigma_diag"),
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
    channel = next(ch for ch in pack["channels"] if ch["name"] == "NOvA_app_FHC")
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
    shadow_kinds = args.shadow_kind or ["zero", "primary_psd", "support_psd", "branch_balance", "selector_footprint", "sigma_diag"]
    energies = (2.25, 4.75, 5.0, 12.928571428571429, 14.357142857142858, 18.357142857142858)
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
        _patch_sigma_branch_with_shadow(exact_bridge, shadow_kind)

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
            p_sm = float(np.clip(res_sm.probabilities()[-1][0], 0.0, 1.0))
            p_geo = float(np.clip(res_geo.probabilities()[-1][0], 0.0, 1.0))

            modes, kernel = exact_bridge._quadratic_kernel(float(energy), x0)
            _D_E, _D_Q, Sigma_E, R_E = exact_bridge._dynamic_blocks(kernel)
            Pi_conv = exact_bridge._conversion_selector(modes, kernel, float(energy))
            Pi_shadow = exact_bridge._return_selector(modes, kernel, float(energy))
            beta, _A_app, _C_env, _C_sup, _C_conv, _T_raw, _T_B_raw, T_conv, T_conv_B, C_app, C_shadow, _basis = exact_bridge._appearance_theorem_object(
                modes, R_E, Sigma_E, Pi_conv, Pi_shadow
            )
            rows.append(
                {
                    "E": float(energy),
                    "p_sm": p_sm,
                    "p_geo": p_geo,
                    "ratio": float(p_geo / max(p_sm, 1.0e-12)),
                    "beta": float(beta),
                    "T_primary_norm": float(np.linalg.norm(T_conv)),
                    "T_secondary_norm": float(np.linalg.norm(T_conv_B)),
                    "C_app_top_eigs": _top_eigs(C_app),
                    "C_shadow_top_eigs": _top_eigs(C_shadow),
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
