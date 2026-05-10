from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np


def _c128(a):
    return np.asarray(a, dtype=np.complex128)


def _hermitize(a):
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def _shift_state(x, dx_dL, eps):
    class _Shift:
        pass

    xs = _Shift()
    xs.q = float(getattr(x, "q", 0.0) + eps * float(dx_dL[0]))
    xs.p = float(getattr(x, "p", 0.0) + eps * float(dx_dL[1]))
    xs.phi_lock = float(getattr(x, "phi_lock", 0.0) + eps * float(dx_dL[2]))
    xs.chi_eb = float(getattr(x, "chi_eb", 0.0) + eps * float(dx_dL[3]))
    xs.xi_ord = float(getattr(x, "xi_ord", 1.0) + eps * float(dx_dL[4]))
    return xs


def _raw_return_basis(bridge, energy_gev, x):
    modes, kernel = bridge._quadratic_kernel(float(energy_gev), x)
    _D_E, _D_Q, Sigma_E, R_E = bridge._dynamic_blocks(kernel)
    Pi_ret = bridge._return_selector(modes, kernel, float(energy_gev))
    Pi_shadow = bridge._conversion_selector(modes, kernel, float(energy_gev))
    _beta, _A_dis, _C_env, _C_sup, _C_ret, T_ret_raw, T_ret_B_raw, _T_ret, _T_ret_B, _C_dis, _C_shadow, _basis = bridge._disappearance_theorem_object(
        R_E, Sigma_E, Pi_ret, Pi_shadow
    )
    C_raw = _hermitize(T_ret_raw.conj().T @ T_ret_raw)
    T_shadow_raw = _hermitize(R_E @ Pi_shadow @ R_E)
    C_shadow_raw = _hermitize(T_shadow_raw.conj().T @ T_shadow_raw)
    _vals, basis = bridge._disappearance_intrinsic_basis(C_raw, T_ret_B_raw, C_shadow_raw)
    return _c128(basis)


def _align_to_reference(basis, reference):
    out = _c128(basis.copy())
    ref = _c128(reference)
    for i in range(out.shape[1]):
        ov = complex(np.vdot(ref[:, i], out[:, i]))
        if abs(ov) > 1.0e-12:
            out[:, i] *= np.exp(-1j * np.angle(ov))
        if np.real(np.vdot(ref[:, i], out[:, i])) < 0.0:
            out[:, i] *= -1.0
    return out


def _raw_frame_connection(bridge, energy_gev, _L_km, x, dx_dL):
    eps = 1.0e-3
    basis0 = _raw_return_basis(bridge, energy_gev, x)
    basis_p = _align_to_reference(_raw_return_basis(bridge, energy_gev, _shift_state(x, dx_dL, +eps)), basis0)
    basis_m = _align_to_reference(_raw_return_basis(bridge, energy_gev, _shift_state(x, dx_dL, -eps)), basis0)
    dbasis = (basis_p - basis_m) / max(2.0 * eps, 1.0e-12)
    A = 1j * (basis0.conj().T @ dbasis)
    return _hermitize(A - np.trace(A) / 3.0 * np.eye(3, dtype=np.complex128))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bridge-dir", required=True)
    ap.add_argument("--out-json", required=True)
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

    profile_map, _, exact_bridge = clean_observable_profile_and_bridge_for_geometry(
        geometry,
        dm31_ref_eV2=2.5e-3,
        matter_density_gcc=matter_density,
        electron_fraction=ye,
        transport_mode="strict_cycle",
        k_common_scale=1.0,
        aux_v2_scale=1.0,
    )
    profile = observable_profile_from_mapping(profile_map)
    matter = MatterProfile(density_gcc=matter_density, electron_fraction=ye, is_antinu=bool(geometry.is_antinu))
    cfg_sm = clean_config_from_profile(profile, osc=osc, matter=matter, baseline_km=float(geometry.baseline_km), exact_bridge=None)
    cfg_sm.g2 = cfg_sm.g3 = cfg_sm.g5 = cfg_sm.g7 = cfg_sm.g8 = 0.0
    cfg_sm.gamma3_0 = cfg_sm.gamma8_0 = cfg_sm.gamma3_p2 = cfg_sm.gamma3_xi = cfg_sm.gamma8_chi2 = 0.0
    cfg_sm.a2_conn = cfg_sm.a5_conn = cfg_sm.a8_conn = 0.0
    cfg_sm.density_mode = "gksl"
    env_sm = closure_environment_from_observable_profile(observable_profile_from_mapping({}), baseline_km=float(geometry.baseline_km))
    env_geo = closure_environment_from_observable_profile(profile, baseline_km=float(geometry.baseline_km))
    x0 = initial_substrate_from_observable_profile(profile)
    rho0 = pure_flavor_density(1)
    l_grid = np.linspace(0.0, float(geometry.baseline_km), 7, dtype=float)
    energies = (1.35, 1.95, 2.125, 2.75)

    original_connection = exact_bridge.connection
    out = {}
    for label in ("full", "raw_frame_connection"):
        if label == "raw_frame_connection":
            exact_bridge.connection = lambda energy_gev, L_km, x, dx_dL: _raw_frame_connection(exact_bridge, energy_gev, L_km, x, dx_dL)
        else:
            exact_bridge.connection = original_connection
        cfg_geo = clean_config_from_profile(profile, osc=osc, matter=matter, baseline_km=float(geometry.baseline_km), exact_bridge=exact_bridge)
        cfg_geo.density_mode = "non_markovian_raw_operator_exact_history"
        rows = []
        for energy in energies:
            res_sm = propagate_weak_closure(energy_gev=float(energy), L_grid=l_grid, cfg=cfg_sm, x0=x0, rho0=rho0, env=env_sm)
            res_geo = propagate_weak_closure(energy_gev=float(energy), L_grid=l_grid, cfg=cfg_geo, x0=x0, rho0=rho0, env=env_geo)
            p_sm = float(np.clip(res_sm.probabilities()[-1][1], 0.0, 1.0))
            p_geo = float(np.clip(res_geo.probabilities()[-1][1], 0.0, 1.0))
            rows.append({"E": float(energy), "p_sm": p_sm, "p_geo": p_geo, "ratio": float(p_geo / max(p_sm, 1.0e-12))})
        out[label] = rows
    exact_bridge.connection = original_connection

    out_path = root / args.out_json
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
