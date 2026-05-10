
from __future__ import annotations
import argparse, json, math, sys, time
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parent
tmp = root / '.tmp_weak_batch_20260322'
sys.path.insert(0, str(tmp))
sys.path.insert(1, str(root))
sys.path.insert(0, str(root / 'integration_artifacts'))

from nova_mastereq_forward_kernel_BREATH_THREAD_fixedbyclaude import chi2_gauss_loose, shift_bins
from weak_clean_physical_topology_v1 import channel_geometry_from_pack
from weak_clean_observable_engine_v1 import clean_observable_profile_and_bridge_for_geometry
from weak_clean_math_hook_v1 import clean_config_from_profile
from weak_full_closure_core_v1_DROPIN import MatterProfile, OscillationParameters, closure_environment_from_observable_profile, initial_substrate_from_observable_profile, observable_profile_from_mapping, propagate_weak_closure, pure_flavor_density
from weak_closure_native_pack_runner_v2 import _explicit_noosc_from_channel


class BridgeAblation:
    def __init__(self, base, disable: set[str]):
        self._base = base
        self._disable = set(disable)

    def __getattr__(self, name):
        return getattr(self._base, name)

    def h_geo(self, energy_gev: float, L_km: float, x):
        if 'hgeo' in self._disable:
            return np.zeros((3, 3), dtype=np.complex128)
        return self._base.h_geo(energy_gev, L_km, x)

    def connection(self, energy_gev: float, L_km: float, x, dx_dL):
        if 'connection' in self._disable:
            return np.zeros((3, 3), dtype=np.complex128)
        return self._base.connection(energy_gev, L_km, x, dx_dL)

    def decoherence_rates(self, L_km: float, x):
        if 'decoherence' in self._disable:
            return 0.0, 0.0
        return self._base.decoherence_rates(L_km, x)

    def memory_raw_operator_exact_history(self, L_km: float, x, dL: float, max_lags: int):
        gamma_inst, weights, ops = self._base.memory_raw_operator_exact_history(L_km, x, dL, max_lags)
        if 'history' in self._disable:
            gamma_inst = np.zeros_like(np.asarray(gamma_inst, dtype=np.complex128))
            weights = np.zeros_like(np.asarray(weights, dtype=np.complex128))
        return gamma_inst, weights, ops

    def raw_operator_exact_history_lag_budget(self, L_km: float, x, dL: float, min_lags: int, max_lags: int, tail_tol: float):
        if 'history' in self._disable:
            return int(min_lags)
        return self._base.raw_operator_exact_history_lag_budget(L_km, x, dL, min_lags, max_lags, tail_tol)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument('--disable', default='')
    ap.add_argument('--out-json', required=True)
    ap.add_argument('--steps', type=int, default=6)
    args = ap.parse_args()

    disable = {x.strip().lower() for x in str(args.disable).split(',') if x.strip()}
    pack = json.loads((root / 'nova_channels_official_merged_explicit_v1.json').read_text(encoding='utf-8'))
    channel = next(ch for ch in pack['channels'] if ch['name'] == 'NOvA_dis_RHC')
    geometry = channel_geometry_from_pack(pack, channel)
    matter_dict = channel.get('matter', {}) if isinstance(channel.get('matter'), dict) else {}
    matter_density = float(matter_dict.get('density_gcm3', pack.get('meta', {}).get('matter_default', {}).get('density_gcm3', 2.8)))
    ye = float(matter_dict.get('Ye', 0.5))

    osc = OscillationParameters(
        theta12=math.radians(33.44),
        theta13=math.radians(8.57),
        theta23=math.radians(47.8695852386334),
        delta_cp=math.radians(-85.94366926962348),
        dm21=7.53e-5,
        dm31=2.5e-3,
    )

    profile_map, diagnostics, exact_bridge = clean_observable_profile_and_bridge_for_geometry(
        geometry,
        dm31_ref_eV2=2.5e-3,
        matter_density_gcc=matter_density,
        electron_fraction=ye,
        transport_mode='strict_cycle',
        k_common_scale=1.0,
        aux_v2_scale=1.0,
    )
    bridge = BridgeAblation(exact_bridge, disable)
    profile = observable_profile_from_mapping(profile_map)
    matter = MatterProfile(density_gcc=matter_density, electron_fraction=ye, is_antinu=bool(geometry.is_antinu))
    cfg_geo = clean_config_from_profile(profile, osc=osc, matter=matter, baseline_km=float(geometry.baseline_km), exact_bridge=bridge)
    cfg_geo.density_mode = 'non_markovian_raw_operator_exact_history'
    cfg_sm = clean_config_from_profile(profile, osc=osc, matter=matter, baseline_km=float(geometry.baseline_km), exact_bridge=None)
    cfg_sm.g2 = cfg_sm.g3 = cfg_sm.g5 = cfg_sm.g7 = cfg_sm.g8 = 0.0
    cfg_sm.gamma3_0 = cfg_sm.gamma8_0 = cfg_sm.gamma3_p2 = cfg_sm.gamma3_xi = cfg_sm.gamma8_chi2 = 0.0
    cfg_sm.a2_conn = cfg_sm.a5_conn = cfg_sm.a8_conn = 0.0
    cfg_sm.density_mode = 'gksl'

    env_geo = closure_environment_from_observable_profile(profile, baseline_km=float(geometry.baseline_km))
    env_sm = closure_environment_from_observable_profile(observable_profile_from_mapping({}), baseline_km=float(geometry.baseline_km))
    x0 = initial_substrate_from_observable_profile(profile)
    rho0 = pure_flavor_density(1)

    bins = channel['bins']
    e_lo = np.asarray(bins['E_lo'], dtype=float)
    e_hi = np.asarray(bins['E_hi'], dtype=float)
    e_ctr = np.asarray(bins['E_ctr'], dtype=float)
    obs = np.asarray(bins['N_obs'], dtype=float)
    bkg_sm = np.asarray(bins['N_bkg_sm'], dtype=float)
    n_noosc = _explicit_noosc_from_channel(channel, E_lo=e_lo, E_hi=e_hi)

    p_sm = np.zeros_like(e_ctr)
    p_geo = np.zeros_like(e_ctr)
    start = time.perf_counter()
    for i in range(len(e_lo)):
        energy = 0.5 * (float(e_lo[i]) + float(e_hi[i]))
        l_grid = np.linspace(0.0, float(geometry.baseline_km), int(args.steps) + 1, dtype=float)
        res_sm = propagate_weak_closure(energy_gev=float(energy), L_grid=l_grid, cfg=cfg_sm, x0=x0, rho0=rho0, env=env_sm)
        res_geo = propagate_weak_closure(energy_gev=float(energy), L_grid=l_grid, cfg=cfg_geo, x0=x0, rho0=rho0, env=env_geo)
        p_sm[i] = float(np.clip(res_sm.probabilities()[-1][1], 0.0, 1.0))
        p_geo[i] = float(np.clip(res_geo.probabilities()[-1][1], 0.0, 1.0))
        print(f"disable={sorted(disable)} bin={i+1}/{len(e_lo)} elapsed_sec={time.perf_counter()-start:.3f}", flush=True)

    pred_sm = shift_bins(n_noosc * p_sm + bkg_sm, 0)
    pred_geo = shift_bins(n_noosc * p_geo + bkg_sm, 0)
    chi_sm = float(chi2_gauss_loose(obs, pred_sm, systfrac=0.0, sigma_floor=0.0))
    chi_geo = float(chi2_gauss_loose(obs, pred_geo, systfrac=0.0, sigma_floor=0.0))
    dchi2 = float(chi_sm - chi_geo)
    payload = {
        'channel': 'NOvA_dis_RHC',
        'disable': sorted(disable),
        'chi_sm': chi_sm,
        'chi_geo': chi_geo,
        'dchi2': dchi2,
        'elapsed_sec': float(time.perf_counter() - start),
    }
    out = Path(args.out_json)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2), encoding='utf-8')
    print(f"DCHI2 {dchi2}")
    print(f"WROTE {out}")
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
