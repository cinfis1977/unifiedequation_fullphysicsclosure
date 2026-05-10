
from __future__ import annotations
import json, math, sys, time
from pathlib import Path
import numpy as np

root = Path(r"C:\Dropbox\projects\new_master_equation_with_gauga_structure_test_git")
tmp = root / ".tmp_weak_batch_20260322"
sys.path.insert(0, str(tmp))
sys.path.insert(1, str(root))
sys.path.insert(0, str(root / "integration_artifacts"))

from nova_mastereq_forward_kernel_BREATH_THREAD_fixedbyclaude import chi2_gauss_loose, shift_bins
from weak_clean_physical_topology_v1 import channel_geometry_from_pack
from weak_clean_observable_engine_v1 import clean_observable_profile_and_bridge_for_geometry
from weak_clean_math_hook_v1 import clean_config_from_profile
from weak_full_closure_core_v1_DROPIN import MatterProfile, OscillationParameters, closure_environment_from_observable_profile, initial_substrate_from_observable_profile, observable_profile_from_mapping, propagate_weak_closure, pure_flavor_density
from weak_closure_native_pack_runner_v2 import _explicit_noosc_from_channel

pack = json.loads((root / 'nova_channels_official_merged_explicit_v1.json').read_text(encoding='utf-8'))
channel = next(ch for ch in pack['channels'] if ch['name'] == 'NOvA_dis_RHC')
geometry = channel_geometry_from_pack(pack, channel)

osc = OscillationParameters(
    theta12=math.radians(33.44),
    theta13=math.radians(8.57),
    theta23=math.radians(47.8695852386334),
    delta_cp=math.radians(-85.94366926962348),
    dm21=7.53e-5,
    dm31=2.5e-3,
)

matter_dict = channel.get('matter', {}) if isinstance(channel.get('matter'), dict) else {}
matter_density = float(matter_dict.get('density_gcm3', pack.get('meta', {}).get('matter_default', {}).get('density_gcm3', 2.8)))
ye = float(matter_dict.get('Ye', 0.5))
profile_map, diagnostics, exact_bridge = clean_observable_profile_and_bridge_for_geometry(
    geometry,
    dm31_ref_eV2=2.5e-3,
    matter_density_gcc=matter_density,
    electron_fraction=ye,
    transport_mode='strict_cycle',
    k_common_scale=1.0,
    aux_v2_scale=1.0,
)
profile = observable_profile_from_mapping(profile_map)
matter = MatterProfile(density_gcc=matter_density, electron_fraction=ye, is_antinu=bool(geometry.is_antinu))
cfg_geo = clean_config_from_profile(profile, osc=osc, matter=matter, baseline_km=float(geometry.baseline_km), exact_bridge=exact_bridge)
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
rows = []
start = time.perf_counter()
for i in range(len(e_lo)):
    energy = 0.5 * (float(e_lo[i]) + float(e_hi[i]))
    l_grid = np.linspace(0.0, float(geometry.baseline_km), 6 + 1, dtype=float)
    res_sm = propagate_weak_closure(energy_gev=float(energy), L_grid=l_grid, cfg=cfg_sm, x0=x0, rho0=rho0, env=env_sm)
    res_geo = propagate_weak_closure(energy_gev=float(energy), L_grid=l_grid, cfg=cfg_geo, x0=x0, rho0=rho0, env=env_geo)
    p_sm[i] = float(np.clip(res_sm.probabilities()[-1][1], 0.0, 1.0))
    p_geo[i] = float(np.clip(res_geo.probabilities()[-1][1], 0.0, 1.0))
    print(f'bin={i+1}/{len(e_lo)} elapsed_sec={time.perf_counter()-start:.3f}', flush=True)

pred_sm = shift_bins(n_noosc * p_sm + bkg_sm, 0)
pred_geo = shift_bins(n_noosc * p_geo + bkg_sm, 0)
var_sm = np.maximum(pred_sm, 1.0)
var_geo = np.maximum(pred_geo, 1.0)
chi_sm_bins = (obs - pred_sm) ** 2 / var_sm
chi_geo_bins = (obs - pred_geo) ** 2 / var_geo
dchi_bins = chi_sm_bins - chi_geo_bins

for i in range(len(e_ctr)):
    rows.append({
        'bin': int(i+1),
        'E_ctr': float(e_ctr[i]),
        'obs': float(obs[i]),
        'n_noosc': float(n_noosc[i]),
        'bkg_sm': float(bkg_sm[i]),
        'p_sm': float(p_sm[i]),
        'p_geo': float(p_geo[i]),
        'pred_sm': float(pred_sm[i]),
        'pred_geo': float(pred_geo[i]),
        'chi_sm_bin': float(chi_sm_bins[i]),
        'chi_geo_bin': float(chi_geo_bins[i]),
        'dchi2_bin': float(dchi_bins[i]),
        'dp': float(p_geo[i]-p_sm[i]),
        'ratio_p_geo_sm': float(p_geo[i]/p_sm[i]) if p_sm[i] > 0 else None,
    })

rows_sorted = sorted(rows, key=lambda r: r['dchi2_bin'], reverse=True)
payload = {
    'channel': 'NOvA_dis_RHC',
    'chi_sm': float(np.sum(chi_sm_bins)),
    'chi_geo': float(np.sum(chi_geo_bins)),
    'dchi2': float(np.sum(dchi_bins)),
    'top_positive_bins': rows_sorted[:8],
    'top_negative_bins': list(reversed(rows_sorted[-8:])),
    'rows': rows,
}
out = root / 'out' / 'weak_nova_merged_exacthistory_lowres_20260324' / 'NOvA_dis_RHC_antinusignfix_audit.json'
out.write_text(json.dumps(payload, indent=2), encoding='utf-8')
print(f'WROTE {out}')
print(f"TOTAL {payload['dchi2']}")
