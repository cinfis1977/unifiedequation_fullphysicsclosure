# WEAK_RUNNER_SOURCE_AUDIT_v1_DROPIN

Status after uploading the real historical weak runner source:
`nova_mastereq_forward_kernel_BREATH_THREAD_v2.py`

## Strongest conclusions

1. The historical weak runner is **not** a full three-flavor matter-accurate global-fit engine.
   Its own docstring explicitly says it is a **minimal falsification runner**:
   - pack-driven SM baseline
   - kernel-driven controlled modulation

2. The runner-side `dchi2` is computed internally as:
   - build `pred_sm = N_sig_sm + N_bkg_sm`
   - build `pred_geo = N_sig_geo + N_bkg_sm`
   - compute `chi2_SM` and `chi2_GEO` with a loose Gaussian debug chi2
   - report `Delta chi2 = chi2_SM - chi2_GEO`

3. The printed stdout line
   `Delta chi2 = chi2_SM - chi2_GEO = <float>`
   is exactly what the real scorer source parses.

4. The remaining exact blocker for a true paper-style end-to-end run with the real runner is the
   actual pack content:
   - `nova_channels.json`
   - `minos_channels.json`

## Exact pack fields required by the runner

Per pack:
- `meta.baseline_km`

Per channel:
- `name`
- `type` (`appearance` or `disappearance`)
- `is_antinu` (optional bool)
- `baseline_km` (optional override)

Per channel `bins`:
- `E_lo`
- `E_hi`
- `E_ctr`
- `N_obs`
- `N_sig_sm`
- `N_bkg_sm`

Optional for disappearance channels:
- `N_sig_noosc`

## Important semantic warning

Even with the real runner source, a "paper-canonical performance test" would still be testing the
historical **effective falsification path**, not the rebuilt physics-first closure path.
So:
- paper-canonical weak performance
- full-physics weak closure

remain different questions.
