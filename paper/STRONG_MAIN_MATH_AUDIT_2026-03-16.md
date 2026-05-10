# Strong Main-Math Audit 2026-03-16

## Scope

This audit rechecked the strong code path against the paper-facing main math in
[paper/strong_sector_full_dynamic_closure_DROPIN.md](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/paper/strong_sector_full_dynamic_closure_DROPIN.md),
starting from the user's concern that the current strong underperformance might
come from a math-to-code mismatch rather than from the model itself.

Files inspected:

- [paper/strong_sector_full_dynamic_closure_DROPIN.md](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/paper/strong_sector_full_dynamic_closure_DROPIN.md)
- [integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py)
- [strong_amplitude_pack_hepdata_c4.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/strong_amplitude_pack_hepdata_c4.py)
- [run_strong_c5a_paper_run.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/run_strong_c5a_paper_run.py)

## Main finding

There was a real code-level bug in the strong split microphysics hook.

The paper contract is that the SM branch is the `geo_A = 0` branch, while the
GEO branch is the same structural model with `geo_A = A_locked`.

However, the running code still used

- `geo_phase = phi0 + omega * (t - t0)`
- `sin(geo_phase + phase_aux)` inside `omega_eff`
- `max(-geo_wave, 0)` inside the lock-misalignment term

even when `geo_A = 0`.

This meant that the nominal SM branch still carried a live geometric phase
driver inside the split-path microphysics. In other words, the SM branch was
not geometrically neutral.

## Fix

The strong core now gates the explicit geometric phase terms by whether the GEO
branch is actually active:

- if `geo_A = 0`, `geo_phase -> 0` and `geo_wave -> 0` inside the split hook
- if `geo_A != 0`, the strong split hook uses the configured geometric phase

File changed:

- [integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py)

This does **not** solve every strong-side math mismatch. The code still does
not implement the paper note in exact theorem-level form: for example, the
explicit `|c_1|`, `delta_geo`, `A_str`, `O_str`, `L_str`, and `chi_geo = W A_str`
chain is still compressed into a stable amplitude-evolution core. But it does
remove a genuine inconsistency in the current hook semantics.

## Numerical consequence

After the fix, the real C5A paper-run mode with `A_locked = -0.003` changes
qualitatively:

- baseline `aux_v2_scale = 0.0`
  - `sigma_tot delta = -511.0108384047344`
  - `rho delta = +546.3364070642745`
  - strong total `= +35.32556865954007`
- shared auxiliary `aux_v2_scale = 1.0`
  - `sigma_tot delta = -513.4743606758129`
  - `rho delta = +545.5791870087332`
  - strong total `= +32.10482633292031`

So the main practical consequence is:

- the earlier conclusion that strong was simply benchmark-negative was no
  longer reliable,
- because the SM branch itself had been contaminated by an unintended geometric
  phase contribution.

## Honest boundary

This audit closes a real code bug, not the full strong foundational question.

What is now stronger:

- the current strong hook is more faithful to the declared SM-vs-GEO contract
- the shared weak foundation now transports into a strong path that is not
  trivially self-contaminating

What remains open:

- exact `c_1 / delta_geo / A_str / chi_geo` realization
- theorem-level `P_s` / `O_str` / `L_str` operator closure
- final strong benchmark judgment after the corrected common-structure scan
