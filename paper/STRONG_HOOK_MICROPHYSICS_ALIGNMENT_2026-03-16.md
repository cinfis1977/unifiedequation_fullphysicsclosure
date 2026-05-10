# Strong Hook/Microphysics Alignment to Full-Closure Math

Date: 2026-03-16

## Problem

The paper-facing strong closure note already defines the core full-physics
objects

- `Δt_eff(s,b;k)`
- `Γ_eff(s,b;k)`
- `Ω_eff(s,b;k)`
- `Ψ_lock`
- `J_junc`
- `A_str(s,b;k)`

but the running strong C1 amplitude core did not previously expose those
objects explicitly. It evolved a stable internal eikonal state, but the
microphysical hook was still too compressed: effectively a source profile plus a
real-part coupling.

So the mismatch was:

- `paper math`: explicit split-path transport primitives
- `code`: stable amplitude motor, but without explicit split-path objects

## Alignment applied

Files changed:

- [integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py)
- [strong_amplitude_pack_hepdata_c4.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/strong_amplitude_pack_hepdata_c4.py)
- [run_strong_c5a_paper_run.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/run_strong_c5a_paper_run.py)

The strong core now contains an explicit split-path microphysics layer:

1. effective transport length
   - `ell(t,b)`
2. edge and bulk transport speeds
   - `v_edge(t,b)`
   - `v_bulk(t,b)`
3. timing mismatch
   - `delta_t_eff = ell (1/v_bulk - 1/v_edge)`
4. lock score
   - `psi_lock`
5. junction filter
   - `j_filter`
6. attenuation scale
   - `gamma_eff`
7. phase-slip scale
   - `omega_eff`

These are then used inside the evolution law rather than only being described in
the paper note.

## New code-level hook

The key new internal function is the split microphysics builder:

- `EikonalC1State._split_microphysics(...)`

and its public summary:

- `split_microphysics_summary_from_state(...)`

The eikonal evolution is now fed by

- source profile multiplied by `response_mag = j_filter * psi_lock * exp(-gamma_eff * delta_t_eff)`
- coherent phase drive from `omega_eff * delta_t_eff`

So the strong hook is no longer only

- generic `g(t)`
- generic `kappa_R`

but a derived split-path microphysics layer that matches the paper logic more
closely.

## Real-data smoke

Using the C5A paper-run mode with `A = -0.003`:

Baseline split-microphysics, no auxiliary extension:

- `aux_v2_scale = 0.0`
- sigma_tot:
  - `delta = -68.4061`
- rho:
  - `delta = +2.4694`

Shared auxiliary extension enabled:

- `aux_v2_scale = 1.0`
- sigma_tot:
  - `delta = -60.8219`
- rho:
  - `delta = +2.5525`

Artifacts:

- [sigma_tot_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_splitmicro_baseline/sigma_tot_summary.json)
- [rho_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_splitmicro_baseline/rho_summary.json)
- [sigma_tot_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_splitmicro_auxv2/sigma_tot_summary.json)
- [rho_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_splitmicro_auxv2/rho_summary.json)

## Honest conclusion

This step does not prove the strong closure is correct.

But it does close a real mismatch:

- the strong paper math now has a corresponding explicit code-level hook,
- the code now carries named split-path microphysics primitives,
- and the shared auxiliary extension sits on top of that aligned hook rather than
  on top of an overly compressed toy source.
