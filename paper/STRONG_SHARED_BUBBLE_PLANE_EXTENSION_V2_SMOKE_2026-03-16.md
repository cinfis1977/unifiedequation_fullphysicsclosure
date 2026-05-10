# Strong Shared Bubble-Plane Auxiliary Extension v2 Smoke

Date: 2026-03-16

## Scope

This note records the first code-level transport of the shared bubble-plane
auxiliary `v2` idea from the weak bridge into the strong C1 amplitude core.

Files changed:

- [integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py)
- [strong_amplitude_pack_hepdata_c4.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/strong_amplitude_pack_hepdata_c4.py)
- [run_strong_c5a_paper_run.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/run_strong_c5a_paper_run.py)

The strong core now exposes an optional shared structural knob

- `aux_v2_scale`

which defaults to `0.0` so legacy strong behavior is preserved. When enabled,
the strong source and phase evolution receive a common auxiliary contribution
from the same shared `bubble + plane/order` idea used on the weak side.

## Implementation summary

The strong C1 core remains an amplitude-evolution toy motor, but now includes:

- a collective sheet-like auxiliary response,
- a delayed relock-memory response,
- bounded source renormalization,
- bounded radius modulation,
- and a direct phase-drive contribution to the real eikonal component.

This is not a strong-only bridge patch. It is the first strong-side code
realization of the shared auxiliary structural candidate.

## Smoke runs

Both runs used the same paper-run setup:

- command: [run_strong_c5a_paper_run.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/run_strong_c5a_paper_run.py)
- `A_locked = -0.003`
- real C5A packs
- anti-fallback poison active

### Baseline strong C5A paper run

- `aux_v2_scale = 0.0`
- sigma_tot summary:
  - `chi2.sm = 8812.930016655094`
  - `chi2.geo = 8730.726467730126`
  - `delta = +82.20359092496801`
- rho summary:
  - `chi2.sm = 85.11232535225064`
  - `chi2.geo = 85.16947133854175`
  - `delta = -0.057145986291118334`

Artifacts:

- [sigma_tot_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_auxv2_baseline/sigma_tot_summary.json)
- [rho_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_auxv2_baseline/rho_summary.json)

### Shared auxiliary v2 smoke

- `aux_v2_scale = 1.0`
- sigma_tot summary:
  - `chi2.sm = 3281.8300167363886`
  - `chi2.geo = 3244.504104314601`
  - `delta = +37.32591242178751`
- rho summary:
  - `chi2.sm = 85.00349396371325`
  - `chi2.geo = 85.05677735888433`
  - `delta = -0.053283395171078496`

Artifacts:

- [sigma_tot_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_auxv2_smoke/sigma_tot_summary.json)
- [rho_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_auxv2_smoke/rho_summary.json)
- [paper_run_report.md](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_auxv2_smoke/paper_run_report.md)

## Honest reading

The transport itself works:

- strong code accepts the shared auxiliary parameter,
- real-data paper run completes,
- anti-fallback remains active,
- and the extension has a nontrivial numerical effect.

The immediate effect is mixed:

- `sigma_tot` absolute chi2 drops sharply for both SM and GEO,
- `rho` changes only slightly,
- GEO still stays ahead on `sigma_tot`,
- GEO still stays slightly behind on `rho`.

So the current status is:

- the shared weak foundation **has now been carried into strong code**,
- but only as a first smoke-tested implementation,
- not yet as a validated strong benchmark win.
