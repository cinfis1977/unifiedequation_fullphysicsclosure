## Strong theorem-localcomplex integration

Date: 2026-03-16

### What was integrated

The theorem-facing strong local-complex drop-in was ported into:

- `integration_artifacts/mastereq/strong_exact_transport_engine_v1.py`
- `strong_amplitude_pack_hepdata_c4.py`
- `run_strong_c5a_paper_run.py`

New explicit mode:

- `exact_transport_v3_theorem_localcomplex`

This mode adds:

- nodal-hat impact basis on the retained `b` grid,
- fully local complex `A_k` coefficients,
- explicit local `rho_field`,
- local `O_k` and `L_k` embedding on the same grid,
- explicit local dissipator field `D_field`,
- `chi_geo(b)` built as a nodewise local-complex sum rather than
  `global coherent factor * normalized support profile`.

### What was not claimed

This integration does not by itself prove final theorem-level sector closure.
It only means the previously open strong-side math loop

`episode -> chi_geo(b,s) -> F(s,t)`

now exists as a runnable mode in the repo.

### Direct benchmark check

Reference point used for direct comparison:

- `A = -0.003`
- `aux_v2_scale = 1.5`

Previous default hybrid exact-transport path:

- `sigma_tot delta = +3.2261730366153643`
- `rho delta = -1.1405003546569787`
- `strong total = +2.0856726819583856`

New theorem-localcomplex path:

- `sigma_tot delta = +16.263922037673183`
- `rho delta = +23.062832905261985`
- `strong total = +39.32675494293517`

Additional direct checks:

- `aux_v2_scale = 0.0`
  - `sigma_tot delta = +15.729716170346364`
  - `rho delta = +21.94610168404506`
  - `strong total = +37.67581785439142`
- `aux_v2_scale = 1.0`
  - `sigma_tot delta = +16.101653002988314`
  - `rho delta = +22.710039650125964`
  - `strong total = +38.81169265311428`

### Current repo truth

- The theorem-localcomplex strong path is now integrated and runnable.
- `run_strong_c5a_paper_run.py` now defaults to `exact_transport_v3_theorem_localcomplex`.
- The new mode is both more model-faithful and stronger on the current strong benchmark point than the previous hybrid exact-transport path.

### Honest boundary

The current implementation still does not prove that every strong paper object is
realized in the most literal possible theorem form. But the specific open loop
that remained around the final local-complex impact realization is no longer
missing on the math side, and it is no longer only a standalone drop-in.

## Stronger falsification audit

An additional grid audit was run over

- `A in {-0.003, -0.002, -0.001, 0.0, +0.001, +0.002, +0.003}`
- `aux_v2_scale in {0.0, 0.5, 1.0, 1.5}`

with the current default theorem-localcomplex mode.

Stable findings:

- `A = 0` gives exactly zero delta everywhere checked.
- the response is sign-odd to very good approximation:
  - negative `A` gives positive benchmark deltas,
  - positive `A` gives negative deltas of nearly the same magnitude.
- the response scales smoothly with `|A|`.
- the gain persists across all tested shared auxiliary scales.

So the current evidence does **not** point to an obvious false-positive caused by
hidden GEO leakage or a trivial sign/boolean bug.

## Remaining honesty boundary after the latest update

The last impact-map loop is now materially narrower than before:

- fully local complex `chi_geo(b)` is explicit,
- local `rho_field`, `O_field`, `L_field`, `H_field`, and `D_field` are explicit,
- the mode is running and benchmark-positive.

The main remaining non-literal step is now upstream rather than in the final
impact map:

- the background strong evolution still comes from the compressed
  `EikonalC1State.advance_to(...)` motor,
- and the local transport states are still lifted from that evolving strong
  state rather than generated from a deeper raw substrate engine.

So the remaining caveat is no longer
`theorem-localcomplex impact closure missing`;
it is now closer to
`the base strong background transport is still compressed`.

## Upstream background recheck

One further step was attempted after the theorem-localcomplex integration:

- new experimental mode:
  - `exact_transport_v4_background_localcomplex`

This mode replaces the old direct `EikonalC1State.advance_to(...)` background
evolution with an explicit transport-episode-derived background field.

At the first reference point

- `A = -0.003`
- `aux_v2_scale = 1.5`

the result became

- `sigma_tot delta = +6.066929097054526`
- `rho delta = -3.3086917851887847`
- strong total `= +2.758237311865741`

So the first upstream literalization was technically viable but initially not
good enough to replace the current theorem-localcomplex default.

The background-anchored recheck then improved that mode substantially.

At the same reference point after the anchored update

- `A = -0.003`
- `aux_v2_scale = 1.5`

the result became

- `sigma_tot delta = +18.569326820928836`
- `rho delta = +0.5563613429358463`
- strong total `= +19.125688163864684`

Additional audit on the anchored `v4` mode:

- `A = 0 -> total = 0.0`
- `A = -0.001 -> total = +6.413327923643344`
- `A = +0.003 -> total = -19.467091429009198`

So the upstream-literalized mode is now both:

- more literal than the previous `v3` default,
- and still benchmark-positive.

Current honest state:

- `exact_transport_v4_background_localcomplex` is now the more literal running
  strong default,
- `exact_transport_v3_theorem_localcomplex` remains available as the stronger
  impact-only benchmark path,
- `exact_transport_v4_background_localcomplex` exists as an experimental
  upstream-closure attempt that is now benchmark-positive after anchoring,
- the remaining strong full-closure gap is no longer “background transport
  missing”, but “raw substrate transport still lifted from the macro eikonal
  state rather than generated by a deeper standalone substrate engine”.
