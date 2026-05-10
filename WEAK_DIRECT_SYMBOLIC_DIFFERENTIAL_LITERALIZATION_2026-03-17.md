# Weak Direct-Symbolic Differential Literalization 2026-03-17

## Scope

This note records the weak differential-literalization fix that closed a real
sub-circle under top-level open circle `1`.

The issue was not a fake progress loop. Several lower sub-circles had closed,
but a deeper differential mismatch was then exposed by a bridge-level
analytic-vs-centered-finite-difference audit.

## Problem

At a representative MINOS disappearance weak point, the bridge-level analytic
kernel Jacobian matched centered finite difference for `M_E`, `Gamma_E`,
`B_Q`, `K_EQ`, etc., but failed badly for:

- `M_Q`
- `Gamma_Q`
- `K_QQ`

The characteristic mismatch scales were:

- `M_Q ~ 1.1057`
- `Gamma_Q ~ 6.55e-2`
- `K_QQ ~ 3.1124`

This proved that the running analytic differential path was still not literal
all the way through the current direct-symbolic lifted weak kernel.

## Localization

The mismatch was tracked layer by layer:

1. reduced uploaded weak kernel differential: `pass`
2. local coordinate lift differential: `fail`
3. all higher direct-symbolic layers: inherited the same failure

The first broken layer was

- [weak_uploaded_hsub_local_coordinate_lift_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_local_coordinate_lift_v1.py)

Two additional structural issues were also corrected downstream so that the
whole differential chain became literal:

- source-family differential builders now use true differential
  `d_delays/d_locks/d_gates/d_holos`
- primitive/contribution/full-graph differential builders no longer rebuild
  extra-symbolic blocks from nominal values on the differential path

## Fix

The decisive local-lift fix was:

- keep orthogonal-support penalties in the nominal lifted kernel
- remove them from the differential lifted kernel

because those penalties are constant support terms, not differential substrate
responses.

## Validation

Representative `delta`-shift hierarchical audit after the fix:

- reduced kernel:
  - `M_Q ~ 4.57e-11`
  - `Gamma_Q ~ 2.31e-14`
  - `K_QQ ~ 8.46e-14`
- local lift:
  - `M_Q ~ 1.44e-10`
  - `Gamma_Q ~ 2.39e-12`
  - `K_QQ ~ 1.66e-10`
- primitive sector:
  - `M_Q ~ 3.57e-10`
  - `Gamma_Q ~ 7.54e-12`
  - `K_QQ ~ 5.17e-10`

So the earlier `O(1)` mismatch is gone.

Bridge-level analytic-vs-centered-finite-difference check after the fix:

- `M_Q`: `O(1e-10)` to `O(1e-16)` depending on shift
- `Gamma_Q`: `O(1e-12)` to `O(1e-17)`
- `K_QQ`: `O(1e-10)`

This is the correct numerical regime for the current finite graph/lifted weak
engine.

## Benchmark sanity

Low-resolution direct MINOS sanity remained positive after the fix:

- pack: `minos_channels_explicit_noosc_v1.json`
- `steps = 6`
- `true_energy_substeps = 1`
- `aux_v2_scale = 1.5`
- `dchi2 = +0.033`

## Honest status

This closes a real weak sub-circle:

- current direct-symbolic weak differential path is now literal through the
  local lift and extra-symbolic/source-family layers of the running engine

This does **not** close top-level open circle `1`.

What remains open above it is still:

- the complete uploaded full-graph literal symbolic Hessian itself

