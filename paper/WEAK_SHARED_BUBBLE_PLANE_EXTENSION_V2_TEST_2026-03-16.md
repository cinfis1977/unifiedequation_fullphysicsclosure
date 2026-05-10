# Weak Shared Bubble-Plane Auxiliary Extension v2 Test

Date: 2026-03-16

## Scope

This note records the second weak-sector implementation pass of the shared
bubble-plane auxiliary manifold. Relative to the earlier `v1` pass, this
version adds a more dispersive shared auxiliary structure while keeping the
extension substrate-level and non-branch-engineered.

The implementation remains weak-only in code for now, but the auxiliary object
is still written as a shared substrate candidate rather than a weak-specific
patch.

## Structural change

The weak clean strict-cycle bridge now uses a 6-component auxiliary manifold

- `0 -> bubble/breathing local mode`
- `1 -> gate/plane local mode`
- `2 -> lock/order local mode`
- `3 -> junction stiffness local mode`
- `4 -> collective bubble-plane sheet mode`
- `5 -> delayed relock-memory mode`

implemented in

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

The intended physical role is:

- local quartet: keep the original auxiliary support,
- collective sheet mode: add hybrid dispersive phase leverage,
- relock-memory mode: add delayed order support without weak-only channel logic.

After an initial over-coupled attempt drove appearance channels unstable, the
direct edge coupling of the collective modes was reduced while retaining their
internal hybridization. This keeps the extension common-structure style while
avoiding an appearance blow-up.

## Low-resolution direct check

Settings:

- `--steps 6`
- `--true_energy_substeps 1`
- `--transport_mode strict_cycle`

Observed:

- `dchi2_NOvA = +3.014`
- `dchi2_MINOS = +0.032`
- `T2K penalty = 0.392623`

Reconstructed total:

$$
\mathrm{TOTAL}
=
3.014 + 0.032 - 0.392623
=
2.653377.
$$

## Medium-resolution direct benchmark

Settings:

- `--steps 12`
- `--true_energy_substeps 3`
- `--transport_mode strict_cycle`

Observed direct components:

- official merged explicit NOvA:
  - elapsed time `~581.145 s`
  - `dchi2_NOvA = +2.905`
- explicit MINOS:
  - elapsed time `~114.722 s`
  - `dchi2_MINOS = +0.034`
- real T2K penalty:
  - `0.392623`

So the reconstructed medium-resolution benchmark is

$$
\mathrm{TOTAL}
=
2.905 + 0.034 - 0.392623
=
2.546377.
$$

NOvA channel split:

- `NOvA_app_FHC = +3.078`
- `NOvA_app_RHC = -0.183`
- `NOvA_dis_FHC = +0.008`
- `NOvA_dis_RHC = +0.002`

Relative to the previous strict-cycle medium-resolution baseline

$$
-0.353623,
$$

this is a gain of

$$
+2.900.
$$

## Higher-resolution direct benchmark

Settings:

- `--steps 24`
- `--true_energy_substeps 5`
- `--transport_mode strict_cycle`

Observed direct components:

- official merged explicit NOvA:
  - elapsed time `~1693.999 s`
  - `dchi2_NOvA = +2.849`
- explicit MINOS:
  - elapsed time `~363.533 s`
  - `dchi2_MINOS = +0.036`
- real T2K penalty:
  - `0.392623`

So the reconstructed higher-resolution benchmark is

$$
\mathrm{TOTAL}
=
2.849 + 0.036 - 0.392623
=
2.492377.
$$

Relative to the previous strict-cycle higher-resolution baseline

$$
-0.352623,
$$

this is a gain of

$$
+2.845.
$$

## Foundational validation after v2

The foundational validator was rerun after the auxiliary-manifold upgrade.

Files:

- [weak_foundational_form_validation_v1.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_foundational_form_validation_v1.json)
- [WEAK_FOUNDATIONAL_FORM_VALIDATION_2026-03-15.md](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/WEAK_FOUNDATIONAL_FORM_VALIDATION_2026-03-15.md)

Result:

- `internal_consistency = pass`
- `foundational_form_nontriviality = pass`
- `full_physical_structure_closed = no`

So the new auxiliary extension materially changes benchmark leverage without
breaking the previously established internal consistency checks.

## Honest conclusion

This `v2` shared bubble-plane auxiliary extension is the first common-structure
weak extension in this line that produces a strong positive shift rather than a
marginal one.

At the current weak point it yields:

- a large NOvA gain driven mainly by `NOvA_app_FHC`,
- a small but positive MINOS gain,
- survival of the gain at higher resolution,
- and a benchmark-positive reconstructed strict-cycle total.

However, the correct epistemic label is still:

- **shared structural extension candidate**, not final theorem-level closure,
- implemented only on the weak side so far,
- not yet transferred to strong,
- and therefore not yet a full common-substrate confirmation.
