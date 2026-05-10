# Weak Shared Bubble-Plane Auxiliary Extension Test

Date: 2026-03-16

## Scope

This note records the first weak-sector implementation test of the shared
bubble-plane auxiliary manifold proposed in

- [SHARED_BUBBLE_PLANE_AUXILIARY_EXTENSION_v1.md](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/SHARED_BUBBLE_PLANE_AUXILIARY_EXTENSION_v1.md)

The implementation was applied only to the weak clean strict-cycle bridge.
Strong was not modified in this step.

## Code changes

The weak clean bridge was extended so that the auxiliary block is no longer a
3-component effective environment but a 4-component shared manifold:

- `0 -> bubble/breathing`
- `1 -> gate/plane phase`
- `2 -> lock/order`
- `3 -> junction stiffness`

Files changed:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)
- [weak_clean_observable_engine_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_observable_engine_v1.py)
- [weak_clean_pack_runner_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_pack_runner_v1.py)

The new auxiliary block introduces:

- a 4x4 `M_Q`
- a 4x4 `Gamma_Q`
- a 4x4 antisymmetric `B_Q`
- a 4x4 symmetric `K_QQ` with hybrid couplings
- a 4-column `K_EQ`

The extension is still common-structure style: no weak-only channel branch logic
was added.

## Low-resolution direct runs

Settings:

- `--steps 6`
- `--true_energy_substeps 1`
- `--transport_mode strict_cycle`

Official NOvA merged explicit pack:

- `dchi2_NOvA = +0.019`

Explicit MINOS pack:

- `dchi2_MINOS = +0.032`

So the low-resolution reconstructed total is

$$
\mathrm{TOTAL}
=
0.019 + 0.032 - 0.392623
=
-0.341623.
$$

Relative to the prior low-resolution baseline at the same strict-cycle point,
this is a small positive shift.

## Medium-resolution full scorer

Settings:

- `--steps 12`
- `--true_energy_substeps 3`
- `--transport_mode strict_cycle`
- official NOvA merged explicit pack
- explicit MINOS pack
- real T2K frequentist penalty

Observed:

- `dchi2_NOvA = +0.019`
- `dchi2_MINOS = +0.034`
- `T2K penalty = 0.392623`
- `TOTAL = -0.339623`

Reference baseline before this shared auxiliary extension:

- `dchi2_NOvA = +0.007`
- `dchi2_MINOS = +0.032`
- `TOTAL = -0.353623`

So the shared bubble-plane auxiliary extension improves the medium-resolution
strict-cycle benchmark by

$$
\Delta \mathrm{TOTAL}
=
(-0.339623)-(-0.353623)
=
+0.014.
$$

## Higher-resolution direct lock

The full scorer still remains too expensive at this resolution because the
NOvA and MINOS direct runs together exceed the current wall-clock budget.
However, the direct pack components can be locked separately and then combined
with the same external T2K penalty.

Settings:

- `--steps 24`
- `--true_energy_substeps 5`
- `--transport_mode strict_cycle`

Observed direct high-resolution components:

- official NOvA merged explicit pack:
  - elapsed time `~1538.003 s`
  - `dchi2_NOvA = +0.019`
- explicit MINOS pack:
  - elapsed time `~395.191 s`
  - `dchi2_MINOS = +0.036`
- real T2K penalty:
  - `T2K penalty = 0.392623`

So the reconstructed high-resolution benchmark is

$$
\mathrm{TOTAL}
=
0.019 + 0.036 - 0.392623
=
-0.337623.
$$

Compared to the pre-extension strict-cycle high-resolution baseline

$$
-0.352623,
$$

the shared bubble-plane auxiliary extension improves the higher-resolution
benchmark by

$$
\Delta \mathrm{TOTAL}
=
(-0.337623)-(-0.352623)
=
+0.015.
$$

Therefore the present evidence is now:

- low-resolution direct runs: available
- medium-resolution full benchmark: available
- higher-resolution direct benchmark components: available
- higher-resolution sign: still negative, but modestly improved

## Honest conclusion

The shared bubble-plane auxiliary extension is **not inert**.
It gives a real positive shift in the weak strict-cycle benchmark and appears to
increase NOvA leverage slightly.

However, the gain is still small:

- it does not flip the benchmark sign,
- it does not yet move weak strict-cycle into benchmark-positive territory,
- and it therefore does not by itself resolve the remaining weak miss.

So the current best interpretation is:

- the shared bubble-plane direction is physically plausible,
- it has slightly more leverage than a pure common-`k` renormalization,
- it survives higher-resolution checking with nearly the same gain,
- but its first implementation is still not strong enough to close weak.
