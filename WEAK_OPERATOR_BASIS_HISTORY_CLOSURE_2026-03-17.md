# Weak Operator-Basis History Closure 2026-03-17

## Scope

This note records the weak non-Markovian sub-circle closure that moves the
running history-operator path beyond the fixed `{lambda_3, lambda_8}` basis.

## Problem

The earlier running weak history path used:

- scalar `gamma3/gamma8`
- scalar sampled history weights for `lambda_3` and `lambda_8`

This was already more literal than GKSL, but it still treated the dissipative
history in a fixed diagonal basis even though the bridge produces a nontrivial
`2 x 2` memory correlation matrix in the `{lambda_3, lambda_8}` sector.

So a real sub-circle remained open under top-level open circle `2`:

- current history closure class existed
- but the dissipative memory basis was still too compressed

## Fix

The bridge now exposes mixed memory eigenmodes:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

New objects:

- `memory_operator_modes(...)`
- `memory_operator_history(...)`
- `operator_history_lag_budget(...)`

These are built from:

- the full `2 x 2` weak memory correlation matrix `C`
- the corresponding `tau_num` matrix
- eigenmode coefficients in the `{lambda_3, lambda_8}` basis

The running core now supports:

- `density_mode = "non_markovian_operator_history"`

in:

- [weak_full_closure_core_v1_DROPIN.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_full_closure_core_v1_DROPIN.py)

and the clean weak hook now defaults to that mode:

- [weak_clean_math_hook_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_math_hook_v1.py)

## Meaning

The running weak history path no longer assumes the dissipative memory is
already diagonal in the fixed `lambda_3/lambda_8` basis.

Instead, it now evolves sampled history contributions in the bridge-derived
memory eigenbasis

$$
L_r = c_{3r}\lambda_3 + c_{8r}\lambda_8.
$$

This is a more literal operator-history closure than the earlier fixed-basis
history path.

## Validation

Representative MINOS disappearance bridge point:

- operator-mode gammas:
  - `4.3132662596739184e-19`
  - `2.913783945287367e-21`
- operator-mode taus:
  - `2.0553862456787104e-05`
  - `6.45947260840072e-08`
- operator coefficients:
  - mode 1: `(c3, c8) = (0.8688507415373261, -0.49507412468239387)`
  - mode 2: `(c3, c8) = (0.49507412468239387, 0.8688507415373261)`
- adaptive lag budget: `32`

In the current benchmark regime this still resolves to a short-memory limit,
so the history weights themselves collapse to zero at that point. That is not a
failure of the operator-basis closure; it is a statement about the extracted
memory scales.

## Benchmark sanity

Low-resolution direct MINOS sanity after switching the clean hook default to
operator-basis history remained positive:

- pack: `minos_channels_explicit_noosc_v1.json`
- `steps = 6`
- `true_energy_substeps = 1`
- `aux_v2_scale = 1.5`
- `dchi2 = +0.033`

## Honest status

This closes a real weak non-Markovian sub-circle:

- running weak history closure is now operator-basis aware rather than fixed to
  the hard-coded `{lambda_3, lambda_8}` basis

It still does **not** close top-level open circle `2`.

What remains open above it is:

- a fully general exact uploaded memory-kernel/history-operator realization
  beyond the current bridge-derived finite operator-history closure class

