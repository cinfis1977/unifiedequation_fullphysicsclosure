# Weak Adaptive History Budget 2026-03-17

## Scope

This note records the step in which the running weak sampled history-operator
path was lifted from a fixed lag cutoff to an adaptive lag-budget rule.

The updated files are:

- [weak_full_closure_core_v1_DROPIN.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_full_closure_core_v1_DROPIN.py)
- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

Previously the running weak history-operator path used a fixed truncation:

- `max_lags = 32`

That is no longer the only rule.

The running core now computes:

- `adaptive_history_lag_budget_from_spectrum(...)`
- `adaptive_history_lag_budget_from_substrate(...)`

and the exact bridge now exports:

- `history_lag_budget(L, x, dL, min_lags, max_lags, tail_tol)`

So the running sampled history path is no longer structurally tied to a fixed
lag count. It now carries an adaptive truncation rule tied to the resolved
memory scales.

## What this closes

This closes the following sub-circle:

`The current weak sampled history-operator path should not be hard-wired to a fixed lag cutoff; it should carry an adaptive lag budget derived from the resolved memory structure.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the fully general exact non-Markovian kernel/history operator of the uploaded model.`

The current closure is:

- adaptive in lag support,
- still built on the present bridge-resolved memory structure,
- still not the fully general exact uploaded history operator.

## Validation

### Compile

- `python -m py_compile weak_clean_exact_bridge_v1.py weak_full_closure_core_v1_DROPIN.py weak_clean_math_hook_v1.py` passed.

### Representative lag-budget check

At a representative MINOS disappearance bridge point:

- `adaptive_budget = 32`

So the current benchmark regime remains in the same practical short-memory
window, but the running rule is now adaptive rather than structurally fixed.

### End-to-end weak sanity

Low-resolution direct MINOS strict-cycle sanity remained positive:

- `pack = minos_channels_explicit_noosc_v1.json`
- `steps = 6`
- `true_energy_substeps = 1`
- observed:
  - `dchi2 = +0.033`

This completed in about `756 s`.

## Updated honesty boundary

Correct statement:

`Weak now has an adaptive lag-budget rule for the running sampled history-operator path.`

Still incorrect statement:

`Weak now has the fully general exact non-Markovian kernel/history operator of the uploaded model.`
