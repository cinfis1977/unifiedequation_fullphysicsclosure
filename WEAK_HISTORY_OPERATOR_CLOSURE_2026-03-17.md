# Weak History Operator Closure 2026-03-17

## Scope

This note records the step in which the running weak non-Markovian closure was
lifted from a finite multipole auxiliary-state realization to a sampled
history-operator path.

The updated files are:

- [weak_full_closure_core_v1_DROPIN.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_full_closure_core_v1_DROPIN.py)
- [weak_clean_math_hook_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_math_hook_v1.py)

## What changed

The running weak core now supports:

- `density_mode = "non_markovian_history_operator"`

This mode constructs a sampled history kernel from the bridge-resolved
multipole memory spectrum and evolves the weak density matrix with an explicit
discrete history operator rather than only with auxiliary exponential-memory
states.

The current implementation:

- separates instantaneous unresolved poles into a GKSL-like current term,
- samples resolved poles into lag weights over a finite history window,
- applies those weights to stored dissipator history.

## What this closes

This closes the following claim:

`The running weak closure should support a sampled history-operator path, not only finite multipole auxiliary states.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the fully general exact uploaded memory kernel as a literal history operator.`

The current closure is:

- a running sampled history-operator class,
- built from the current bridge-resolved multipole spectrum,
- still not the fully general exact uploaded memory kernel/history operator.

## Validation

### Compile

- `python -m py_compile weak_full_closure_core_v1_DROPIN.py weak_clean_math_hook_v1.py weak_clean_exact_bridge_v1.py` passed.

### History-kernel smoke

At a representative disappearance-channel point:

- the history operator path is well-formed,
- but all resolved lag weights collapse to zero at benchmark-scale `dL`,
- leaving only the instantaneous GKSL-limit contribution.

This is an expected resolved-limit outcome given the currently extracted bridge
memory times.

### End-to-end weak sanity

- MINOS direct strict-cycle check remained `dchi2 = +0.036`

The completed MINOS sanity took about `978 s`.

## Updated honesty boundary

Correct statement:

`Weak now has a running sampled history-operator closure class.`

Still incorrect statement:

`Weak now has the fully general exact uploaded memory kernel/history operator.`
