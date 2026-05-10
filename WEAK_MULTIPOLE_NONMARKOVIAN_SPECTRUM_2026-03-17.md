# Weak Multipole Non-Markovian Spectrum 2026-03-17

## Scope

This note records the step in which the running weak non-Markovian closure was
lifted from a fixed two-pole spectrum to a bridge-resolved arbitrary multipole
spectrum over the current active-band nodes.

The updated files are:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)
- [weak_full_closure_core_v1_DROPIN.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_full_closure_core_v1_DROPIN.py)
- [weak_clean_math_hook_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_math_hook_v1.py)

## What changed

The exact weak bridge no longer exports only:

- one effective memory time, or
- a fixed two-pole memory spectrum.

It now exports an arbitrary multipole memory spectrum constructed from:

- active-band node sampling,
- `delta`-channel memory components,
- `lambda`-channel memory components.

So the running spectrum size is now determined by the bridge itself rather than
being fixed in advance.

The running weak core now treats:

- `density_mode = "non_markovian_multipole"`

as the generic multiexponential memory class. The older
`non_markovian_biexponential` name is still accepted as an alias.

## What this closes

This closes the following claim:

`The running weak non-Markovian closure should support an arbitrary bridge-resolved multipole spectrum, not only a fixed two-pole memory spectrum.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the fully general exact non-Markovian kernel realization.`

The current closure is:

- bridge-resolved,
- arbitrary finite multipole spectrum,
- still an exponential-memory closure class rather than a fully general history
  operator.

## Validation

### Compile

- `python -m py_compile weak_clean_exact_bridge_v1.py weak_full_closure_core_v1_DROPIN.py weak_clean_math_hook_v1.py` passed.

### Spectrum smoke

At a representative disappearance-channel bridge point:

- `len(gamma3 poles) = 5`
- `len(gamma8 poles) = 5`

So the running spectrum is no longer a hardcoded two-pole object.

### End-to-end weak sanity

- MINOS direct strict-cycle check remained `dchi2 = +0.036`

The completed MINOS sanity took about `1027 s`.

## Updated honesty boundary

Correct statement:

`Weak now has a running bridge-resolved arbitrary multipole non-Markovian spectrum.`

Still incorrect statement:

`Weak now has the fully general exact non-Markovian kernel realization.`
