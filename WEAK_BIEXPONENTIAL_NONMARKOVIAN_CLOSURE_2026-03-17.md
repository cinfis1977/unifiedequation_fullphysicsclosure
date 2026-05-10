# Weak Biexponential Non-Markovian Closure 2026-03-17

## Scope

This note records the step in which the running weak non-Markovian numerical
closure was extended from a single exponential-memory auxiliary system to an
exact-bridge-resolved two-pole exponential-memory spectrum.

The updated files are:

- [weak_full_closure_core_v1_DROPIN.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_full_closure_core_v1_DROPIN.py)
- [weak_clean_math_hook_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_math_hook_v1.py)
- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The running weak core now supports:

- `density_mode = "non_markovian_biexponential"`

with:

- two memory poles for the `\lambda_3` channel,
- two memory poles for the `\lambda_8` channel,
- explicit RK4 evolution for the corresponding auxiliary memory fields.

The exact bridge now exports a memory-kernel spectrum rather than only a single
effective memory time:

- `memory_kernel_spectrum(L, x)`

The pole amplitudes are rescaled so that the summed `\gamma_3` and `\gamma_8`
match the current running strict-cycle weak bridge. This preserves the resolved
GKSL limit of the running path.

## What this closes

This closes the following claim:

`The running weak non-Markovian closure should support a multi-pole exact-bridge-resolved memory spectrum, not only a single exponential-memory auxiliary system.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the fully general exact non-Markovian kernel realization.`

The current closure is:

- bridge-resolved,
- two-pole exponential-memory,
- still not an arbitrary exact memory kernel.

## Validation

### Compile

- `python -m py_compile weak_full_closure_core_v1_DROPIN.py weak_clean_math_hook_v1.py weak_clean_exact_bridge_v1.py` passed.

### Spectrum smoke

At a representative disappearance-channel bridge point, the exact bridge now
returns both:

- `memory_kernel_parameters(...)`
- `memory_kernel_spectrum(...)`

and the spectrum is well-formed. In the tested point, the first pole happens to
be zero and the second pole carries the full channel weight, which is allowed.

### End-to-end weak sanity

- MINOS direct strict-cycle check remained `dchi2 = +0.036`

The completed MINOS sanity took about `959 s`.

## Updated honesty boundary

Correct statement:

`Weak now has a running bridge-resolved two-pole non-Markovian closure class.`

Still incorrect statement:

`Weak now has the fully general exact non-Markovian kernel realization.`
