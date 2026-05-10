# Weak Direct Symbolic Term Family 2026-03-17

## Scope

This note records the step in which the running weak direct symbolic full-graph
generator was lifted into an explicit total quadratic term-family
representation.

The new module is:

- [weak_uploaded_hsub_direct_symbolic_term_family_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_direct_symbolic_term_family_v1.py)

and it now feeds:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The running weak path now has, on top of the direct symbolic full-graph
generator, an explicit total Hermitian quadratic term family for:

- `M_full`,
- `Gamma_full`,
- `B_full`,
- `K_full`.

This is not yet the theorem-level uploaded `H_sub` term family, but it is a
real explicit term inventory for the current running direct symbolic weak path.

## What this closes

This closes the following claim:

`The current direct symbolic running weak full-graph path should also exist as an explicit total quadratic term family, not only as directly generated matrices.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the literal symbolic Hessian term family of the complete uploaded substrate Hamiltonian.`

The current closure is:

- direct-symbolic,
- term-family explicit,
- running-path faithful,

but still not the theorem-level literal uploaded `H_sub` term family.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_direct_symbolic_term_family_v1.py weak_clean_exact_bridge_v1.py` passed.

### Reconstruction against direct symbolic generator

The new term-family path reconstructs the previous direct symbolic path very
closely:

- `max full/reduced diff = 4.5974196057577075e-06`

Observed term counts in the tested snapshot:

- `M_terms`: `188` diagonal, `555` off-diagonal
- `K_terms`: `188` diagonal, `5775` off-diagonal

The running reduced weak blocks are preserved.

### End-to-end weak sanity

- MINOS direct strict-cycle check remained `dchi2 = +0.036`

The full NOvA low-resolution rerun was not repeated in this turn because the
running reduced blocks are already preserved by construction at the direct
symbolic path level.

## Cost

The MINOS direct strict-cycle sanity completed in about `539 s`.

## Updated honesty boundary

Correct statement:

`Weak now has an explicit total quadratic term family for the current running direct symbolic full-graph path.`

Still incorrect statement:

`Weak now has the theorem-level literal uploaded H_sub term family on the complete substrate graph.`
