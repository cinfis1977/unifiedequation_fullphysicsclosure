# Weak Direct Symbolic Contribution Term Family 2026-03-17

## Scope

This note records the step in which the running weak direct-symbolic primitive
sector path was lifted one level further into explicit additive contribution
term families.

The new module is:

- [weak_uploaded_hsub_direct_symbolic_contribution_term_family_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_direct_symbolic_contribution_term_family_v1.py)

and it now feeds:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The current running weak direct-symbolic primitive sector path no longer stops
at only:

- local-lifted primitive sectors,
- orth-support remainder,
- extra-symbolic sector contributions.

It now also carries those three pieces as explicit additive contribution term
families:

- `local_lift_terms`
- `orth_support_terms`
- `extra_symbolic_terms`

for the running `M`, `Gamma`, and `K` blocks.

For `B`, the current running path also carries:

- `B_local_lift_matrix`
- `B_orth_support_matrix`
- `B_extra_symbolic_matrix`

because `B` is not faithfully representable as a Hermitian term family alone.

## What this closes

This closes the following claim:

`The current running weak direct-symbolic primitive sector path should be explicitly resolved into additive contribution-level term families, not only into a single merged primitive sector family.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the theorem-level literal uploaded H_sub term family on the complete substrate graph.`

The current closure is:

- contribution-resolved for the current running direct-symbolic finite graph,
- exact at the running full/reduced block level,
- still not the theorem-level literal uploaded `H_sub` term family on the
  complete substrate graph.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_direct_symbolic_contribution_term_family_v1.py weak_clean_exact_bridge_v1.py` passed.

### Exact reconstruction

Against the previous primitive-sector running builder:

- `max full/reduced block diff = 1.25e-16`

So the contribution-resolved builder reconstructs the current running primitive
sector path to machine precision.

Representative contribution counts in the tested snapshot:

- `K local_lift ct diag terms = 24`
- `K orth_support mis diag terms = 86`
- `K extra_symbolic rt offdiag terms = 240`

### End-to-end weak sanity

- MINOS direct strict-cycle check remained `dchi2 = +0.036`

The completed MINOS sanity required the longer rerun and finished in about
`1892 s`.

## Updated honesty boundary

Correct statement:

`Weak now has an additive contribution-resolved term-family layer for the current running direct-symbolic finite-graph path, with exact raw-complex B contribution matrices.`

Still incorrect statement:

`Weak now has the theorem-level literal uploaded H_sub term family on the complete substrate graph.`
