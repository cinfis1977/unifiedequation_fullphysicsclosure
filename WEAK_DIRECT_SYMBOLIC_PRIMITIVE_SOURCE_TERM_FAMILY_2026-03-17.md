# Weak Direct Symbolic Primitive Source Term Family 2026-03-17

## Scope

This note records the step in which the running weak direct-symbolic finite
graph path was lifted one level deeper than the source-resolved matrix layer.

The new module is:

- [weak_uploaded_hsub_direct_symbolic_primitive_source_term_family_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_direct_symbolic_primitive_source_term_family_v1.py)

and it now feeds:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

Previously the current running weak direct-symbolic finite-graph path carried
explicit source families:

- `secondary_bubble`
- `relay_pair`

but those source families were still represented by source-resolved matrices
that were then decomposed into term arrays.

That is no longer true for the current running path.

The current running path now carries direct primitive term arrays for those
source families:

- direct `secondary_bubble` primitive term arrays
- direct `relay_pair` primitive term arrays

for the running `M`, `Gamma`, and `K` blocks.

For `B`, the exact raw-complex source matrices remain:

- `B_secondary_bubble_matrix`
- `B_relay_pair_matrix`

because that is still the honest exact representation for the current running
path.

## What this closes

This closes the following sub-circle:

`The current running weak direct-symbolic finite-graph path should not only carry source-resolved matrices; it should carry direct primitive source term arrays for those explicit source families.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the theorem-level literal uploaded H_sub term/Hessian family on the complete substrate graph.`

The current closure is:

- exact for the current running direct-symbolic finite-graph path,
- now source-resolved at the direct primitive term-array level,
- still not the theorem-level literal uploaded `H_sub` term/Hessian family on
  the complete substrate graph.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_direct_symbolic_primitive_source_term_family_v1.py weak_clean_exact_bridge_v1.py` passed.

### Exact reconstruction

Against the previous source-resolved builder:

- all running blocks stayed exact:
  - `M_full_diff = 0.0`
  - `Gamma_full_diff = 0.0`
  - `B_full_diff = 0.0`
  - `K_full_diff = 0.0`
  - reduced blocks also all `0.0`

Direct source-family reconstruction also stayed exact:

- `secondary_M_diff = 0.0`
- `secondary_Gamma_diff = 0.0`
- `secondary_K_diff = 0.0`
- `relay_M_diff = 0.0`
- `relay_Gamma_diff = 0.0`
- `relay_K_diff = 0.0`
- `B_secondary_diff = 0.0`
- `B_relay_diff = 0.0`

Representative primitive source counts in the checked snapshot:

- `relay_rt_terms = 240`
- `secondary_coup_terms = 6`
- `secondary_bubble_terms = 9`

### End-to-end weak sanity

Low-resolution direct MINOS strict-cycle sanity remained positive:

- `pack = minos_channels_explicit_noosc_v1.json`
- `steps = 6`
- `true_energy_substeps = 1`
- observed:
  - `dchi2 = +0.033`

This completed in about `770 s`.

## Updated honesty boundary

Correct statement:

`Weak now carries direct primitive source term arrays for the explicit secondary-bubble and relay-pair source families of the current running direct-symbolic finite-graph path, with exact raw-complex B source matrices.`

Still incorrect statement:

`Weak now has the theorem-level literal uploaded H_sub term/Hessian family on the complete substrate graph.`
