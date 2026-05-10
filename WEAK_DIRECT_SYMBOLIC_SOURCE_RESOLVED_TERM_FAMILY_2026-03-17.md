# Weak Direct Symbolic Source-Resolved Term Family 2026-03-17

## Scope

This note records the step in which the running weak direct-symbolic
finite-graph path was lifted from a generic additive contribution layer to a
more literal source-resolved contribution layer.

The new module is:

- [weak_uploaded_hsub_direct_symbolic_source_resolved_term_family_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_direct_symbolic_source_resolved_term_family_v1.py)

and it now feeds:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

Previously the current running direct-symbolic finite-graph weak path carried:

- `local_lift_terms`
- `orth_support_terms`
- `extra_symbolic_terms`

where the full extra-symbolic block remained a single merged source family.

That is no longer true.

The current running path now resolves that extra-symbolic block into two
explicit source families:

- `secondary_bubble_terms`
- `relay_pair_terms`

for the running `M`, `Gamma`, and `K` blocks.

For `B`, the running path now also carries the exact raw complex source split:

- `B_secondary_bubble_matrix`
- `B_relay_pair_matrix`

in addition to the already existing:

- `B_local_lift_matrix`
- `B_orth_support_matrix`

So the present running direct-symbolic finite-graph weak path is now resolved
into:

- `local_lift`
- `orth_support`
- `secondary_bubble`
- `relay_pair`

source layers.

## What this closes

This closes the following sub-circle:

`The current running weak direct-symbolic finite-graph path should resolve the extra-symbolic block into explicit primitive source families rather than keeping it as one merged extra-symbolic lump.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the theorem-level literal uploaded H_sub term/Hessian family on the complete substrate graph.`

The current closure is:

- exact for the current running direct-symbolic finite-graph path,
- source-resolved one level deeper than before,
- still not the theorem-level literal uploaded `H_sub` term/Hessian family on
  the complete substrate graph.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_direct_symbolic_source_resolved_term_family_v1.py weak_clean_exact_bridge_v1.py` passed.

### Exact reconstruction

Against the previous contribution-resolved builder:

- representative snapshot `max block diff = 0.0`
- representative snapshot `max B extra split diff = 0.0`

Against six sampled primitive points:

- `sampled_worst_block_diff = 0.0`

Representative source counts in the checked snapshot:

- `relay_pair rt terms = 240`
- `secondary_bubble terms = 15`

### End-to-end weak sanity

Low-resolution direct MINOS strict-cycle sanity remained positive:

- `pack = minos_channels_explicit_noosc_v1.json`
- `steps = 6`
- `true_energy_substeps = 1`
- observed:
  - `dchi2 = +0.033`

This completed in about `691 s`.

A higher-resolution rerun was started but timed out before completion. Because
the new builder exactly reconstructs the previous running blocks on the sampled
checks, the current change is a literalization layer rather than a running
block change.

## Updated honesty boundary

Correct statement:

`Weak now has a source-resolved additive contribution layer for the current running direct-symbolic finite-graph path, with explicit secondary-bubble and relay-pair families and exact raw-complex B source matrices.`

Still incorrect statement:

`Weak now has the theorem-level literal uploaded H_sub term/Hessian family on the complete substrate graph.`
