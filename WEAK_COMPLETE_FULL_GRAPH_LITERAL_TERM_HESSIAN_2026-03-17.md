# Weak Complete Full-Graph Literal-Term Hessian 2026-03-17

## Scope

This note records the step in which the running weak complete full-graph
pairwise-potential-derived skeleton was pushed one level further into an
explicit literal-term-assembled representation.

The new module is:

- [weak_uploaded_hsub_complete_full_graph_literal_term_hessian_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_complete_full_graph_literal_term_hessian_v1.py)

and it now feeds:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The current complete full-graph weak Hessian no longer stops at a
pairwise-potential decomposition.

It is now represented as an explicit quadratic term inventory:

- local quadratic terms on individual coordinates,
- pairwise difference terms on coordinate pairs,

assembled sector by sector over the complete current full-graph skeleton.

In the running implementation this term inventory is held in array-backed form
for numerical efficiency, but it is still an explicit term-level
representation.

## What this closes

This closes the following claim:

`The current complete full-graph weak skeleton should be representable as an explicit quadratic term assembly, not only as a decomposed pairwise matrix object.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the literal symbolic Hessian of the complete uploaded substrate graph.`

The current closure is:

- explicit,
- term-assembled,
- full-skeleton based,

but still not the unique theorem-level literal symbolic Hessian on the complete
uploaded substrate graph.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_complete_full_graph_literal_term_hessian_v1.py weak_clean_exact_bridge_v1.py` passed.

### Exact reconstruction smoke

The new literal-term builder reconstructs the previous complete full-graph
pairwise-potential builder to numerical precision:

- `max |Δ| = 1.3322676295501878e-15`

Term counts in the tested snapshot:

- local terms: `374`
- pair terms: `5654`

### End-to-end weak sanity

- MINOS direct strict-cycle check remained `dchi2 = +0.036`

The full NOvA low-resolution rerun was not repeated in this turn because the
current complete full-graph weak path is now very costly; the running honesty
boundary should therefore rely on:

- exact algebraic reconstruction to the previous builder,
- preserved MINOS direct sanity,
- and the last completed NOvA low-resolution sanity from the previous step.

## Cost

This remains very expensive.

The MINOS direct strict-cycle sanity completed in about `743 s`.

## Updated honesty boundary

Correct statement:

`Weak now runs on an explicit quadratic literal-term-assembled complete full-graph Hessian skeleton.`

Still incorrect statement:

`Weak now has the literal symbolic Hessian of the complete uploaded substrate graph.`
