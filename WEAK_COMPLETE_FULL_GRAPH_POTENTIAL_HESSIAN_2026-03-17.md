# Weak Complete Full-Graph Potential Hessian 2026-03-17

## Scope

This note records the step in which the running weak complete full-graph
Hessian skeleton was converted into an explicit pairwise-potential-derived
representation on the same full skeleton coordinate set.

The new module is:

- [weak_uploaded_hsub_complete_full_graph_potential_hessian_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_complete_full_graph_potential_hessian_v1.py)

and it now feeds:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The running full-graph weak Hessian no longer uses the more complete full-graph
skeleton only as a direct matrix object.

It is now decomposed sector by sector into:

- local stiffness vectors,
- pairwise coupling matrices,

for the full skeleton sectors:

- `K_CT`,
- `K_RT`,
- `K_bubble`,
- `K_plane`,
- `K_coup`,
- `K_mis`.

Those local/pairwise potential pieces are then reassembled into the same full
Hessian.

## What this closes

This closes the following claim:

`The current more-complete weak full-graph Hessian skeleton should be recast as an explicit pairwise-potential-derived object, not only as a direct augmented matrix.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the literal symbolic Hessian of the complete uploaded substrate graph.`

The current closure is:

- explicit,
- pairwise-potential-derived,
- full-skeleton based,

but still not the unique literal symbolic Hessian of the complete uploaded
substrate graph.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_complete_full_graph_potential_hessian_v1.py weak_clean_exact_bridge_v1.py` passed.

### Exact reconstruction smoke

The new pairwise-potential-derived builder reconstructs the previous complete
full-graph skeleton to machine precision:

- `max |Δ| = 2.7755575615628914e-17`

for the tested sector/full/reduced matrices.

### Structural smoke

- mode-observable snapshot remained unchanged.

### End-to-end weak sanity

- MINOS direct strict-cycle check remained `dchi2 = +0.036`

The full NOvA low-resolution rerun was started, but did not finish within the
extended timeout budget. Because the new builder reconstructs the previous
full-graph skeleton to machine precision, the weak reduced kernel is
algebraically unchanged; however, the absence of a completed NOvA rerun in this
turn should be stated explicitly.

## Cost

The pairwise-potential decomposition is more expensive than the previous direct
skeleton path, though vectorization reduced the worst overhead.

MINOS direct strict-cycle sanity completed in about `611 s`.

## Updated honesty boundary

Correct statement:

`Weak now runs on an explicit pairwise-potential-derived complete full-graph Hessian skeleton.`

Still incorrect statement:

`Weak now has the literal symbolic Hessian of the complete uploaded substrate graph.`
