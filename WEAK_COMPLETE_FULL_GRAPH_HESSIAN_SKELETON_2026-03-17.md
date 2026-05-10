# Weak Complete Full-Graph Hessian Skeleton 2026-03-17

## Scope

This note records the step in which the running weak direct finite full-graph
builder was promoted from an uploaded-style finite graph/spec object to a more
complete uploaded-style full-graph Hessian skeleton.

The new module is:

- [weak_uploaded_hsub_complete_full_graph_hessian_skeleton_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_complete_full_graph_hessian_skeleton_v1.py)

and it now feeds:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The running weak finite full-graph Hessian no longer stops at the current
uploaded-style coordinate graph with

$$
\{x_{i,a}, q_i, b_i, \phi_i, \tau_i, \kappa_i, y_{i,mn}\}.
$$

It now sits on a more complete uploaded-style full-graph Hessian skeleton with:

- explicit secondary bubble coordinates `b_{i,2}`,
- explicit pair-relay coordinates `y_{ij,mn}` for route-neighbor relay pairs,
- explicit route-pair adjacency on those relay blocks,
- explicit bubble-to-order and relay-pair-to-local-relay skeleton couplings.

The current reduced running weak blocks are recovered by projecting this more
complete full-graph skeleton back to the running weak reduced basis.

## What this closes

This closes the following claim:

`The current running weak finite full-graph Hessian should be lifted onto a more complete uploaded-style full graph skeleton, not only the minimal uploaded-style finite graph/spec.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the literal symbolic Hessian of the complete uploaded substrate graph.`

The current closure is:

- explicit,
- full-coordinate,
- more complete in auxiliary and relay inventory,
- benchmark-preserving,

but still a skeletonized finite graph realization. It is not yet the literal
symbolic Hessian on the complete uploaded substrate graph.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_complete_full_graph_hessian_skeleton_v1.py weak_clean_exact_bridge_v1.py` passed.

### Structural smoke

- current mode-observable snapshot remained unchanged.

### Weak benchmark sanity

Current weak behavior remained unchanged:

- MINOS direct strict-cycle check: `dchi2 = +0.036`
- NOvA low-resolution strict-cycle sanity: `dchi2_NOvA = +5.685`

So promoting the running finite full-graph builder to a more complete uploaded
full-graph Hessian skeleton did not change the current weak benchmark path.

## Cost

This is materially more expensive.

- MINOS direct strict-cycle sanity now took about `483 s`
- NOvA low-resolution strict-cycle sanity now took about `1141 s`

So this closes a real structural circle, but the numerical cost is now severe.

## Updated honesty boundary

Correct statement:

`Weak now runs on a more complete uploaded-style full-graph Hessian skeleton.`

Still incorrect statement:

`Weak now has the literal symbolic Hessian of the complete uploaded substrate graph.`
