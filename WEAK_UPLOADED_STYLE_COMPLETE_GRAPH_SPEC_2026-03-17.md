# Weak Uploaded-Style Complete Graph Spec 2026-03-17

## Scope

This note records the step in which the running weak finite full-graph builder
stopped relying on ad hoc coordinate bookkeeping and was rebuilt over an
explicit uploaded-style graph/spec layer.

The new module is:

- [weak_uploaded_hsub_complete_uploaded_graph_spec_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_complete_uploaded_graph_spec_v1.py)

and it now feeds:

- [weak_uploaded_hsub_direct_finite_full_graph_hessian_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_direct_finite_full_graph_hessian_v1.py)
- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The current direct finite full-graph weak Hessian is no longer assembled on an
implicit coordinate list alone.

It now sits on an explicit uploaded-style finite graph/spec carrying:

- cube sites `cube_i`,
- plane/order cells `cell_i`,
- full coordinate inventory
  `\{x_{i,a}, q_i, b_i, \phi_i, \tau_i, \kappa_i, y_{i,mn}\}`,
- explicit CT route adjacency,
- explicit relay route adjacency,
- explicit intra-cube corner links,
- explicit intra-cell relay-face links.

The running direct finite full-graph builder now takes this explicit graph/spec
as its coordinate substrate before assembling the current benchmark-preserving
finite full-graph Hessian.

## What this closes

This closes the following claim:

`The current finite full-graph weak Hessian should run on an explicit uploaded-style graph/spec object, not only on implicit coordinate indexing.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the literal symbolic Hessian of the complete uploaded substrate graph.`

The current closure is:

- explicit,
- uploaded-style,
- graph/spec based,
- benchmark-preserving,

but it is still a finite current weak graph realization. It is not yet the
full literal symbolic Hessian on the complete uploaded substrate graph.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_complete_uploaded_graph_spec_v1.py weak_uploaded_hsub_direct_finite_full_graph_hessian_v1.py weak_clean_exact_bridge_v1.py` passed.

### Structural smoke

- mode-observable smoke passed on the current strict-cycle bridge.

### Weak benchmark sanity

Current weak behavior remained unchanged:

- MINOS direct strict-cycle check: `dchi2 = +0.036`
- NOvA low-resolution strict-cycle sanity: `dchi2_NOvA = +5.685`

So introducing the explicit uploaded-style complete graph/spec layer did not
break the current weak path.

## Updated honesty boundary

Correct statement:

`Weak now carries an explicit uploaded-style finite graph/spec layer underneath the current direct finite full-graph Hessian.`

Still incorrect statement:

`Weak now has the literal symbolic Hessian of the complete uploaded substrate graph.`
