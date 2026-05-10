# Weak Full-Coordinate Graph Lift 2026-03-17

## Scope

This note records the step in which the running weak kernel was lifted from the
current route-graph/local-potential representation to a fuller uploaded-style
coordinate graph lift before projection back to the running edge/env blocks.

The new module is:

- [weak_uploaded_hsub_full_coordinate_graph_lift_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_full_coordinate_graph_lift_v1.py)

and the bridge now uses it through:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The running weak kernel is now routed through a fuller uploaded-style
coordinate graph containing explicit subcoordinates of the form

$$
\{x_{i,a}, q_i, b_i, \phi_i, \tau_i, \kappa_i, y_{i,mn}\},
$$

before being projected back to the running reduced weak blocks.

Concretely:

- each route-edge mode is lifted to explicit corner-thread coordinates
  `x_{i,a}` with `a=1,\dots,8`,
- each reduced local substrate variable is lifted to explicit per-route copies
  `q_i, b_i, \phi_i, \tau_i, \kappa_i`,
- each reduced relay variable is lifted to explicit relay subcoordinates
  `y_{i,mn}`,
- the full lifted Hessian is then projected back to the current running
  edge/env block representation.

## What this closes

This closes the following weaker claim:

`The running weak kernel should be able to pass through a fuller uploaded-style coordinate graph rather than only through the compressed route-graph coordinates.`

That is now true.

## What this does not close

This still does **not** mean:

`The complete uploaded substrate graph has been literalized into a unique symbolic Hessian on the full physical graph.`

The current closure is:

- fuller-coordinate,
- uploaded-style,
- benchmark-preserving,

but still a lift-and-project realization, not the literal symbolic Hessian of
the complete uploaded substrate graph.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_full_coordinate_graph_lift_v1.py weak_clean_exact_bridge_v1.py` passed.

### Weak benchmark sanity

Current weak behavior remained unchanged:

- MINOS direct strict-cycle check: `dchi2 = +0.036`
- NOvA low-resolution strict-cycle sanity: `dchi2_NOvA = +5.685`

So routing the running weak kernel through the fuller uploaded-style coordinate
graph did not break the current weak path.

## Cost

This step is representationally stronger but numerically heavier.

The NOvA low-resolution sanity run now requires a noticeably longer wall time
than the previous local/route-graph representations. So this closes a
mathematical representation circle, but not a numerical-efficiency one.

## Updated honesty boundary

Correct statement:

`Weak now passes through a fuller uploaded-style coordinate graph before projection to the running reduced kernel.`

Still incorrect statement:

`Weak now has the full literal symbolic Hessian of the complete uploaded substrate graph.`
