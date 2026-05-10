# Weak Literal Full-Graph Hessian 2026-03-17

## Scope

This note records the step in which the running weak kernel was promoted from a
fuller-coordinate lift to an explicit finite full-graph Hessian assembled as a
sector sum on the current uploaded-style weak coordinate graph.

The new module is:

- [weak_uploaded_hsub_literal_full_graph_hessian_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_literal_full_graph_hessian_v1.py)

and the bridge now uses it through:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The current weak full-coordinate graph is no longer represented only by a
lifted matrix. It now carries an explicit finite full-graph Hessian

$$
K_{\mathrm{full}}
=
K_{\mathrm{CT}}
+
K_{\mathrm{RT}}
+
K_{\mathrm{bubble}}
+
K_{\mathrm{plane}}
+
K_{\mathrm{coup}}
+
K_{\mathrm{mis}}
$$

on the current uploaded-style coordinate graph

$$
\{x_{i,a}, q_i, b_i, \phi_i, \tau_i, \kappa_i, y_{i,mn}\}.
$$

Each sector contribution is built explicitly on that finite graph, and the
running weak reduced blocks are obtained by projecting this explicit full-graph
Hessian back to the current edge/env reduction.

## What this closes

This closes the following claim:

`The current finite weak graph should carry an explicit full-coordinate sector-sum Hessian, not only a lifted projection matrix.`

That is now true.

## What this does not close

This still does **not** mean:

`The complete uploaded substrate graph has been literalized into a unique symbolic Hessian over the full physical graph.`

The current closure is:

- explicit,
- full-coordinate,
- sector-sum,
- benchmark-preserving,

but still finite and current-weak-graph based. It is not yet the literal
symbolic Hessian of the complete uploaded substrate graph

$$
X=\{q_i,b_{i\mu},x_{ia},y_{ij,mn},\phi_c,\tau_c,\kappa_c\}
$$

with its full global adjacency and full coordinate inventory.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_literal_full_graph_hessian_v1.py weak_clean_exact_bridge_v1.py` passed.

### Weak benchmark sanity

Current weak behavior remained unchanged:

- MINOS direct strict-cycle check: `dchi2 = +0.036`
- NOvA low-resolution strict-cycle sanity: `dchi2_NOvA = +5.685`

So replacing the fuller-coordinate lift by an explicit finite full-graph
sector-sum Hessian did not break the current weak path.

## Cost

This closes a real mathematical circle, but at a numerical cost.

The NOvA low-resolution sanity run is now substantially slower than the earlier
reduced/local representations.

## Updated honesty boundary

Correct statement:

`Weak now has an explicit finite full-coordinate sector-sum Hessian on the current weak graph.`

Still incorrect statement:

`Weak now has the literal symbolic Hessian of the complete uploaded substrate graph.`
