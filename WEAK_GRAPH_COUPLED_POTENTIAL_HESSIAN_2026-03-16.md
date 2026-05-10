# Weak Graph-Coupled Potential Hessian 2026-03-16

## Scope

This note records the step in which the running weak local potential-derived
kernel was pushed one level further into an explicit route-graph-coupled
potential representation.

The new module is:

- [weak_uploaded_hsub_graph_potential_hessian_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_graph_potential_hessian_v1.py)

and the bridge now uses it through:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The running weak kernel is now organized not only as a local potential-derived
Hessian, but also as an explicit route-graph-coupled potential on the current
weak route graph.

Concretely:

- the edge-thread block is decomposed into explicit graph tensions
  `T_{ij}^{edge}` plus local edge stiffness,
- the relay block is decomposed into explicit relay graph tensions plus local
  relay stiffness,
- the remaining bubble / plane / coupling / mismatch content is retained as
  explicit local potential pieces,
- the sum reproduces the same running weak Hessian exactly.

So the running weak kernel is now:

- explicit in local coordinates,
- explicit in local potential pieces,
- explicit in current route-graph couplings.

## What this closes

This closes the following claim:

`The running weak kernel should expose explicit graph-coupled CT/RT potential structure rather than only anonymous dense local blocks.`

That is now true for the current route graph.

## What this does not close

This still does **not** mean:

`The complete uploaded cube/relay graph has been literalized into a unique symbolic Hessian on the full substrate graph.`

The current closure is:

- route-graph explicit,
- local potential-derived,
- benchmark-preserving,

but still not the full uploaded graph-wide symbolic Hessian on

$$
X=\{q_i,b_{i\mu},x_{ia},y_{ij,mn},\phi_c,\tau_c,\kappa_c\}.
$$

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_graph_potential_hessian_v1.py weak_uploaded_hsub_local_potential_hessian_v1.py weak_uploaded_hsub_local_coordinate_lift_v1.py weak_clean_exact_bridge_v1.py weak_full_closure_core_v1_DROPIN.py weak_clean_math_hook_v1.py` passed.

### Weak benchmark sanity

Current weak behavior remained unchanged:

- MINOS direct strict-cycle check: `dchi2 = +0.036`
- NOvA low-resolution strict-cycle sanity: `dchi2_NOvA = +5.685`

So switching to the explicit route-graph-coupled potential Hessian did not
break the current weak path.

## Updated honesty boundary

Correct statement:

`Weak now runs on an explicit route-graph-coupled local potential Hessian.`

Still incorrect statement:

`Weak now has the full literal symbolic Hessian of the complete uploaded substrate graph.`
