# Weak Local Coordinate Lift 2026-03-16

## Scope

This note records the step in which the running weak kernel stopped living only
as a reduced `E/Q` block builder and was lifted to an explicit local coordinate
representation before reduction.

The new local coordinate lift module is:

- [weak_uploaded_hsub_local_coordinate_lift_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_local_coordinate_lift_v1.py)

and the bridge now uses it through:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The running weak raw kernel now lives on the explicit local coordinate set

$$
X_{\mathrm{loc}}
=
\{x_0,\dots,x_{N-1},q,b,\phi,\tau,\kappa,y_0,\dots,y_{N-1}\},
$$

with:

- explicit edge coordinates `x_i`,
- explicit local bubble coordinates `q,b`,
- explicit plane/order coordinates `phi,tau,kappa`,
- explicit relay coordinates `y_i`.

The previous reduced 6-mode auxiliary manifold is no longer the direct running
coordinate set. It is now embedded into this larger local coordinate space by a
fixed local lift:

- bubble mode on `q/b`,
- gate mode on `phi`,
- lock mode on `tau`,
- stiffness mode on `kappa`,
- sheet mode on a collective `y_i` direction,
- memory mode on an orthogonal collective `y_i` direction.

The bridge still reduces this local coordinate kernel back to the edge/env
Schur-complement problem, but it now does so starting from explicit local
coordinates rather than from an already-reduced anonymous 6-mode block.

## What this closes

This closes the following claim:

`The running weak kernel should be explicit on named local substrate coordinates, not only on anonymous reduced auxiliary modes.`

That is now true.

## What this does not close

This still does **not** mean:

`The full uploaded substrate Hamiltonian has been turned into a literal symbolic Hessian on the complete uploaded coordinate set and graph.`

The current closure is still:

- local, not full-graph,
- lifted from the reduced uploaded-`H_sub` sector builder,
- not yet a literal Hessian obtained directly from the uploaded `H_bubble + H_CT + H_RT + H_plane + H_coup + H_mis` coordinate potential.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_local_coordinate_lift_v1.py weak_clean_exact_bridge_v1.py weak_uploaded_hsub_reduced_kernel_v1.py weak_full_closure_core_v1_DROPIN.py weak_clean_math_hook_v1.py` passed.

### Weak benchmark sanity

Running weak behavior remained unchanged:

- MINOS direct strict-cycle check: `dchi2 = +0.036`
- NOvA low-resolution strict-cycle sanity: `dchi2_NOvA = +5.685`

So moving the running kernel to an explicit local coordinate lift did not break
the current weak path.

## Updated honesty boundary

Correct statement:

`Weak now runs on an explicit local coordinate lift of the uploaded-H_sub-style reduced kernel.`

Still incorrect statement:

`Weak now has the full literal symbolic Hessian of the complete uploaded substrate Hamiltonian on the full coordinate graph.`
