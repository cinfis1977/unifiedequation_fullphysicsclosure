# Weak Local Potential-Derived Hessian 2026-03-16

## Scope

This note records the step in which the running weak local-coordinate kernel
was lifted one level further: it is now represented as an explicit sum of local
potential pieces whose Hessian reproduces the current weak raw kernel.

The new module is:

- [weak_uploaded_hsub_local_potential_hessian_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_local_potential_hessian_v1.py)

and the bridge now uses it through:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The current running weak kernel is no longer only an explicit local coordinate
lift. It is now organized as an explicit local potential decomposition on

$$
X_{\mathrm{loc}}
=
\{x_0,\dots,x_{N-1},q,b,\phi,\tau,\kappa,y_0,\dots,y_{N-1}\},
$$

with local sector pieces:

- `H_CT`
- `H_bubble`
- `H_plane`
- `H_RT`
- `H_coup`
- `H_mis`

represented by local matrix pieces whose total Hessian reproduces the running
weak kernel exactly.

In practice this means the running kernel is now built from:

- explicit local mass pieces,
- explicit local damping/odd-sector pieces,
- explicit local potential Hessian pieces,

and only after that reduced back to the edge/env Schur-complement blocks used
by the weak bridge.

## What this closes

This closes the following claim:

`The running weak kernel should come from an explicit local potential/Hessian realization, not only from a coordinate lift of reduced anonymous blocks.`

That is now true.

## What this does not close

This still does **not** mean:

`The complete uploaded substrate Hamiltonian has been literalized into a unique symbolic Hessian on the full coordinate graph.`

The current closure is:

- explicit,
- local-coordinate,
- potential-derived,
- benchmark-preserving,

but still not the full graph-wide literal symbolic Hessian of the uploaded

$$
X=\{q_i,b_{i\mu},x_{ia},y_{ij,mn},\phi_c,\tau_c,\kappa_c\}.
$$

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_local_coordinate_lift_v1.py weak_uploaded_hsub_local_potential_hessian_v1.py weak_clean_exact_bridge_v1.py weak_uploaded_hsub_reduced_kernel_v1.py weak_full_closure_core_v1_DROPIN.py weak_clean_math_hook_v1.py` passed.

### Weak benchmark sanity

Current weak behavior remained unchanged:

- MINOS direct strict-cycle check: `dchi2 = +0.036`
- NOvA low-resolution strict-cycle sanity: `dchi2_NOvA = +5.685`

So switching the running weak raw kernel to a local potential-derived Hessian
did not break the current weak path.

## Updated honesty boundary

Correct statement:

`Weak now runs on an explicit local potential-derived Hessian over named local substrate coordinates.`

Still incorrect statement:

`Weak now has the full literal symbolic Hessian of the complete uploaded substrate Hamiltonian on the full coordinate graph.`
