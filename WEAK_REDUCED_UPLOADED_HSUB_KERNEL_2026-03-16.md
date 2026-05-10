# Weak Reduced Uploaded-Hsub Kernel 2026-03-16

## Scope

This note records the step in which the weak raw kernel stopped being a single
monolithic builder inside the bridge and was rewritten as an explicit reduced
uploaded-`H_sub` sector decomposition.

The new reduced kernel module is:

- [weak_uploaded_hsub_reduced_kernel_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_reduced_kernel_v1.py)

and the bridge now uses it through:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The weak raw kernel is now assembled explicitly from reduced sector blocks
corresponding to:

- `H_bubble`
- `H_plane`
- `H_CT`
- `H_RT`
- `H_coup`
- `H_mis`

at the reduced weak-kernel level.

Concretely, the module now builds:

- `M_E`
- `M_Q`
- `Gamma_E`
- `Gamma_Q`
- `B_E`
- `B_Q`
- `K_EE`
- `K_QQ`
- `K_EQ`

from an explicit reduced sector decomposition, rather than from a single
inlined bridge formula block.

The analytic differential path was moved with it, so the current bridge now
uses:

- reduced uploaded-`H_sub` block builder
- reduced uploaded-`H_sub` block differential builder

instead of a monolithic in-function symbolic surrogate.

## What this closes

This closes the following weaker claim:

`The current weak raw kernel should come from an explicit uploaded-H_sub-style
sector decomposition rather than an undifferentiated monolithic formula block.`

That is now true.

## What this does not close

This does **not** yet mean:

`The full uploaded substrate Hamiltonian has been literalized into a symbolic
Hessian on the full coordinate set.`

The current closure is still reduced. It is explicit and sectorized, but still
operates on the reduced weak kernel coordinates rather than on the full
coordinate set

$$
X=\{q_i,b_{i\mu},x_{ia},y_{ij,mn},\phi_c,\tau_c,\kappa_c\}.
$$

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_reduced_kernel_v1.py weak_clean_exact_bridge_v1.py weak_full_closure_core_v1_DROPIN.py weak_clean_math_hook_v1.py` passed.

### Weak benchmark sanity

Current weak behavior remained unchanged:

- MINOS direct strict-cycle check: `dchi2 = +0.036`
- NOvA low-resolution strict-cycle sanity: `dchi2_NOvA = +5.685`

So rewriting the raw kernel as an explicit reduced uploaded-`H_sub` sector
builder did not break the current weak path.

## Updated honesty boundary

Correct statement:

`Weak now has an explicit reduced uploaded-H_sub raw kernel and differential builder.`

Still incorrect statement:

`Weak now has the full literal symbolic Hessian of the complete uploaded substrate Hamiltonian.`
