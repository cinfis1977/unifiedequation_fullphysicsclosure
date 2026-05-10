# Weak Analytic Kernel Differential 2026-03-16

## Scope

This note records the closure step in which the weak structured quadratic kernel
stopped using a numerical raw-kernel Jacobian and moved to an analytic
raw-kernel differential.

It does **not** claim that the uploaded full substrate Hamiltonian Hessian has
been derived symbolically. The closure step is only:

- analytic differential of the current structured kernel builder,
- exact downstream self-energy differential,
- fixed-basis reduced response extraction.

## What changed

In [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py):

- `_kernel_jacobian_numeric(...)` was replaced in the running path by
  `_kernel_jacobian_analytic(...)`.
- The current structured kernel now returns analytic differentials for:
  - `M_Q`
  - `Gamma_E`, `Gamma_Q`
  - `B_E`, `B_Q`
  - `K_EE`, `K_QQ`, `K_EQ`
- The reduced response matrix now uses:
  - analytic raw-kernel differential,
  - exact self-energy differential,
  - exact downstream reduced projection on a fixed weak basis.

## What did not change

- The strict disappearance return selector still uses a small numerical
  differential at the `\Pi_{\mathrm{ret}}^{\mathrm{strict}}` layer.
- The exact uploaded `H_sub` symbolic Hessian still does not exist in code.
- The exact non-Markovian numerical propagator is still not the running default.

## Validation

### Compile

- `python -m py_compile weak_clean_exact_bridge_v1.py` passed.

### Differential check

Analytic raw-kernel differentials were compared against centered
finite-differences of the structured kernel itself.

For non-negligible entries, agreement is at machine-precision scale.
The only large relative-error flags occur on near-zero entries where the
absolute discrepancy is only `O(10^-12)`.

### Weak benchmark sanity

- MINOS direct strict-cycle check remained positive:
  - `dchi2 = +0.036`
- NOvA low-resolution strict-cycle sanity remained unchanged:
  - `NOvA total dchi2 = +5.685`

So this closure step did not collapse the current weak benchmark behavior.

## Honesty boundary after this step

Correct statement after this update:

`Within the current structured weak kernel, raw-kernel/self-energy differentials
are now analytic rather than numerical-Jacobian driven.`

Incorrect statement after this update:

`The uploaded full substrate Hamiltonian has now been symbolically literalized
end-to-end.`
