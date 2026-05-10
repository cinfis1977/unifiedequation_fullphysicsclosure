# Weak Non-Markovian Exponential Propagator 2026-03-16

## Scope

This note records the step in which weak gained a running non-Markovian
numerical propagator.

This does **not** mean that the fully general exact memory kernel

$$
\mathcal K(L-L';E)
$$

has been realized numerically in its most general form.

It means:

- the weak core now supports an explicit exponential memory-kernel propagator,
- the bridge supplies effective `(gamma_3, gamma_8, tau_3, tau_8)`,
- and the unresolved short-memory regime falls back to the correct GKSL limit.

## What changed

In [weak_full_closure_core_v1_DROPIN.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_full_closure_core_v1_DROPIN.py):

- `density_mode` was added to `WeakClosureConfig`
- `memory_kernel_parameters_from_substrate(...)` was added
- `resolved_memory_time(...)` was added
- `density_rhs_non_markovian(...)` was added
- `rk4_step_density_non_markovian(...)` was added

In [weak_clean_math_hook_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_math_hook_v1.py):

- clean weak configs now request
  `density_mode = "non_markovian_exponential"`

In [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py):

- `memory_kernel_parameters(...)` was added
- the bridge now returns effective
  `(gamma_3, gamma_8, tau_3, tau_8)`
  from the same reduced operator/correlation structure already used for
  dephasing

## Numerical meaning

The running closure now uses the auxiliary-memory system

$$
\frac{d\rho}{dL}
=
-i[H_{\mathrm{tot}},\rho]
+
\gamma_3 M_3
+
\gamma_8 M_8,
$$

$$
\frac{dM_3}{dL}
=
\frac{\mathcal D[\lambda_3]\rho - M_3}{\tau_3},
\qquad
\frac{dM_8}{dL}
=
\frac{\mathcal D[\lambda_8]\rho - M_8}{\tau_8}.
$$

This is the standard exponential-memory realization of the Volterra kernel.

## Stability boundary

For the current bridge and current weak benchmark point, the extracted memory
times are extremely short. Representative example:

- `tau3_raw = 2.2764e-07`
- `tau8_raw = 6.3927e-08`

At current propagation step sizes these are unresolved, so the code correctly
falls back to the GKSL limit through

$$
\tau_a < 0.25\,dL \;\Rightarrow\; \tau_a^{\mathrm{resolved}} = 0.
$$

This is not a retreat from non-Markovian closure. It is the correct resolved
limit for a memory time far below the numerical step.

## Validation

### Compile

- `python -m py_compile weak_full_closure_core_v1_DROPIN.py weak_clean_math_hook_v1.py weak_clean_exact_bridge_v1.py` passed.

### Benchmark sanity

Current weak benchmark behavior remained unchanged:

- MINOS direct strict-cycle check: `dchi2 = +0.036`
- NOvA low-resolution strict-cycle sanity: `dchi2_NOvA = +5.685`

So adding the non-Markovian propagator did not break the current weak path.

## Honesty boundary after this step

Correct statement:

`Weak now has a running non-Markovian numerical propagator in the exponential-memory closure class.`

Still incorrect statement:

`Weak now has the fully general exact numerical realization of the uploaded
non-Markovian kernel.`
