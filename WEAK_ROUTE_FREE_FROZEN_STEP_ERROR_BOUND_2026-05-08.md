# Weak Route-Free Frozen-Step Error Bound - 2026-05-08

## Current Label

Route-free frozen-step numerical error theorem candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the implemented frozen-step GKSL runtime has
a mathematical convergence/error boundary relative to the continuous
non-autonomous GKSL theorem object.

This document gives the finite-dimensional first-order global error bound. It
does not run or interpret any benchmark.

## Setting

Let the continuous joint evolution be:

```text
d rho / dL = G_L(rho)
```

on a compact interval:

```text
L in [L_0, L_1].
```

Let:

```text
T = L_1 - L_0.
```

Assume the superoperator satisfies:

```text
||G_L|| <= M
||G_L - G_s|| <= K |L-s|
```

for all `L,s` in `[L_0,L_1]`, using any fixed finite-dimensional operator norm.

For a partition:

```text
L_0 = t_0 < t_1 < ... < t_N = L_1
h = max_k (t_{k+1}-t_k),
```

the implemented left-frozen product is:

```text
Phi_h(L_1,L_0) =
  exp((t_N-t_{N-1}) G_{t_{N-1}})
  ...
  exp((t_1-t_0) G_{t_0}).
```

The continuous propagator is:

```text
Phi(L_1,L_0).
```

## Error Bound

The global frozen-step error is first order in the mesh size:

```text
||Phi(L_1,L_0) - Phi_h(L_1,L_0)||
  <= (1/2) T K h exp(2 M T).
```

The constant is conservative. The important closure fact is:

```text
||Phi - Phi_h|| = O(h)
```

whenever the active generator is Lipschitz.

## Proof Sketch

On one interval `[t_k,t_{k+1}]`, compare the exact local propagator with the
frozen semigroup:

```text
Phi(t_{k+1},t_k)
```

and:

```text
exp((t_{k+1}-t_k) G_{t_k}).
```

Duhamel's formula gives:

```text
local error <= integral ||G_s - G_{t_k}|| ds * exp(2 M h_k)
            <= (1/2) K h_k^2 exp(2 M h_k).
```

Summing the transported local errors over the grid and bounding the surrounding
propagators by exponentials gives:

```text
global error <= (1/2) K exp(2 M T) sum_k h_k^2
             <= (1/2) T K h exp(2 M T).
```

## Application To The Active Weak Route-Free Runtime

The active runtime uses:

```text
weak_route_free_energy_frame_enlarged_cp_dynamics_v1.py
```

with:

```text
rho(L_{k+1}) = exp((L_{k+1}-L_k) G_{L_k}) rho(L_k).
```

Under the accepted intrinsic substrate law:

```text
theta' = mu_w [1 + q^2 + p^2 + (xi_ord - 1)^2] sin(2 theta),
```

and smooth `H_SM(L,E)`, the finite-dimensional active generator is Lipschitz on
compact intervals away from singular parameter boundaries. Therefore the
implemented frozen-step runtime converges to the continuous non-autonomous GKSL
propagator with first-order global error.

Each frozen step is still exactly CPTP at the mathematical level, because each
step is a GKSL semigroup exponential. The error bound concerns approximation of
the continuous non-autonomous propagator, not positivity preservation.

## Active Sample-Path Diagnostic

Probe:

```text
tmp_route_free_frozen_step_bound_probe.py
```

Output:

```text
out/weak_batch17_eval_20260401/route_free_frozen_step_bound_probe.json
```

Canonical entrypoint:

```text
weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime
```

Canonical substrate law:

```text
theta_prime =
mu_w * (1 + q^2 + p^2 + (xi_ord - 1)^2) * sin(2 theta)
```

The diagnostic uses the Frobenius norm of the vectorized Liouvillian matrix.
These are active sample-path estimates, not fitted constants and not benchmark
tuning parameters.

Appearance sample:

```text
point count = 17
step count = 16
T = 2.0
h = 0.125
Liouvillian dimension = 1089
M estimate = 7.958271428279546
K estimate = 0.2907410965671597
log bound = 28.518322061089155
bound = 2428565964679.7124
```

Disappearance sample:

```text
point count = 17
step count = 16
T = 2.0
h = 0.125
Liouvillian dimension = 1089
M estimate = 7.958455412289114
K estimate = 0.29077734194001637
log bound = 28.519182654818408
bound = 2430656872902.199
```

Interpretation:

```text
The bound is finite but extremely conservative.
```

It is useful as a theorem-side convergence diagnostic:

```text
||Phi - Phi_h|| = O(h)
```

It is not a tight mesh-accuracy certificate for the current grid. If production
accuracy certification is needed later, the next numerical-analysis step should
estimate an empirical refinement curve or a sharper commutator/local-error
bound. That is still separate from benchmark fitting.

## Nested-Grid Refinement Diagnostic

Probe:

```text
tmp_route_free_frozen_step_refinement_probe.py
```

Output:

```text
out/weak_batch17_eval_20260401/route_free_frozen_step_refinement_probe.json
```

This probe compares the same canonical active theorem runtime on nested grids:

```text
point counts = 9, 17, 33
h = 0.25, 0.125, 0.0625
```

It compares reduced density matrices at common grid nodes. This is not a
benchmark and does not use target data.

Appearance refinement:

```text
9 -> 17 max reduced rho Frobenius error = 0.0005231578838651247
17 -> 33 max reduced rho Frobenius error = 0.0002575464269163521
empirical order base 2 = 1.0224138783548418

9 -> 17 target probability delta = 1.04767454471421e-05
17 -> 33 target probability delta = 4.81993630372345e-06
```

Disappearance refinement:

```text
9 -> 17 max reduced rho Frobenius error = 0.0005231567383665308
17 -> 33 max reduced rho Frobenius error = 0.00025754587941066536
empirical order base 2 = 1.022413786408089

9 -> 17 target probability delta = 4.19583044575234e-06
17 -> 33 target probability delta = 2.45428960710115e-06
```

Interpretation:

```text
The active runtime shows first-order self-convergence under grid halving.
```

This is consistent with the left-frozen non-autonomous GKSL discretization.
It is a numerical-analysis diagnostic for the theorem runtime, not a benchmark
pass/fail metric.

## Closure Separation

Core math closure:

- Advanced, not complete.
- The active finite-grid runtime now has a convergence/error theorem under
  explicit Lipschitz generator assumptions.
- The active sample path has finite `M`, `K`, and `h` diagnostics, but the
  conservative Gronwall bound is not tight.
- Nested-grid self-convergence is first order on the active sample path.

Operational observable closure:

- Unchanged.
- Reduced probabilities remain `Tr(P_beta Tr_aux rho_joint)`.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. If production benchmark runners are later used for validation, rerun the
   same `M`, `K`, `h` and nested-grid diagnostics on those runner grids.
2. Only after the theorem boundary is accepted, use benchmarks as validation or
   falsification.

## Verdict

Current label: route-free frozen-step numerical error theorem candidate.

Full physics closure: no.

Targeted open circle: give the finite-grid implementation a convergence/error
boundary relative to the continuous GKSL theorem object.

What was actually done: stated and proved a conservative first-order global
bound for the frozen-step approximation, then computed finite sample-path
`M`, `K`, and `h` diagnostics plus nested-grid first-order self-convergence for
appearance and disappearance.

Legacy/heuristic residue: none. This is a numerical analysis statement, not a
benchmark-shaped correction.

Does this directly serve closure: yes, because the finite-grid implementation
is no longer an unbounded numerical surrogate for the continuous theorem.

Benchmark relevance: none.
