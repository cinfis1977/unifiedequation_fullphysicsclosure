# Weak Route-Free Energy-Frame Passivity Condition - 2026-05-08

## Current Label

Route-free physical energy-frame passivity characterization.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is the passivity assumption in the active theorem
statement:

```text
D_Energy(L) = -(A_E(L) + A_E(L)^dagger) >= 0.
```

This document characterizes that condition for the active route-free Q-sector
kernel. It does not tune a benchmark and does not add a suppressor.

## Analytic Reduction

The Q-sector first-order generator is:

```text
A_Q =
  [ 0      I       ]
  [ -K     -(Gamma+B) ]
```

with:

```text
M_Q = I
K = K_QQ
Gamma = Gamma_Q
B = B_Q
B^dagger = -B
```

The physical Q energy metric is:

```text
E_Q = diag(K, I).
```

The differential energy balance is:

```text
A_Q^dagger E_Q + E_Q A_Q + dE_Q/dL
  =
  [ dK/dL     0        ]
  [ 0         -2 Gamma ]
```

Therefore the metric differential damping is:

```text
D_metric =
  -[A_Q^dagger E_Q + E_Q A_Q + dE_Q/dL]
  =
  [ -dK/dL    0       ]
  [ 0         2 Gamma ]
```

Since:

```text
Gamma_Q = mu_w (I + J_eta^T J_eta) >= 0
```

the necessary and sufficient passivity condition is:

```text
dK_QQ/dL <= 0
```

in Loewner order.

The energy-frame damping is related by congruence:

```text
D_Energy = E_Q^{-1/2} D_metric E_Q^{-1/2}
```

so it has the same positivity condition.

## Condition for the Active Feature Metric

The active feature Jacobian is diagonal:

```text
J_eta = diag(1, 1, cos(phi_lock), cos(chi_eb), 1).
```

Thus:

```text
K_QQ = mu_w diag(
  2,
  2,
  1 + cos^2(phi_lock),
  1 + cos^2(chi_eb),
  2
).
```

Therefore:

```text
dK_QQ/dL = mu_w diag(
  0,
  0,
  -sin(2 phi_lock) dphi_lock/dL,
  -sin(2 chi_eb) dchi_eb/dL,
  0
).
```

So:

```text
dK_QQ/dL <= 0
```

is equivalent to:

```text
sin(2 phi_lock) dphi_lock/dL >= 0
sin(2 chi_eb) dchi_eb/dL >= 0
```

This is the monotone feature-contraction condition for the active diagonal
feature metric.

## Diagnostic

Files:

- `weak_route_free_energy_frame_passivity_condition_v1.py`
- `tmp_route_free_energy_frame_passivity_condition_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_energy_frame_passivity_condition_probe.json`

The probe evaluates:

```text
K_QQ_dot <= 0
Gamma_Q >= 0
D_metric >= 0
```

and verifies the analytic balance residual:

```text
||A_Q^dagger E_Q + E_Q A_Q + E_Q_dot + D_metric||
```

## Probe Results

For the sample path:

```text
all points passive = true
k_dot_max_eig_max = 0.0
gamma_min_eig_min = 0.004617325416060022
metric_damping_min_eig_min = -0.0
metric_damping_max_eig_max = 0.01
analytic_balance_residual_max = 0.0
```

The contraction markers are positive:

```text
phi marker min = 0.0007058504762486827
chi marker min = 0.0003064199215169645
```

For a deliberately reversed velocity diagnostic:

```text
all points passive = false
k_dot_max_eig_max = 1.7933902272488071e-06
metric_damping_min_eig_min = -1.7933902272488071e-06
analytic_balance_residual_max = 0.0
```

This is important: passivity is not unconditional for arbitrary substrate
velocities.

## Interpretation

The active theorem statement should not claim global CP closure for all possible
substrate paths.

The correct theorem class is:

```text
regular substrate paths satisfying monotone feature contraction:
sin(2 phi_lock) phi_lock' >= 0
sin(2 chi_eb) chi_eb' >= 0
```

or, coordinate-free for the current kernel:

```text
dK_QQ/dL <= 0.
```

If the underlying substrate dynamics can prove this monotone contraction, the
conditional theorem becomes a theorem for that substrate class. If not, the
current active theorem is limited to paths satisfying this condition.

The existing weak substrate RHS does not prove this condition on an
unrestricted local state domain. That admissibility audit is documented in:

- `WEAK_ROUTE_FREE_SUBSTRATE_ADMISSIBILITY_2026-05-08.md`

An intrinsic monotone substrate candidate that makes the condition structural is
documented in:

- `WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_DYNAMICS_2026-05-08.md`

## Closure Separation

Core math closure:

- Advanced, not complete.
- The passivity assumption is now exactly characterized.
- It is not globally automatic for arbitrary substrate velocities.

Operational observable closure:

- Candidate remains the energy-frame reduced-density projector runtime.
- No production benchmark runner was changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. The active theorem candidate accepts the intrinsic variational substrate law;
   see `WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_ACCEPTANCE_2026-05-08.md`.
2. If a production benchmark runner is later used, compute or estimate the
   relevant `M`, `K`, and mesh size `h` for that runner.
3. Only after theorem boundary is accepted, use benchmarks as validation or
   falsification.

## Verdict

Current label: route-free physical energy-frame passivity characterization.

Full physics closure: no.

Targeted open circle: characterize the energy-frame passivity condition needed
for the joint GKSL theorem.

What was actually done: derived and tested the exact block identity reducing
energy-frame passivity to `dK_QQ/dL <= 0`, equivalently monotone contraction of
the `phi_lock` and `chi_eb` feature Jacobian entries.

Legacy/heuristic residue: none. The counterexample velocity is diagnostic-only
and proves the theorem is conditional, not benchmark-shaped.

Does this directly serve closure: yes, because it replaces an implicit
passivity assumption with an explicit necessary and sufficient condition.

Benchmark relevance: none.
