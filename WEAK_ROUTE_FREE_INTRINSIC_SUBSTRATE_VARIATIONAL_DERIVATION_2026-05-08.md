# Weak Route-Free Intrinsic Substrate Variational Derivation - 2026-05-08

## Current Label

Route-free intrinsic substrate variational derivation candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the intrinsic lock dynamics used to make
energy-frame passivity structural is merely a chosen monotone RHS, or whether it
has a theorem-level variational origin.

This document addresses only that local open circle. It does not claim full weak
closure and does not interpret benchmark behavior.

## Variational Object

For each lock angle:

```text
theta in {phi_lock, chi_eb}
```

define the lock-feature stiffness potential:

```text
V_lock(theta) = cos(theta)^2.
```

Then:

```text
dV_lock/dtheta = -sin(2 theta).
```

Let the intrinsic substrate mobility be:

```text
m(x) = mu_w [1 + q^2 + p^2 + (xi_ord - 1)^2].
```

Since:

```text
mu_w > 0
```

we have:

```text
m(x) >= 0.
```

The intrinsic lock law is the gradient flow:

```text
theta' = -m(x) dV_lock/dtheta
       =  m(x) sin(2 theta).
```

This is the same RHS implemented in:

```text
weak_route_free_intrinsic_substrate_dynamics_v1.py
```

and checked independently in:

```text
weak_route_free_intrinsic_substrate_variational_v1.py
```

## Energy Contraction

Along the intrinsic lock flow:

```text
dV_lock/dL = (dV_lock/dtheta) theta'
           = -m(x) sin(2 theta)^2
           <= 0.
```

Therefore:

```text
sin(2 theta) theta' = m(x) sin(2 theta)^2 >= 0.
```

For the active diagonal route-free feature metric:

```text
K_QQ = mu_w diag(
  2,
  2,
  1 + cos(phi_lock)^2,
  1 + cos(chi_eb)^2,
  2
)
```

this gives:

```text
dK_QQ/dL <= 0.
```

The energy-frame passivity identity is:

```text
-[A_Q^dagger E_Q + E_Q A_Q + dE_Q/dL]
  =
  [ -dK_QQ/dL   0         ]
  [ 0           2 Gamma_Q ]
```

with:

```text
Gamma_Q >= 0.
```

Thus the intrinsic variational lock flow supplies the sufficient and necessary
active-path condition for:

```text
D_Energy = -(A_E + A_E^dagger) >= 0.
```

## Why This Is A Closure-Relevant Change

The previous admissibility state was:

```text
Given an arbitrary substrate velocity, require dK_QQ/dL <= 0 externally.
```

The variational candidate changes this to:

```text
Given the intrinsic lock potential and nonnegative mobility, dK_QQ/dL <= 0
follows from the substrate evolution law.
```

This is not a benchmark-shaped suppression, route gate, static topology weight,
post-inversion damping map, or output rescaling. It is a local substrate
equation of motion whose Lyapunov functional is the same lock feature appearing
inside the Q-sector energy metric.

## Probe Result

Probe:

```text
tmp_route_free_intrinsic_substrate_variational_probe.py
```

Output:

```text
out/weak_batch17_eval_20260401/route_free_intrinsic_substrate_variational_probe.json
```

Diagnostic domain:

```text
q,p in [-0.5, 0.5]
phi_lock,chi_eb in [-1.4, 1.4]
xi_ord in [0.5, 1.5]
```

Result:

```text
state count = 55125
identity count = 110250
mobility min = 0.0025
mobility max = 0.004375
max RHS residual = 0.0
max potential identity residual = 4.336808689942018e-19
potential derivative max = -0.0
potential derivative min = -0.004371269822051023
all potential derivatives nonpositive = true
```

## Interpretation

This closes a local theorem gap in the route-free candidate:

```text
the intrinsic lock RHS is the gradient flow of V_lock(theta)=cos(theta)^2.
```

It does not by itself prove that this is the unique physically correct weak
substrate law. Accepting it remains a model-faithfulness decision:

```text
Do phi_lock and chi_eb represent stiffness coordinates whose physical substrate
relaxation should contract cos(theta)^2?
```

The active theorem candidate now accepts this law as its canonical substrate
boundary. That decision is recorded in:

```text
WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_ACCEPTANCE_2026-05-08.md
```

## Closure Separation

Core math closure:

- Advanced, not complete.
- The intrinsic substrate passivity condition now has a variational derivation.

Operational observable closure:

- Unchanged.
- The active readout remains `Tr(P_beta Tr_aux rho_joint)`.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. If a production benchmark runner is later used, compute or estimate the
   relevant `M`, `K`, and mesh size `h` for that runner.
2. Only after the theorem boundary is accepted, use benchmarks as validation or
   falsification.

## Verdict

Current label: route-free intrinsic substrate variational derivation candidate.

Full physics closure: no.

Targeted open circle: derive the intrinsic monotone lock RHS from a substrate
potential rather than leaving it as an arbitrary monotone law.

What was actually done: introduced the lock potential
`V_lock(theta)=cos(theta)^2`, showed the active RHS is its nonnegative-mobility
gradient flow, proved `dK_QQ/dL <= 0`, and validated the identity numerically.

Legacy/heuristic residue: none in this local variational object. The remaining
legacy residue is outside the active theorem source graph.

Does this directly serve closure: yes, because it turns the passivity-enforcing
substrate law into a theorem-level variational candidate.

Benchmark relevance: none.
