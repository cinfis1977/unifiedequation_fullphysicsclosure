# Weak Route-Free Intrinsic Substrate Dynamics - 2026-05-08

## Current Label

Route-free intrinsic monotone substrate dynamics candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the energy-frame passivity condition:

```text
dK_QQ/dL <= 0
```

must remain an external admissible-path assumption, or can be made intrinsic to
the weak substrate dynamics.

The previous audit showed that the legacy weak lock RHS:

```text
phi_lock' = omega_lock + c_q q + c_p p
chi_eb'  = delta_k_eb + c_phi sin(phi_lock) + c_chi q
```

does not guarantee the condition on an unrestricted local state domain.

## Structural Candidate

Files:

- `weak_route_free_intrinsic_substrate_dynamics_v1.py`
- `weak_route_free_intrinsic_substrate_variational_v1.py`
- `tmp_route_free_intrinsic_substrate_dynamics_probe.py`
- `tmp_route_free_intrinsic_substrate_variational_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_intrinsic_substrate_dynamics_probe.json`
- `out/weak_batch17_eval_20260401/route_free_intrinsic_substrate_variational_probe.json`

The intrinsic lock dynamics are:

```text
m(L,x) = mu_w [1 + q^2 + p^2 + (xi_ord - 1)^2]

phi_lock' = m(L,x) sin(2 phi_lock)
chi_eb'  = m(L,x) sin(2 chi_eb)
```

where:

```text
m(L,x) >= 0
```

by construction.

This is not a post-hoc correction to velocity and not a sign projection. It is
the gradient flow of the lock-feature stiffness:

```text
V(theta) = cos^2(theta)
theta' = m sin(2 theta)
dV/dL = -m sin^2(2 theta) <= 0.
```

Therefore:

```text
sin(2 theta) theta' = m sin^2(2 theta) >= 0
```

and hence:

```text
dK_QQ/dL <= 0.
```

The variational derivation is recorded in:

```text
WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_VARIATIONAL_DERIVATION_2026-05-08.md
```

The active theorem path accepts this variational law as its canonical substrate
law. That acceptance boundary is recorded in:

```text
WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_ACCEPTANCE_2026-05-08.md
```

Its local potential is:

```text
V_lock(theta) = cos(theta)^2
theta' = -m(x) dV_lock/dtheta
       =  m(x) sin(2 theta).
```

## Probe Results

The unrestricted diagnostic grid:

```text
q,p in [-0.5, 0.5]
phi_lock,chi_eb in [-1.4, 1.4]
xi_ord in [0.5, 1.5]
point count = 55125
```

Result:

```text
all points admissible = true
all points energy contracting = true
phi marker min = 0.0
chi marker min = 0.0
phi energy derivative max = -0.0
chi energy derivative max = -0.0
```

Path passivity:

```text
appearance all points passive = true
disappearance all points passive = true
analytic balance residual max = 0.0
```

Canonical active theorem path probe after adding this module:

```text
active module count = 11
forbidden symbol count = 20
finding count = 0
```

Runtime smoke with intrinsic substrate dynamics:

Appearance:

```text
max reduced trace error = 1.3322676295501878e-15
max joint trace error = 1.1102230246251565e-15
min reduced density eig = 0.0
min joint density eig = -6.150159473858636e-16
target probability final = 0.004907275040637661
```

Disappearance:

```text
max reduced trace error = 6.217248937900877e-15
max joint trace error = 6.217248937900877e-15
min reduced density eig = 0.0
min joint density eig = -1.4303936529532949e-15
target probability final = 0.9919248212964812
```

The small negative joint eigenvalues are numerical roundoff.

Variational identity probe:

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

For the intrinsic lock dynamics, monotone feature contraction is no longer an
external admissible-path condition. It follows from the substrate evolution law:

```text
d/dL cos^2(phi_lock) <= 0
d/dL cos^2(chi_eb) <= 0
```

This closes the passivity proof obligation for the intrinsic substrate
candidate. The active theorem path now accepts this substrate dynamics as its
model-boundary law, but this does not automatically close the full weak model.

## Closure Separation

Core math closure:

- Advanced, not complete.
- The energy-frame passivity condition is intrinsic for this substrate
  candidate.
- The candidate is source-audited inside the canonical active theorem path.

Operational observable closure:

- Candidate remains the energy-frame reduced-density projector runtime.
- No production benchmark runner was changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. If a production benchmark runner is later used, compute or estimate the
   relevant `M`, `K`, and mesh size `h` for that runner.
2. Only after theorem boundary is accepted, use benchmarks as validation or
   falsification.

## Verdict

Current label: accepted route-free intrinsic monotone substrate dynamics for
the active theorem candidate.

Full physics closure: no.

Targeted open circle: make energy-frame passivity intrinsic to substrate
dynamics rather than an external admissible-path condition.

What was actually done: added lock dynamics
`theta' = mu_w(1 + q^2 + p^2 + (xi_ord - 1)^2) sin(2 theta)`, derived it as
the gradient flow of `V_lock(theta)=cos(theta)^2`, proved it makes
`dK_QQ/dL <= 0`, accepted it as the canonical active theorem substrate law, and
verified source-audit, passivity, variational identity, and CP runtime smoke.

Legacy/heuristic residue: none in the active theorem source graph. This is a
candidate replacement dynamics, not a benchmark-shaped correction.

Does this directly serve closure: yes, because it converts the main CP
passivity condition from an external admissibility assumption into a structural
consequence of the proposed substrate law.

Benchmark relevance: none.
