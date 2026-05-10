# Weak Route-Free Intrinsic Substrate Acceptance - 2026-05-08

## Current Label

Accepted intrinsic substrate law for the route-free active theorem candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the intrinsic variational lock law is an
optional admissible RHS or the accepted substrate law for the active route-free
theorem path.

Decision:

```text
The active theorem candidate accepts the intrinsic variational lock law.
```

This is a model-boundary decision, not a benchmark decision and not a claim that
the entire weak model is physically closed.

## Accepted Law

For:

```text
theta in {phi_lock, chi_eb}
```

the accepted lock potential is:

```text
V_lock(theta) = cos(theta)^2.
```

The accepted mobility is:

```text
m(x) = mu_w [1 + q^2 + p^2 + (xi_ord - 1)^2] >= 0.
```

The accepted lock dynamics are:

```text
theta' = -m(x) dV_lock/dtheta
       =  m(x) sin(2 theta).
```

## Model-Faithfulness Rationale

The potential is not imported from benchmark behavior. It is the variable lock
part of the active Q-sector stiffness metric:

```text
K_QQ = mu_w diag(
  2,
  2,
  1 + cos(phi_lock)^2,
  1 + cos(chi_eb)^2,
  2
).
```

Therefore the accepted substrate law relaxes the same lock-feature energy that
appears inside the physical Q energy metric:

```text
E_Q = diag(K_QQ, M_Q).
```

The Lyapunov identity is:

```text
dV_lock/dL = -m(x) sin(2 theta)^2 <= 0.
```

Consequently:

```text
dK_QQ/dL <= 0
```

and the energy-frame passivity condition:

```text
D_Energy = -(A_E + A_E^dagger) >= 0
```

is structural for the active theorem candidate.

## Canonical Runtime Boundary

The canonical active runtime entrypoint is:

```text
weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime
```

This wrapper fixes the substrate law to:

```text
weak_route_free_intrinsic_substrate_dynamics_v1.intrinsic_substrate_rhs
```

with parameters:

```text
RouteFreeIntrinsicSubstrateParams
```

The lower-level generic runtime:

```text
propagate_route_free_energy_frame_runtime
```

remains a numerical helper for controlled diagnostics. It is not the canonical
closure entrypoint when supplied with an arbitrary substrate RHS.

## Probe Boundary

The active theorem path probe now records:

```text
canonical_entrypoint =
weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime

canonical_substrate_law =
theta_prime = mu_w * (1 + q^2 + p^2 + (xi_ord - 1)^2) * sin(2 theta)
```

Output:

```text
out/weak_batch17_eval_20260401/route_free_active_theorem_path_probe.json
```

Current source audit:

```text
active module count = 11
forbidden symbol count = 20
finding count = 0
```

## Closure Separation

Core math closure:

- Advanced, not complete.
- The substrate law is now accepted for the active theorem candidate and
  enforced at the canonical entrypoint.

Operational observable closure:

- Candidate path exists through reduced density and flavor projectors.
- Production benchmark runners remain outside the theorem boundary.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. If a production benchmark runner is later used, compute or estimate the
   relevant `M`, `K`, and mesh size `h` for that runner.
2. Only after the theorem boundary is accepted, use benchmarks as validation or
   falsification.

## Verdict

Current label: accepted intrinsic substrate law for the route-free active
theorem candidate.

Full physics closure: no.

Targeted open circle: decide whether the intrinsic variational substrate law is
accepted for the active theorem path.

What was actually done: accepted the law because its potential is exactly the
variable lock-feature part of `K_QQ`, added a canonical intrinsic runtime
wrapper, and updated the active probe to record the canonical substrate law.

Legacy/heuristic residue: none in the accepted substrate law. Arbitrary
substrate RHS injection remains only a lower-level diagnostic helper.

Does this directly serve closure: yes, because passivity is now tied to the
accepted substrate equation rather than an external admissibility assumption.

Benchmark relevance: none.
