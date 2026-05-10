# Weak Route-Free Continuous Non-Autonomous GKSL Theorem - 2026-05-08

## Current Label

Route-free continuous non-autonomous GKSL theorem candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the route-free energy-frame runtime is only
a finite-grid product of frozen GKSL exponentials, or whether it has a
continuous non-autonomous CPTP theorem behind it.

This document closes that local theorem gap conditionally. It does not claim
full weak physics closure and does not interpret benchmark behavior.

## Finite-Dimensional Setting

Let:

```text
H_joint = H_flavor tensor H_aux
dim(H_joint) < infinity.
```

On a compact baseline interval:

```text
L in [L_0, L_1],
```

assume the active route-free construction supplies continuous bounded
coefficients:

```text
H_joint(L) = H_joint(L)^dagger
L_k(L),  k = 1,...,r.
```

Define the non-autonomous generator:

```text
G_L(rho) =
  -i [H_joint(L), rho]
  + sum_k (
      L_k(L) rho L_k(L)^dagger
      - 1/2 {L_k(L)^dagger L_k(L), rho}
    ).
```

The density evolution is:

```text
d rho / dL = G_L(rho),
rho(L_0) = rho_0.
```

## Theorem

If `H_joint(L)` and `L_k(L)` are continuous and bounded on `[L_0,L_1]`, then:

1. The linear ODE has a unique norm-continuous propagator:

```text
Phi(L,s),  L >= s.
```

2. `Phi(L,s)` is trace preserving.

3. `Phi(L,s)` is Hermiticity preserving.

4. `Phi(L,s)` is completely positive.

Therefore:

```text
rho_0 >= 0, Tr rho_0 = 1
```

implies:

```text
Phi(L,L_0)(rho_0) >= 0,
Tr Phi(L,L_0)(rho_0) = 1.
```

## Proof Sketch

Existence and uniqueness follow from finite-dimensional linear ODE theory,
because `G_L` is a continuous bounded linear operator on the matrix space.

Trace preservation follows pointwise from:

```text
Tr G_L(rho) = 0.
```

Hermiticity preservation follows pointwise because the commutator and
dissipator map Hermitian matrices to Hermitian matrices.

Complete positivity follows by approximation. For any partition:

```text
L_0 = t_0 < t_1 < ... < t_N = L,
```

define the frozen product:

```text
Phi_P(L,L_0) =
  exp((t_N-t_{N-1}) G_{t_{N-1}})
  ...
  exp((t_1-t_0) G_{t_0}).
```

Each factor is a finite-dimensional GKSL semigroup map and is CPTP. Hence each
finite product is CPTP. The non-autonomous propagator is the norm limit of
these products as the mesh size goes to zero. In finite dimension, the cone of
completely positive maps and the trace-preserving affine subspace are closed.
Therefore the limit propagator is CPTP.

## Application To The Active Weak Route-Free Path

The active path supplies:

```text
H_joint(L) =
  H_SM(L,E) tensor I_aux
  + I_flavor tensor H_aux,eff(L)
  + sum_i (S_i^dagger tensor B_i(L) + S_i tensor B_i(L)^dagger)
```

and:

```text
L_k,joint(L) = I_flavor tensor L_k,aux(L).
```

Under the active assumptions:

```text
x(L) is differentiable,
H_SM(L,E) is continuous,
E_Q(L) is positive definite,
D_Energy(L) = -(A_E(L)+A_E(L)^dagger) >= 0,
```

the finite-dimensional matrices entering the joint generator are continuous on
compact intervals. The intrinsic variational substrate candidate makes
`D_Energy(L) >= 0` structural by giving:

```text
dK_QQ/dL <= 0.
```

Therefore the continuous active joint weak evolution is CPTP under the theorem
assumptions.

## Relation To The Implemented Runtime

The implemented runtime:

```text
weak_route_free_energy_frame_enlarged_cp_dynamics_v1.py
```

uses the frozen product:

```text
rho(L_{k+1}) = exp(Delta L_k G_{L_k}) rho(L_k).
```

This finite-grid implementation is not the definition of the theorem. It is a
CPTP-preserving numerical approximation to the continuous non-autonomous
propagator. Each frozen step is CPTP by GKSL form, so the implementation remains
trace preserving and positive up to numerical roundoff at every finite grid
resolution.

The frozen-step convergence/error boundary is recorded in:

```text
WEAK_ROUTE_FREE_FROZEN_STEP_ERROR_BOUND_2026-05-08.md
```

## Closure Separation

Core math closure:

- Advanced, not complete.
- The active joint route-free evolution now has a continuous non-autonomous
  CPTP theorem under explicit regularity and passivity assumptions.

Operational observable closure:

- Unchanged.
- Reduced probabilities are still read by `Tr(P_beta Tr_aux rho_joint)`.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. If a production benchmark runner is later used, compute or estimate the
   relevant `M`, `K`, and mesh size `h` for that runner.
2. Only after the theorem boundary is accepted, use benchmarks as validation or
   falsification.

## Verdict

Current label: route-free continuous non-autonomous GKSL theorem candidate.

Full physics closure: no.

Targeted open circle: convert the finite-grid GKSL runtime boundary into a
continuous non-autonomous CPTP theorem statement.

What was actually done: stated the finite-dimensional theorem, proof mechanism,
active-path assumptions, and relationship between the continuous propagator and
the implemented frozen-step runtime.

Legacy/heuristic residue: none in this theorem object. It does not introduce
routes, gates, benchmark anchors, output rescaling, or fitted suppressors.

Does this directly serve closure: yes, because it removes the need to treat the
finite-grid implementation as the mathematical object itself.

Benchmark relevance: none.
