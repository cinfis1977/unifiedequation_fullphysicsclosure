# Weak Route-Free Energy-Frame Enlarged CP Runtime - 2026-05-08

## Current Label

Route-free physical energy-frame enlarged CP runtime candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the physical energy-frame finite auxiliary
can be coupled to the weak flavor density as a joint GKSL evolution while
preserving trace and positivity.

This is not a benchmark test and not an observable fit. It is a CP runtime
boundary test for the theorem object.

## Structural Candidate

Files:

- `weak_route_free_energy_frame_enlarged_cp_dynamics_v1.py`
- `tmp_route_free_energy_frame_enlarged_cp_dynamics_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_energy_frame_enlarged_cp_dynamics_probe.json`

The joint Hilbert space is:

```text
H_joint = H_flavor tensor H_aux
dim(H_flavor) = 3
dim(H_aux) = 11
dim(H_joint) = 33
```

The joint Hamiltonian is:

```text
H_joint =
  H_system tensor I_aux
  + I_flavor tensor H_aux
  + sum_i (S_i^dagger tensor B_i + S_i tensor B_i^dagger)
```

where:

```text
B_i(L) = sqrt(n) |0><C_E,i(L)|
n = dim(z_E) = 10
```

The auxiliary collapse operators are lifted as:

```text
L_alpha,joint = I_flavor tensor L_alpha,aux
```

The implemented propagation is piecewise non-autonomous:

```text
rho_joint(L_{k+1}) =
  exp(Delta L_k L_GKSL(L_k)) rho_joint(L_k)
```

This is the finite-grid numerical realization. The continuous theorem object is
the non-autonomous GKSL ODE:

```text
d rho_joint / dL = L_GKSL(L)(rho_joint).
```

Under finite-dimensional continuity, boundedness, and passivity assumptions,
its propagator is CPTP. This theorem boundary is recorded in:

```text
WEAK_ROUTE_FREE_CONTINUOUS_NONAUTONOMOUS_GKSL_THEOREM_2026-05-08.md
```

## Probe Results

Grid:

```text
L in [0, 2]
point count = 17
dL = 0.125
```

Appearance:

```text
auxiliary dim = 11
joint dim = 33
collapse count = 7
covariance trace = 10.0
covariance port scale = 3.1622776601683795
max joint trace error = 4.107825191113079e-15
max reduced trace error = 4.107825191113079e-15
max joint Hermiticity error = 0.0
max reduced Hermiticity error = 0.0
min joint eig = -3.556684575723887e-15
min reduced eig = 0.0
```

Disappearance:

```text
auxiliary dim = 11
joint dim = 33
collapse count = 7
covariance trace = 10.0
covariance port scale = 3.1622776601683795
max joint trace error = 5.329070518200751e-15
max reduced trace error = 5.329070518200751e-15
max joint Hermiticity error = 0.0
max reduced Hermiticity error = 0.0
min joint eig = -4.0612980072111025e-15
min reduced eig = 0.0
```

The small negative joint eigenvalues are numerical roundoff at the matrix
exponential/eigendecomposition level.

## Interpretation

The physical energy-frame auxiliary is not merely a correlation identity. It
can be inserted into a finite joint GKSL runtime with the flavor system while
preserving:

- trace
- Hermiticity
- reduced-state positivity
- joint-state positivity up to numerical roundoff

This closes a major theorem-side runtime boundary for the route-free weak
memory object.

It does not yet close the full weak model, because the production
appearance/disappearance observable construction still has to be rebuilt from
this trace-out object.

The reduced-density runtime and direct flavor-projector observable candidate is
documented in:

- `WEAK_ROUTE_FREE_ENERGY_FRAME_REDUCED_RUNTIME_2026-05-08.md`

## Closure Separation

Core math closure:

- Advanced, not complete.
- Energy-frame finite auxiliary correlation reproduction and joint CP runtime
  diagnostics are both positive.

Operational observable closure:

- Not complete.
- The old production weak bridge was not patched.
- Appearance/disappearance observables have not yet been derived from the
  energy-frame trace-out object.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. If a production benchmark runner is later used, compute or estimate the
   relevant `M`, `K`, and mesh size `h` for that runner.
2. Only after theorem-level runtime closure, run benchmarks as validation or
   falsification.

## Verdict

Current label: route-free physical energy-frame enlarged CP runtime candidate.

Full physics closure: no.

Targeted open circle: CP runtime boundary for the energy-frame exact-history
auxiliary coupled to the weak flavor density.

What was actually done: built a finite joint GKSL object on
`H_flavor tensor H_aux`, propagated it piecewise along a non-autonomous path,
verified trace/Hermiticity/positivity for joint and reduced states, and linked
the finite-grid implementation to the continuous non-autonomous GKSL theorem
boundary.

Legacy/heuristic residue: no benchmark constants, scalar gates, route tables,
synthetic suppressors, clipping, fitted windows, or tuned scales were
introduced.

Does this directly serve closure: yes, because it converts the route-free
energy-frame memory object into a CP-compatible runtime boundary.

Benchmark relevance: none.
