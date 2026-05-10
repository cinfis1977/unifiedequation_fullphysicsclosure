# Weak Route-Free Theorem Candidate - Paper Final Insert - 2026-05-08

## Status

Current label:

```text
route-free active weak theorem candidate with accepted intrinsic substrate law
```

Full physics closure:

```text
no
```

Benchmark result:

```text
none
```

This insert records the current theorem-side weak construction. It is not a
benchmark claim and not a claim that the full weak model is physically closed.

## Canonical Active Boundary

The canonical active theorem entrypoint is:

```text
weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime
```

The active source graph is audited by:

```text
weak_route_free_active_theorem_path_v1.assert_active_theorem_path_clean
```

Current audit output:

```text
out/weak_batch17_eval_20260401/route_free_active_theorem_path_probe.json
```

Current result:

```text
active module count = 11
forbidden symbol count = 20
finding count = 0
```

Legacy files are preserved only as diagnostic artifacts. They are not theorem
objects and cannot support closure claims.

## Kernel And Exact History

Let:

```text
H_f = C^3
E = directed flavor edges
x(L) = (q,p,phi_lock,chi_eb,xi_ord)
eta(x) = (q,p,sin(phi_lock),sin(chi_eb),xi_ord-1)
```

The route-free Q metric is:

```text
K_QQ = mu_w (I + J_eta^T J_eta).
```

The exact Q-sector first-order system is:

```text
z = (q_Q,v_Q)

A_Q =
  [ 0              I              ]
  [ -M_Q^{-1}K_QQ  -M_Q^{-1}(Gamma_Q+B_Q) ]
```

The exact Q-sector history kernel is:

```text
N_Q(L,s) = C_EQ(L) U_Q(L,s) S_Q(s) C_EQ(s)^dagger.
```

The Schur resolvent remains a kernel diagnostic. Appearance and disappearance
observables are not extracted from `R_E`.

## Energy Frame

The physical Q energy metric is:

```text
E_Q(L) = diag(K_QQ(L),M_Q(L)).
```

The physical covariance is:

```text
S_Q(L) = E_Q(L)^{-1}.
```

In the energy frame:

```text
z_E = E_Q^{1/2} z
S_E = I.
```

The moving-frame generator is:

```text
A_E =
  E_Q^{1/2} A_Q E_Q^{-1/2}
  + d(E_Q^{1/2})/dL E_Q^{-1/2}.
```

The exact passivity identity is:

```text
-[A_Q^dagger E_Q + E_Q A_Q + dE_Q/dL]
  =
  [ -dK_QQ/dL   0         ]
  [ 0           2 Gamma_Q ].
```

Since `Gamma_Q >= 0`, energy-frame passivity is equivalent to:

```text
dK_QQ/dL <= 0.
```

## Accepted Intrinsic Substrate Law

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

The accepted substrate dynamics are:

```text
theta' = -m(x) dV_lock/dtheta
       =  m(x) sin(2 theta).
```

Therefore:

```text
dV_lock/dL = -m(x) sin(2 theta)^2 <= 0
```

and:

```text
dK_QQ/dL <= 0.
```

Thus passivity is structural for the accepted active theorem candidate.

## Finite Auxiliary And Continuous GKSL

Let:

```text
n = dim(z_E)
H_aux = C |0> direct_sum C^n
rho_aux = diag(0,I_n/n)
```

For energy-frame output rows `C_E,i`, define:

```text
B_i = sqrt(n) |0><C_E,i|.
```

The `sqrt(n)` factor is not fitted. It exactly converts the normalized
auxiliary density `I_n/n` into the unnormalized covariance `S_E=I`.

The joint Hamiltonian is:

```text
H_joint =
  H_SM tensor I_aux
  + I_flavor tensor H_aux,eff
  + sum_i (S_i^dagger tensor B_i + S_i tensor B_i^dagger).
```

The joint collapse operators are:

```text
L_k,joint = I_flavor tensor L_k,aux.
```

The continuous non-autonomous GKSL equation is:

```text
d rho_joint / dL =
  -i[H_joint(L),rho_joint]
  + sum_k (L_k rho_joint L_k^dagger
           - 1/2 {L_k^dagger L_k,rho_joint}).
```

In finite dimension, if the coefficients are continuous and bounded, this
equation has a CPTP propagator. The implemented frozen-step runtime is a
CPTP-preserving numerical approximation:

```text
rho(L_{k+1}) = exp((L_{k+1}-L_k) G_{L_k}) rho(L_k).
```

If:

```text
||G_L|| <= M
||G_L - G_s|| <= K |L-s|
h = max step size
T = L_1-L_0
```

then:

```text
||Phi - Phi_h|| <= (1/2) T K h exp(2 M T).
```

For the active sample path with `T=2.0`, `h=0.125`, and Frobenius Liouvillian
norm:

```text
appearance M = 7.958271428279546
appearance K = 0.2907410965671597
appearance conservative bound = 2428565964679.7124

disappearance M = 7.958455412289114
disappearance K = 0.29077734194001637
disappearance conservative bound = 2430656872902.199
```

The bound is finite but extremely conservative. It records convergence order,
not a tight accuracy certificate for the current mesh.

Nested-grid self-convergence of the active sample path gives:

```text
appearance:
  9 -> 17 max reduced rho error = 0.0005231578838651247
  17 -> 33 max reduced rho error = 0.0002575464269163521
  empirical order = 1.0224138783548418

disappearance:
  9 -> 17 max reduced rho error = 0.0005231567383665308
  17 -> 33 max reduced rho error = 0.00025754587941066536
  empirical order = 1.022413786408089
```

This is consistent with first-order frozen-step convergence and is not a
benchmark metric.

## Observable Readout

The reduced flavor density is:

```text
rho_f(L) = Tr_aux rho_joint(L).
```

Appearance and disappearance probabilities are direct flavor projector
readouts:

```text
P_{alpha -> beta}(L) = Tr(P_beta rho_f(L)).
```

No route table, static topology, connection gate, benchmark anchor, scalar
suppressor, output rescaling, or old bridge `H_geo` injection is used.

## Validation Artifacts

The current route-free active theorem probe records:

```text
canonical_entrypoint =
weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime

canonical_substrate_law =
theta_prime = mu_w * (1 + q^2 + p^2 + (xi_ord - 1)^2) * sin(2 theta)
```

Smoke results:

```text
appearance max reduced trace error = 1.3322676295501878e-15
appearance min reduced eig = 0.0
appearance final target probability = 0.004907275040637661

disappearance max reduced trace error = 6.217248937900877e-15
disappearance min reduced eig = 0.0
disappearance final target probability = 0.9919248212964812
```

The small negative joint eigenvalues in diagnostics are numerical roundoff.

The theorem-side closure gate is:

```text
tmp_route_free_closure_gate_probe.py
```

Output:

```text
out/weak_batch17_eval_20260401/route_free_closure_gate_probe.json
```

Current result:

```text
gate_pass = true
failure_count = 0
full_physics_closure = false
benchmark_ran = false
```

This gate checks the active source graph, accepted substrate law,
variational/passivity artifacts, active runtime smoke, frozen-step diagnostics,
required documents, artifact SHA256/mtime provenance, freshness against producer
scripts and active source files, and legacy quarantine boundary.

Freshness:

```text
active_path = true
intrinsic_dynamics = true
variational = true
frozen_bound = true
frozen_refinement = true
```

## Closure Separation

Core math closure:

- Advanced, not complete.
- A route-free exact-history energy-frame theorem candidate exists.
- The accepted intrinsic substrate law makes passivity structural.
- Continuous GKSL and frozen-step error boundaries are recorded.

Operational observable closure:

- Candidate exists through partial trace and flavor projectors.
- Old production benchmark runners remain legacy diagnostics.

Benchmark result:

- The first route-free T2K validation proxy is negative and is recorded as
  falsification/localization, not tuning input.
- The physical unit handoff audit localizes the failure to excessive
  physical-baseline auxiliary action.
- The identified structural residue is HS normalization of the SM feature
  pullback inside `weak_route_free_kernel_core_v1.py`; the active fix preserves
  physical SM feature magnitudes.
- After the physical feature pullback fix, the route-free T2K representative
  validation proxy gives `combined_improvement_proxy = 0.01687366989807837` and
  `route_free_better_than_sm_proxy = true`.
- The active runtime was separated from global correlation-reproduction
  diagnostics so physical-baseline propagation depends only on local
  energy-frame GKSL points.
- Broad NOvA/MINOS/T2K validation using the canonical route-free runtime gives
  `combined_count_plus_t2k_penalty_improvement = 0.00506110767504675` on the
  representative-energy proxy.
- A direct `expm_multiply` Liouvillian-step fallback was tested and rejected as
  too slow for the current dense 1089-dimensional runtime; production-grade
  step control remains an open numerical-analysis item.
- The 2026-05-09 numerical runtime status records that the theorem gate is
  green, but a fresh broad-validation rerun did not complete within the
  one-hour command timeout after semigroup-action experiments.

## Remaining Boundary Items

1. Prove at paper level that the physical SM feature pullback, rather than the
   normalized direction bundle, is the model-faithful exact-history object.
2. Replace representative-energy validation with full binned convolution or
   better-curated official likelihood proxies where available.
3. If a production benchmark runner is later used, rerun the same `M`, `K`,
   `h`, and nested-grid diagnostics on that runner grid.
4. After the theorem boundary is accepted, use benchmarks only as validation or
   falsification.

## Source Documents

```text
WEAK_ROUTE_FREE_ACTIVE_THEOREM_STATEMENT_2026-05-08.md
WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_ACCEPTANCE_2026-05-08.md
WEAK_ROUTE_FREE_CONTINUOUS_NONAUTONOMOUS_GKSL_THEOREM_2026-05-08.md
WEAK_ROUTE_FREE_FROZEN_STEP_ERROR_BOUND_2026-05-08.md
WEAK_ROUTE_FREE_LEGACY_QUARANTINE_BOUNDARY_2026-05-08.md
WEAK_ROUTE_FREE_CLOSURE_GATE_2026-05-08.md
WEAK_ROUTE_FREE_T2K_VALIDATION_ADAPTER_2026-05-08.md
WEAK_ROUTE_FREE_PHYSICAL_UNIT_HANDOFF_AUDIT_2026-05-08.md
WEAK_ROUTE_FREE_PHYSICAL_FEATURE_PULLBACK_FIX_2026-05-08.md
WEAK_ROUTE_FREE_RUNTIME_CORRELATION_SEPARATION_2026-05-08.md
WEAK_ROUTE_FREE_BROAD_VALIDATION_2026-05-08.md
WEAK_ROUTE_FREE_STABLE_LIOUVILLIAN_STEP_2026-05-09.md
WEAK_ROUTE_FREE_NUMERICAL_RUNTIME_STATUS_2026-05-09.md
```
