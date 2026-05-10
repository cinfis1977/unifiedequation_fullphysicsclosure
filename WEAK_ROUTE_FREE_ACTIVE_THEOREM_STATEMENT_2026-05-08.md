# Weak Route-Free Active Theorem Statement - 2026-05-08

## Current Label

Conditional route-free physical energy-frame theorem statement.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is to turn the source-audited active weak path into a
clear theorem-level mathematical statement:

```text
route-free kernel core
-> exact Q-sector history
-> physical energy-frame auxiliary
-> joint GKSL dynamics
-> partial trace
-> flavor-projector probability
```

This document is intended to be integrable into `paper_final.md` after the
remaining proof obligations are closed.

## Objects

### Flavor and Directed Edge Space

Let:

```text
H_f = C^3
```

with flavor basis projectors:

```text
P_a = |a><a|,  a in {0,1,2}.
```

Let the directed edge set be:

```text
E = {(0,1),(1,0),(0,2),(2,0),(1,2),(2,1)}
```

and let:

```text
|b><a|
```

denote the directed edge operator from source flavor `a` to target flavor `b`.

For a measured channel `(alpha -> beta)`, the active edge operators are:

```text
appearance:
  S_1 = |beta><alpha|
  S_2 = |alpha><beta|

disappearance:
  S_i = all directed edges entering or leaving alpha, excluding alpha -> alpha
```

This is not a route table. It is the definition of the measured source/target
flavor sector.

### Substrate Path

Let:

```text
x(L) in R^5
H_SM(L,E) = H_SM(L, x(L), E)
```

be a differentiable substrate path and standard weak flavor Hamiltonian input.

The route-free substrate feature map is:

```text
eta(x) = (q, p, sin(phi_lock), sin(chi_eb), xi_ord - 1)
J_eta(x) = d eta / d x
```

The path velocity enters through:

```text
u_eta(L) = J_eta(x(L)) dx/dL.
```

### Route-Free Kernel Core

For fixed energy `E` and weak coupling scale `mu_w > 0`, define:

```text
omega = 1.267 / E
M_E = I
M_Q = I
K_EE = mu_w (I + Delta_E)
K_QQ = mu_w (I + J_eta^T J_eta)
Gamma_Q = mu_w (I + J_eta^T J_eta)
B_Q = (mu_w/2) (eta u_eta^T - u_eta eta^T)
```

where `Delta_E` is the directed-edge Laplacian.

The SM feature lift gives:

```text
C_x = edge_lift(SM feature operators) J_eta
K_EQ = mu_w C_x
```

The Schur objects are:

```text
D_E = K_EE - omega^2 M_E + i omega (Gamma_E + B_E)
D_Q = K_QQ - omega^2 M_Q + i omega (Gamma_Q + B_Q)
Sigma_E = K_EQ D_Q^{-1} K_EQ^dagger
R_E = (D_E - Sigma_E)^{-1}
```

Important separation:

```text
R_E is retained as a kernel diagnostic object.
The active theorem path does not extract appearance/disappearance observables
from R_E.
```

The old observable maps:

```text
R_E Sigma_E R_E
h_geo_from_edge_covariance
lindblad_family_from_edge_covariance
```

are not active theorem objects.

## Exact Q-Sector History

Define the Q-sector first-order state:

```text
z = (q_Q, v_Q)
```

and:

```text
A_Q =
  [ 0              I              ]
  [ -M_Q^{-1}K_QQ  -M_Q^{-1}(Gamma_Q + B_Q) ]

B_QE =
  [ 0                 ]
  [ M_Q^{-1}K_EQ^dagger ]

C_EQ =
  [ K_EQ  0 ]
```

For a source time `s` and observation time `L`, the exact Q-sector force-noise
kernel is:

```text
N_Q(L,s) = C_EQ(L) U_Q(L,s) S_Q(s) C_EQ(s)^dagger
```

where:

```text
d/dL U_Q(L,s) = A_Q(L) U_Q(L,s),  U_Q(s,s)=I.
```

## Physical Energy Frame

Define the physical Q energy metric:

```text
E_Q(L) = diag(K_QQ(L), M_Q(L)).
```

The physical Q covariance is:

```text
S_Q(L) = E_Q(L)^{-1}.
```

Move to the energy frame:

```text
z_E(L) = E_Q(L)^{1/2} z(L).
```

Then:

```text
S_E(L) = E_Q(L)^{1/2} S_Q(L) E_Q(L)^{1/2} = I.
```

The energy-frame generator is:

```text
A_E(L) =
  E_Q(L)^{1/2} A_Q(L) E_Q(L)^{-1/2}
  + d(E_Q(L)^{1/2})/dL E_Q(L)^{-1/2}.
```

The energy-frame output rows for channel operators `S_i` are:

```text
C_E,i(L) = <S_i| C_EQ(L) E_Q(L)^{-1/2}.
```

## Passivity Condition

The active theorem path requires the energy-frame damping matrix:

```text
D_Energy(L) = -(A_E(L) + A_E(L)^dagger)
```

to satisfy:

```text
D_Energy(L) >= 0
```

along the substrate path.

For the active kernel this condition is exactly characterized. The Q-sector
energy balance reduces to:

```text
-[A_Q^dagger E_Q + E_Q A_Q + dE_Q/dL]
  =
  [ -dK_QQ/dL   0         ]
  [ 0           2 Gamma_Q ]
```

Since:

```text
Gamma_Q = mu_w (I + J_eta^T J_eta) >= 0
```

the necessary and sufficient condition is:

```text
dK_QQ/dL <= 0.
```

For the active diagonal feature metric this is equivalent to:

```text
sin(2 phi_lock) dphi_lock/dL >= 0
sin(2 chi_eb) dchi_eb/dL >= 0.
```

This condition is not globally automatic for arbitrary substrate velocities.
It is documented in:

```text
WEAK_ROUTE_FREE_ENERGY_FRAME_PASSIVITY_CONDITION_2026-05-08.md
```

It is numerically verified on the current diagnostic paths in:

```text
out/weak_batch17_eval_20260401/route_free_energy_frame_cp_probe.json
```

with:

```text
all_points_gksl_passive = true
```

for appearance and disappearance probes.

The intrinsic substrate candidate makes the condition structural by assigning
the lock variables the variational flow:

```text
V_lock(theta) = cos(theta)^2
m(x) = mu_w [1 + q^2 + p^2 + (xi_ord - 1)^2] >= 0
theta' = -m(x) dV_lock/dtheta
       =  m(x) sin(2 theta).
```

Then:

```text
dV_lock/dL = -m(x) sin(2 theta)^2 <= 0
```

and therefore:

```text
dK_QQ/dL <= 0.
```

This is documented in:

```text
WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_DYNAMICS_2026-05-08.md
WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_VARIATIONAL_DERIVATION_2026-05-08.md
```

The variational module is a proof/diagnostic helper, not an additional active
runtime dependency in the canonical source graph.

The active theorem candidate accepts this intrinsic variational law as its
canonical substrate law. Closure claims use:

```text
weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime
```

This boundary is recorded in:

```text
WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_ACCEPTANCE_2026-05-08.md
```

## Finite Auxiliary Realization

Let:

```text
n = dim(z_E).
H_aux = C |0> direct_sum C^n.
rho_aux = diag(0, I_n / n).
```

For each channel output row `C_E,i(L)`, define the bath lowering operator:

```text
B_i(L) = sqrt(n) |0><C_E,i(L)|.
```

The factor `sqrt(n)` is not a fitted scale. It is exactly the normalization
needed to represent the unnormalized covariance:

```text
S_E = I
```

using the normalized density:

```text
rho_aux = I_n / n
```

on the excited auxiliary block.

From:

```text
D_Energy(L) >= 0
```

choose collapse rows `L_k(L)` such that:

```text
sum_k L_k(L)^dagger L_k(L) = D_Energy(L).
```

Let:

```text
H_aux,eff(L) = (i/2) (A_E(L) - A_E(L)^dagger)
```

on the excited auxiliary block, extended by zero on `|0>`.

Then:

```text
A_E(L) =
  -i H_aux,eff(L) - (1/2) sum_k L_k(L)^dagger L_k(L)
```

on the excited block.

## Joint GKSL Runtime

Define the joint Hilbert space:

```text
H_joint = H_f tensor H_aux.
```

Let:

```text
H_f(L) = H_SM(L,E)
```

in the active theorem path. The old bridge `H_geo` is not injected.

The joint Hamiltonian is:

```text
H_joint(L) =
  H_f(L) tensor I_aux
  + I_f tensor H_aux,eff(L)
  + sum_i (S_i^dagger tensor B_i(L) + S_i tensor B_i(L)^dagger).
```

The joint collapse operators are:

```text
L_k,joint(L) = I_f tensor L_k(L).
```

The continuous non-autonomous joint density evolves by:

```text
d rho_joint / dL =
  -i [H_joint(L), rho_joint]
  + sum_k (
      L_k,joint rho_joint L_k,joint^dagger
      - 1/2 {L_k,joint^dagger L_k,joint, rho_joint}
    ).
```

Under finite-dimensional continuity, boundedness, and passivity assumptions,
this continuous non-autonomous GKSL equation has a CPTP propagator. The theorem
is recorded in:

```text
WEAK_ROUTE_FREE_CONTINUOUS_NONAUTONOMOUS_GKSL_THEOREM_2026-05-08.md
```

For finite grids, the implemented runtime uses piecewise-frozen exact GKSL
exponentials as a CPTP-preserving numerical approximation. Each finite step is
completely positive and trace preserving.

## Theorem Statement

### Theorem 1: Energy-Frame Correlation Reproduction

Assume:

1. `x(L)` and `H_SM(L,E)` are sufficiently regular.
2. `E_Q(L)` is positive definite.
3. The energy-frame propagator `U_E(L,s)` is generated by `A_E(L)`.

Then the energy-frame Q-sector force-noise kernel is:

```text
N_E(L,s) = C_E(L) U_E(L,s) I C_E(s)^dagger.
```

The finite auxiliary regression with:

```text
rho_aux = diag(0, I_n/n)
B_i = sqrt(n) |0><C_E,i|
```

reproduces the same kernel:

```text
Tr_aux[ B_i(L) Phi_aux(L,s)(rho_aux B_j(s)^dagger) ]
  = [N_E(L,s)]_{ij}.
```

Current numerical diagnostic:

```text
regression relative residual ~ 1e-15
```

for both appearance and disappearance sample paths.

### Theorem 2: Conditional Continuous Joint CP Runtime

Assume additionally:

```text
D_Energy(L) = -(A_E(L) + A_E(L)^dagger) >= 0
```

along the path, and assume the active finite-dimensional coefficients are
continuous and bounded on the compact baseline interval.

Then the joint generator above is GKSL at each `L`, and the continuous
non-autonomous propagator is CPTP:

```text
rho_joint(L_0) -> rho_joint(L).
```

Consequently:

```text
rho_joint(L) >= 0
Tr rho_joint(L) = 1
```

up to numerical error in implementation.

The implemented finite-grid runtime is the frozen-product approximation:

```text
rho_joint(L_{k+1}) =
  exp((L_{k+1}-L_k) G_{L_k}) rho_joint(L_k).
```

Each frozen step is CPTP. The continuous theorem is the norm-limit object; the
finite runtime is the operational discretization.

If the active generator is Lipschitz with:

```text
||G_L|| <= M
||G_L - G_s|| <= K |L-s|
```

then the frozen-step approximation satisfies the conservative global bound:

```text
||Phi - Phi_h|| <= (1/2) T K h exp(2 M T).
```

This numerical theorem boundary is recorded in:

```text
WEAK_ROUTE_FREE_FROZEN_STEP_ERROR_BOUND_2026-05-08.md
```

The active sample-path diagnostic gives finite `M`, `K`, and `h` values, but
the resulting Gronwall bound is very conservative. It should be read as a
convergence-bound diagnostic, not as a tight production accuracy certificate.
Nested-grid self-convergence gives empirical order about `1.02` for both
appearance and disappearance on the active sample path, consistent with the
left-frozen first-order theorem.

### Theorem 3: Reduced Flavor Probability Readout

Define:

```text
rho_f(L) = Tr_aux rho_joint(L).
```

Since partial trace is CPTP:

```text
rho_f(L) >= 0
Tr rho_f(L) = 1.
```

For source flavor `alpha` and target flavor `beta`, define:

```text
P_{alpha -> beta}(L) = Tr(P_beta rho_f(L)).
```

Then:

```text
0 <= P_{alpha -> beta}(L) <= 1.
```

This is the active operational probability object. It does not use:

```text
route tables
static topology
connection gates
benchmark anchors
resolvent-derived appearance observables
old bridge H_geo injection
```

## Proof Sketch

1. The Q-sector second-order equation is exactly rewritten as a finite
   first-order linear system `A_Q`.
2. The physical covariance `S_Q = E_Q^{-1}` becomes identity after the energy
   coordinate transform.
3. The moving-frame connection

```text
d(E_Q^{1/2})/dL E_Q^{-1/2}
```

is required for path equivalence.
4. With `S_E = I`, the finite auxiliary density `I_n/n` and bath ports
   `sqrt(n) |0><C_E,i|` reproduce the unnormalized identity covariance exactly.
5. If `D_Energy >= 0`, the energy-frame generator is passive and can be
   represented by a Hamiltonian plus collapse rows.
6. Tensoring this auxiliary GKSL system with the flavor Hamiltonian and
   interaction Hamiltonian gives a finite joint GKSL generator.
7. Partial trace gives a positive trace-one reduced flavor density.
8. Flavor projectors give probabilities in `[0,1]`.

## Code Boundary

Canonical active entrypoint:

```text
weak_route_free_active_theorem_path_v1.py
```

Active source graph:

```text
weak_route_free_kernel_core_v1.py
weak_route_free_exact_history_kernel_v1.py
weak_route_free_cp_dilation_v1.py
weak_route_free_response_noise_split_v1.py
weak_route_free_physical_q_covariance_v1.py
weak_route_free_energy_frame_cp_helpers_v1.py
weak_route_free_energy_frame_cp_v1.py
weak_route_free_energy_frame_auxiliary_reproduction_v1.py
weak_route_free_energy_frame_enlarged_cp_dynamics_v1.py
weak_route_free_energy_frame_runtime_v1.py
weak_route_free_intrinsic_substrate_dynamics_v1.py
```

Source audit:

```text
out/weak_batch17_eval_20260401/route_free_active_theorem_path_probe.json
```

Current result:

```text
active module count = 11
forbidden symbol count = 20
finding count = 0
```

## Closure Separation

Core math closure:

- Advanced, not complete.
- A conditional theorem statement now exists for the active source-audited
  route-free energy-frame path.

Operational observable closure:

- Candidate exists.
- The operational probability is `Tr(P_beta Tr_aux rho_joint)`.
- Old production benchmark runners are not replaced by this document.

Benchmark result:

- None.
- No benchmark was run or interpreted.

Closure gate:

```text
out/weak_batch17_eval_20260401/route_free_closure_gate_probe.json
gate_pass = true
failure_count = 0
full_physics_closure = false
benchmark_ran = false
```

The gate records SHA256/mtime provenance and verifies required JSON artifacts
are fresh relative to their producer probes and active source files.

## Remaining Proof Obligations

1. Derive the physical length/unit handoff for the route-free auxiliary
interaction before interpreting physical-baseline T2K/NOvA/MINOS validation.
The first route-free T2K validation proxy is negative and is documented in
`WEAK_ROUTE_FREE_T2K_VALIDATION_ADAPTER_2026-05-08.md`.
The first operator-action audit localizes the failure to this handoff and is
documented in `WEAK_ROUTE_FREE_PHYSICAL_UNIT_HANDOFF_AUDIT_2026-05-08.md`.
The active physical feature pullback fix removes HS normalization of SM feature
operators and is documented in
`WEAK_ROUTE_FREE_PHYSICAL_FEATURE_PULLBACK_FIX_2026-05-08.md`.
The refreshed gate after this change has `gate_pass = true` and
`failure_count = 0`. The refreshed representative T2K validation proxy has
`combined_improvement_proxy = 0.01687366989807837`.
The active runtime/correlation diagnostic separation is documented in
`WEAK_ROUTE_FREE_RUNTIME_CORRELATION_SEPARATION_2026-05-08.md`.
The active finite-step Liouvillian semigroup-action implementation is
documented in `WEAK_ROUTE_FREE_STABLE_LIOUVILLIAN_STEP_2026-05-09.md`.

2. If production benchmark runners are later used for validation, rerun the
same `M`, `K`, `h`, and nested-grid diagnostics on those runner grids.

3. Only after the theorem boundary is accepted, use benchmarks as validation or
falsification.

## Verdict

Current label: conditional route-free physical energy-frame theorem statement.

Full physics closure: no.

Targeted open circle: written theorem-level structure for the canonical active
weak path.

What was actually done: stated the active objects, assumptions, CP auxiliary,
continuous joint GKSL runtime, partial trace, probability readout, proof sketch,
intrinsic variational passivity candidate, and remaining proof obligations.

Legacy/heuristic residue: none in the active source graph according to the
current source audit. Legacy code still exists outside the active path.

Does this directly serve closure: yes, because it turns the code candidate into
a falsifiable mathematical theorem candidate rather than a benchmark-driven
implementation.

Benchmark relevance: none.
