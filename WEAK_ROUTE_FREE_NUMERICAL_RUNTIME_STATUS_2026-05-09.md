# Weak Route-Free Numerical Runtime Status

Date: 2026-05-09

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: theorem gate green; Python 3.14 fast-PC broad-validation rerun
complete; production-grade numerical step certificate still open.

Full physics closure: no.

Targeted open circle: physical-baseline numerical runtime robustness and cost.

Benchmark relevance: validation/falsification only.

## What Was Tested

The active Liouvillian step was temporarily tested with direct semigroup action:

```text
scipy.sparse.linalg.expm_multiply(dL * G_L, vec(rho)).
```

This is mathematically the right object, but in the current dense
1089-dimensional Liouvillian implementation it was too slow for broad
validation and hit the one-hour command timeout.

The active runtime was therefore restored to the previous eigensystem
frozen-step implementation.

## Current Gate

The closure gate was regenerated after restoring the active runtime:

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

## Broad Validation Status

The original broad validation artifact remains:

```text
out/weak_batch17_eval_20260401/route_free_broad_validation_adapter.json
```

It records:

```text
combined_count_plus_t2k_penalty_improvement = 0.00506110767504675
route_free_better_than_sm_proxy = true
```

After moving to the faster PC and rebuilding the Python 3.14 environment, a
fresh broad rerun completed:

```text
out/weak_batch17_eval_20260401/route_free_broad_validation_adapter_py314_fastpc.json
```

Fresh rerun result:

```text
NOvA  = -0.00011852165220838096
MINOS = -0.00034628682737913863
T2K   =  0.007327815843904517

total_count_dchi2 = 0.0068630073643169975
t2k_penalty_improvement = -0.001801899694264697
combined_count_plus_t2k_penalty_improvement = 0.0050611076700523006
route_free_better_than_sm_proxy = true
```

Therefore the correct status is:

```text
broad proxy result exists
fresh Python 3.14 fast-PC rerun complete
do not promote broad proxy to closure
```

## Diagnostic Convergence Status

A diagnostic-only convergence probe was added:

```text
tmp_route_free_validation_convergence_probe.py
```

Artifact:

```text
out/weak_batch17_eval_20260401/route_free_validation_convergence_probe_17v33_py314_fastpc.json
```

Result:

```text
reference_points = 33
probe_points = 17
max_absolute_probability_delta = 3.899455654904349e-08
max_relative_probability_delta_vs_reference = 1.3145101554771533e-06
combined_count_plus_t2k_penalty probe-minus-reference = 7.070337715875397e-05
```

This is a numerical reproducibility diagnostic, not a closure proof and not a
benchmark target.

## Physical-Baseline Step Certificate Diagnostic

A generator-variation certificate probe was added:

```text
tmp_route_free_physical_baseline_step_certificate_probe.py
```

Artifact:

```text
out/weak_batch17_eval_20260401/route_free_physical_baseline_step_certificate_33_py314_fastpc.json
```

Summary:

```text
channel_count = 12
max_mesh_h = 25.3125
max_liouvillian_fro_norm = 3.126502869030453
max_finite_difference_K_fro = 0.0044905627117285156
max_relative_step_generator_variation = 0.03548219834986027
max_global_log_bound_with_fro_growth = 157.7283380702411
fro_growth_overflow_channel_count = 0
max_sum_half_K_h2_contractive_form = 7.507027976883207
```

Interpretation:

```text
physical-baseline generator variation is smooth on the 33-point grid
Frobenius-growth bound is finite but too loose to close the theorem
contractive-form diagnostic still lacks the final operator-norm modulus
```

## Trace-Norm Operator Modulus Diagnostic

A stronger GKSL component-level operator-modulus probe was added:

```text
tmp_route_free_trace_norm_operator_modulus_probe.py
```

Artifact:

```text
out/weak_batch17_eval_20260401/route_free_trace_norm_operator_modulus_33_py314_fastpc.json
```

It uses:

```text
|| -i[Delta H, .] ||_{1 -> 1} <= 2 ||Delta H||_op
|| D_L - D_M ||_{1 -> 1} <= 2 ||L-M||_op (||L||_op + ||M||_op)
global error <= sum_i 0.5 * K_i * h_i^2 by CP trace-norm contraction
```

Summary:

```text
channel_count = 12
max_mesh_h = 25.3125
max_sampled_operator_modulus_K_trace = 0.06472016078640548
max_local_cp_contractive_error_bound = 6.658734830579761
max_global_cp_contractive_error_bound = 105.32591538310778
max_relative_generator_variation_trace_bound = 1.037849346040805
```

Interpretation:

```text
the trace-norm diagnostic removes exponential Frobenius growth
but the current 33-point physical-baseline grid is not theorem-certified
midpoint-sampled K_i still needs interval enclosure
the generic component bound is too conservative for closure
```

## Component and Damping-Matrix Modulus Diagnostics

The trace-norm operator-modulus looseness was decomposed by component:

```text
tmp_route_free_operator_modulus_component_audit.py
out/weak_batch17_eval_20260401/route_free_operator_modulus_component_audit_33_py314_fastpc.json
```

Result:

```text
collapse_dissipator is the dominant physical component in 12/12 channels
max_global_collapse_dissipator_bound = 104.66861450542685
max_global_auxiliary_hamiltonian_bound = 0.7012305092579578
max_global_interaction_hamiltonian_bound = 0.0007649726821632528
```

This means a Hamiltonian-only split is not the main numerical certificate fix.

A damping/Kossakowski matrix modulus diagnostic was then added:

```text
tmp_route_free_damping_matrix_modulus_probe.py
out/weak_batch17_eval_20260401/route_free_damping_matrix_modulus_33_py314_fastpc.json
```

Result:

```text
max_K_damping_matrix_op = 0.0001415893884397247
max_K_collapse_operator_bound = 0.0645366242285073
max_global_damping_matrix_op_bound = 0.22746301416076306
max_global_collapse_operator_bound = 104.66861450542685
max_collapse_bound_over_damping_op_delta = 329172899.6445607
```

Interpretation:

```text
collapse-operator difference bounds are gauge-sensitive and extremely loose
damping/Kossakowski matrix variation is the correct theorem object
the next certificate must bound dissipator changes from Delta damping matrix,
not from arbitrary collapse-factor differences
```

## Kossakowski Dissipator Bound Refinement

A gauge-invariant Kossakowski dissipator bound probe was added:

```text
tmp_route_free_kossakowski_dissipator_bound_probe.py
```

Artifacts:

```text
out/weak_batch17_eval_20260401/route_free_kossakowski_dissipator_bound_33_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_kossakowski_dissipator_bound_65_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_kossakowski_dissipator_bound_129_py314_fastpc.json
```

Bound:

```text
||D_C - D_D||_{1 -> 1} <= 2 * ||C - D||_*
```

where `C` and `D` are damping/Kossakowski matrices and `||.||_*` is the nuclear
norm.

Grid refinement:

```text
points  max_K_nuclear       global_bound_nuclear  aux_spectral_global
33      0.000551947293716   0.8847352030940961    0.3404148805792313
65      0.000556619481362   0.42871062600085696   0.1667137145427338
129     0.000558509059761   0.20750852463758687   0.08072738863427875
```

Refinement ratios:

```text
33 -> 65   global nuclear ratio = 2.063711859319129
65 -> 129  global nuclear ratio = 2.065990429788844
```

Interpretation:

```text
sampled K is stable across refinement
global bound scales approximately linearly with mesh size
collapse-factor gauge blowup is removed
Kossakowski nuclear modulus is the current numerical certificate candidate
```

## Combined Hamiltonian + Kossakowski Step Bound

A combined trace-norm-compatible step-bound diagnostic was added:

```text
tmp_route_free_combined_kossakowski_step_bound_probe.py
```

Artifacts:

```text
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_33_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_65_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_129_py314_fastpc.json
```

It combines:

```text
||-i[Delta H, .]||_{1 -> 1} <= 2 ||Delta H||_op
||D_C - D_D||_{1 -> 1} <= 2 ||C - D||_*
```

Grid refinement:

```text
points  auxiliary_H_bound   interaction_H_bound  Kossakowski_bound   total_bound
33      0.7012305092579578  0.0007649726821633  0.8847352030940961  1.5619541133599555
65      0.3376668804082765  0.0003762061895940  0.4287106260008570  0.7598404371359191
129     0.1653210506500728  0.0001865328263592  0.2075085246375869  0.3710344051556800
```

Total-bound refinement ratios:

```text
33 -> 65   ratio = 2.0556343635085526
65 -> 129  ratio = 2.047897517258817
```

Interpretation:

```text
this is the current best numerical certificate candidate
the bound is trace-norm compatible and gauge-invariant on the dissipator side
the total bound refines regularly under mesh halving
closure still requires interval enclosures, not midpoint samples
```

## Adaptive Mesh Certificate Candidate

The combined 129-point bound was post-processed into adaptive mesh candidates:

```text
tmp_route_free_adaptive_mesh_certificate_candidate.py
out/weak_batch17_eval_20260401/route_free_adaptive_mesh_candidate_from_129_py314_fastpc.json
```

Results:

```text
target epsilon = 0.25
max adaptive point count = 148
max achieved global bound = 0.24766867671657197
max subdivision per base step = 2

target epsilon = 0.10
max adaptive point count = 241
max achieved global bound = 0.09987376001401765
max subdivision per base step = 5

target epsilon = 0.05
max adaptive point count = 415
max achieved global bound = 0.0499898759001567
max subdivision per base step = 11
```

Interpretation:

```text
the future certified mesh scale is feasible on the faster PC
but the candidate still uses midpoint-sampled K_i
it cannot be promoted into active runtime until K_i is interval-enclosed
```

## Nested-Sample K Enclosure Margin

A 257-point combined Kossakowski step-bound artifact was generated:

```text
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_257_py314_fastpc.json
```

Result:

```text
total_bound = 0.18310821885981188
auxiliary_H_bound = 0.08176078577082016
interaction_H_bound = 0.00009287385602388175
Kossakowski_bound = 0.1017634794904911
```

Nested-sample K margins were then measured:

```text
tmp_route_free_combined_k_enclosure_margin_probe.py
out/weak_batch17_eval_20260401/route_free_combined_k_enclosure_margin_65_129_257_py314_fastpc.json
```

65 -> 129:

```text
max child/parent K ratio, total = 1.117946135360988
max child/parent K ratio, Kossakowski = 1.2122636991662477
global child/parent bound ratio, total = 0.4950468943642005
```

129 -> 257:

```text
max child/parent K ratio, total = 1.1128913174183934
max child/parent K ratio, Kossakowski = 1.1040399889811996
global child/parent bound ratio, total = 0.497298304464776
```

Interpretation:

```text
nested child samples exceed parent midpoint K by about 11-12% for total K
global bounds continue to halve under refinement
this is diagnostic evidence for smooth K, not an interval proof
```

## Sample-Hull Adaptive Mesh Candidate

A nested sample-hull adaptive mesh candidate was added:

```text
tmp_route_free_sample_hull_adaptive_mesh_candidate.py
out/weak_batch17_eval_20260401/route_free_sample_hull_adaptive_mesh_candidate_129_257_py314_fastpc.json
```

For each 129-point parent interval:

```text
K_i^hull = max(K_i^parent, K_{i,1}^child, K_{i,2}^child)
```

Result:

```text
max_parent_global_total_bound = 0.37103440515567976
max_sample_hull_global_total_bound = 0.37692045647349315
max_sample_hull_over_parent_global_total_ratio = 1.0158659045038132

epsilon = 0.10 -> max adaptive point count = 244
epsilon = 0.05 -> max adaptive point count = 421
```

Interpretation:

```text
sample hull adds about 1.6% to worst-channel global total bound
adaptive mesh cost increases only slightly versus midpoint-only candidate
sample hull is still diagnostic-only and not an interval proof
```

## Analytic Energy-Frame Connection Diagnostic

The active energy-frame connection currently uses a grid finite difference for:

```text
d(E_Q^{1/2})/dL * E_Q^{-1/2}
```

For the active route-free weak kernel, the Q energy metric is diagonal:

```text
E_Q = diag(
  2 mu_w,
  2 mu_w,
  mu_w(1 + cos(phi_lock)^2),
  mu_w(1 + cos(chi_eb)^2),
  2 mu_w,
  1, 1, 1, 1, 1
)
```

so the connection has an analytic derivative:

```text
d/dL sqrt(E_i) = 0.5 * E_i^{-1/2} * dE_i/dL
d/dL [mu_w(1 + cos(theta)^2)] = -mu_w sin(2 theta) theta'
```

Diagnostic probe:

```text
tmp_route_free_analytic_energy_connection_probe.py
```

Artifacts:

```text
out/weak_batch17_eval_20260401/route_free_analytic_energy_connection_129_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_energy_connection_257_py314_fastpc.json
```

129-point result:

```text
max_energy_gauge_op_delta_finite_vs_analytic = 2.9553009039291322e-05
max_damping_nuclear_delta_finite_vs_analytic = 6.934729887450803e-05
min_analytic_damping_eig = -0.0
max_analytic_over_finite_total_bound_ratio = 1.00532565460595
max_analytic_total_bound = 0.3603003677870857
```

257-point result:

```text
max_energy_gauge_op_delta_finite_vs_analytic = 7.450238246986367e-06
max_damping_nuclear_delta_finite_vs_analytic = 1.7901048017341693e-05
min_analytic_damping_eig = -0.0
max_analytic_over_finite_total_bound_ratio = 1.001361823755266
max_analytic_total_bound = 0.18032448291277206
```

Interpretation:

```text
analytic connection preserves passivity
finite-difference connection converges to it
combined bound scale is essentially unchanged
interval enclosure should be built on the analytic connection, not the finite
difference stencil
```

## Remaining Numerical Open Circle

A production-grade physical-baseline runtime still needs one of:

```text
adaptive frozen-step controller with theorem-side error certificate
sparse/structured Liouvillian action instead of dense 1089 x 1089 eigensystems
channel/batch cache that preserves exact theorem semantics
full binned validation scheduler with resumable artifacts
```

The most direct theorem route is now:

```text
derive or compute a per-interval operator-norm modulus for dG/dL
combine it with CP trace-norm contraction
produce a machine-verifiable global state-error bound
only then promote adaptive step control into the active runtime
```

After the trace-norm diagnostic, this refines to:

```text
derive a gauge-invariant dissipator bound from the damping/Kossakowski matrix
derive interval enclosures for the damping-matrix modulus
then build an adaptive mesh from that certified modulus
```

After the Kossakowski bound refinement, this further refines to:

```text
derive interval enclosures for the combined K_i:
  2||dH_system/dL||_op
  2||dH_aux/dL||_op
  2||dH_int/dL||_op
  2||dC/dL||_*
use those enclosures to select a certified adaptive mesh
only then promote the adaptive mesh into the active runtime
```

The current adaptive candidate estimates the likely mesh scale:

```text
epsilon = 0.10 -> worst-channel candidate around 241 points
epsilon = 0.05 -> worst-channel candidate around 415 points
```

After the nested-sample margin diagnostic, the next target is sharper:

```text
construct K_i^cert as an interval enclosure for combined K_i
do not promote a fixed safety factor unless it is derived or certified
use nested ratios only as diagnostic evidence
```

The sample-hull candidate refines this:

```text
K_i^hull is a useful diagnostic bridge
K_i^cert still requires an actual interval enclosure or verified supremum
active runtime promotion remains blocked until K_i^cert exists
```

After the analytic connection diagnostic, the next target is:

```text
promote analytic d(E_Q^{1/2})/dL into a separate active-candidate module
rerun theorem gate and validation diagnostics with no benchmark-facing changes
then build K_i^cert around the analytic connection
```

The analytic runtime candidate now exists as a separate path and has been
validated against the 33-point finite-difference reference:

```text
candidate entrypoint:
weak_route_free_active_theorem_path_analytic_v1.propagate_intrinsic_route_free_energy_frame_runtime_analytic

merged artifact:
out/weak_batch17_eval_20260401/route_free_analytic_runtime_candidate_33_combined_py314_fastpc.json

max absolute probability delta = 2.5195665553923163e-09
max relative probability delta = 1.867765955586871e-08
combined proxy delta = -8.473483630311307e-07
```

This removes the finite-difference connection as a structural necessity at
candidate level. Canonical promotion remains blocked until K_i^cert exists for
the analytic generator.

The combined K-bound diagnostic has now also been rerun on the analytic
connection:

```text
artifacts:
out/weak_batch17_eval_20260401/route_free_analytic_combined_kossakowski_step_bound_33_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_combined_kossakowski_step_bound_65_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_combined_kossakowski_step_bound_129_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_combined_kossakowski_step_bound_257_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_combined_k_enclosure_margin_33_65_129_257_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_sample_hull_adaptive_mesh_candidate_129_257_py314_fastpc.json

global total bounds:
33 -> 1.598878658002297
65 -> 0.7646499554141589
129 -> 0.3715880076304517
257 -> 0.18317345974007093

129/257 sample-hull global total bound:
0.377069684966967

adaptive candidate point counts:
epsilon 0.10 -> 244
epsilon 0.05 -> 421
```

This is still not K_i^cert. It is a sampled analytic-generator diagnostic.
The next closure step is a true interval/supremum enclosure for analytic K_i.

The sampled-supremum diagnostic has now been parallelized by channel and run
with 12 workers through dyadic depth 6:

```text
script:
tmp_route_free_analytic_k_supremum_candidate_parallel.py

depth-6 artifact:
out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_candidate_129_depth6_workers12_py314_fastpc.json

depth audit:
out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_depth_audit_129_d3_d4_d5_d6_py314_fastpc.json

dense points per channel = 8193
workers = 12
max global sampled total bound = 0.3819734374473796
epsilon 0.10 adaptive candidate = 247 points
epsilon 0.05 adaptive candidate = 427 points
```

The worst local growth is consistently localized at:

```text
NOvA_app_RHC
parent_step_index = 127
L = [803.671875, 810.0] km
depth 5 -> 6 local total ratio = 1.005683093435805
```

This narrows K_i^cert construction to a specific endpoint/interval enclosure
problem, but still does not prove an interval supremum.

The sampled-supremum sequence has now been extended to dyadic depth 8 and
post-processed into a sampled Cauchy-tail envelope candidate:

```text
depth-8 artifact:
out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_candidate_129_depth8_workers12_py314_fastpc.json

depth-8 dense points per channel = 32769
depth-8 sampled global total bound = 0.38221214200843856

Cauchy envelope artifact:
out/weak_batch17_eval_20260401/route_free_analytic_k_cauchy_envelope_candidate_d5_d6_d7_d8_py314_fastpc.json

Cauchy envelope global total bound = 0.3822914594897
epsilon 0.10 adaptive candidate = 247 points
epsilon 0.05 adaptive candidate = 427 points
```

A universality audit showed that, within each pack/baseline:

```text
auxiliary_hamiltonian K spread = 0.0
kossakowski_dissipator_nuclear K spread = 0.0
```

So the dominant K_i^cert burden is now reduced from 12 channel-specific
problems to universal Q-sector H_aux and Kossakowski C bounds for each
baseline pack, plus a small channel-dependent H_int remainder.

None of these may introduce benchmark-shaped suppressors or fitted physics
scales.

## Verdict

Current label: numerical runtime robustness open.

Full physics closure: no.

What was actually done: tested direct semigroup-action stepping, rejected it as
too slow in the current dense implementation, restored the practical active
runtime, regenerated the theorem gate, reran broad validation on Python 3.14 on
the faster PC, added a diagnostic-only 17-vs-33 convergence probe, added a
physical-baseline generator-variation certificate diagnostic, added a
trace-norm operator-modulus diagnostic, decomposed the modulus by component,
and identified the damping/Kossakowski matrix as the correct dissipator-side
certificate object, then replaced the collapse-factor modulus with a
Kossakowski nuclear-norm dissipator bound and verified grid refinement at 33,
65, and 129 points, then combined the Hamiltonian and Kossakowski pieces into
a trace-norm-compatible full-generator step-bound diagnostic, and post-processed
that diagnostic into adaptive mesh candidate sizes for future certification,
generated the 257-point refinement, and measured nested K enclosure margins
across 65->129 and 129->257 refinements, then built a nested sample-hull
adaptive mesh candidate from the 129/257 artifacts, then derived and tested the
analytic energy-frame connection as the correct object for future interval
enclosure, and added a separate analytic runtime candidate whose 33-point
split-merged validation matches the finite-difference reference at max
probability delta 2.52e-09, then reran the combined Hamiltonian +
Kossakowski step-bound diagnostics on the analytic connection and produced
129/257 analytic sample-hull adaptive mesh candidates, then added a
12-worker parallel dyadic sampled-supremum diagnostic through depth 6 and
localized the remaining certificate target to the NOvA_app_RHC endpoint
interval, then extended the sampled-supremum search to depth 8 and built a
sampled Cauchy-tail envelope candidate while proving artifact-level
within-pack channel universality of the dominant Q-sector K terms.

Legacy/heuristic residue: none added to the active solution path.

Does this directly serve closure: yes, because full physical closure requires a
runtime that can rerun broad and later binned validations reproducibly.

Benchmark relevance: validation/falsification only.
