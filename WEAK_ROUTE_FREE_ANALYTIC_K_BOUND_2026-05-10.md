# Weak Route-Free Analytic K-Bound Diagnostics

Date: 2026-05-10

## Purpose

This batch moves the numerical step-bound diagnostics from the finite-difference
energy-frame connection to the analytic energy-frame connection.

No benchmark-facing construction changed. This is a theorem-runtime diagnostic
only.

## Bound Form

For each mesh interval, the sampled trace-norm generator variation is decomposed
as:

```text
K_i =
  2 ||Delta H_system||_op / h
  + 2 ||Delta H_aux||_op / h
  + 2 ||Delta H_int||_op / h
  + 2 ||Delta C||_* / h
```

where:

```text
C = -(A_E + A_E^*)
A_E = E_Q^{1/2} A_Q E_Q^{-1/2} + (dE_Q^{1/2}/dL) E_Q^{-1/2}
```

The local frozen-generator error proxy remains:

```text
local_bound_i = 0.5 K_i h_i^2
global_bound = sum_i local_bound_i
```

This is CP trace-norm compatible, but the current artifacts are sampled
diagnostics, not interval-certified enclosures.

## Code Added

```text
tmp_route_free_analytic_combined_kossakowski_step_bound_probe.py
```

This script emits the same artifact shape as the finite-difference combined-K
probe, but constructs energy-frame points through:

```text
weak_route_free_energy_frame_cp_analytic_v1.analytic_energy_frame_points
```

## Artifacts

```text
out/weak_batch17_eval_20260401/route_free_analytic_combined_kossakowski_step_bound_33_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_combined_kossakowski_step_bound_65_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_combined_kossakowski_step_bound_129_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_combined_kossakowski_step_bound_257_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_combined_k_enclosure_margin_33_65_129_257_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_sample_hull_adaptive_mesh_candidate_129_257_py314_fastpc.json
```

## Numerical Results

Analytic combined-K global total bounds:

```text
33 points  -> 1.598878658002297
65 points  -> 0.7646499554141589
129 points -> 0.3715880076304517
257 points -> 0.18317345974007093
```

Dominant non-total component:

```text
kossakowski_dissipator_nuclear in 12/12 channels
```

Maximum sampled total K:

```text
33 points  -> 0.0008705124773958936
65 points  -> 0.0008725241452284531
129 points -> 0.0008728178805381556
257 points -> 0.000873000947528178
```

Nested global total bound ratios:

```text
33 -> 65   -> 0.4901394043326391
65 -> 129  -> 0.4947804511461558
129 -> 257 -> 0.4972258032316184
```

Nested max child/parent total K ratios:

```text
33 -> 65   -> 1.2179827403527215
65 -> 129  -> 1.1179473135717881
129 -> 257 -> 1.112891747137512
```

Nested max child/parent Kossakowski K ratios:

```text
33 -> 65   -> 1.3143818094467747
65 -> 129  -> 1.194291143108103
129 -> 257 -> 1.0962406009530843
```

## Adaptive Mesh Candidate

Using the 129/257 nested sample hull:

```text
max parent global total bound = 0.37158800763045186
max sample-hull global total bound = 0.377069684966967
sample-hull / parent ratio = 1.0147538128097218
```

Candidate mesh sizes:

```text
epsilon = 0.25 -> max adaptive point count = 149
epsilon = 0.10 -> max adaptive point count = 244
epsilon = 0.05 -> max adaptive point count = 421
```

These are useful runtime planning numbers only. They are not theorem closure.

## Closure Status

Current label: analytic K-bound diagnostic and sample-hull adaptive mesh
candidate.

Full physics closure: no.

What improved:

```text
the K-bound diagnostic now uses the analytic energy connection
the finite-difference energy-gauge is no longer needed for K diagnostics
the dominant certificate burden is isolated to the Kossakowski nuclear term
the 129/257 sample hull inflates the parent bound only by about 1.5 percent
```

What remains open:

```text
K_i^cert is not yet an interval/supremum enclosure
sample hull is not a theorem proof
canonical analytic runtime promotion remains blocked
certified adaptive mesh remains blocked
full physics closure remains blocked
```

Next required construction:

```text
derive or implement interval/supremum enclosure for analytic K_i on each mesh interval
apply it to 2||dH_aux/dL||_op, 2||dH_int/dL||_op, and 2||dC/dL||_*
only then build certified adaptive mesh from K_i^cert
```

Benchmark relevance: none for this step.

