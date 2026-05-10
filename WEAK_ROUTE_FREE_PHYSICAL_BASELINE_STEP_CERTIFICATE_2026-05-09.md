# Weak Route-Free Physical-Baseline Step Certificate Probe

Date: 2026-05-09

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: physical-baseline frozen-step generator certificate diagnostic.

Full physics closure: no.

Targeted open circle: production-grade numerical step-control theorem for the
active route-free runtime.

Benchmark relevance: none. This probe does not score or optimize a benchmark.

## Probe

Script:

```text
tmp_route_free_physical_baseline_step_certificate_probe.py
```

Artifact:

```text
out/weak_batch17_eval_20260401/route_free_physical_baseline_step_certificate_33_py314_fastpc.json
```

Canonical model path:

```text
weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime
```

Active path change:

```text
none
```

## What It Measures

For each NOvA/MINOS/T2K representative validation channel, the probe rebuilds
the same route-free energy-frame generator on the 33-point physical-baseline
grid and records:

```text
||G_i||_F
||G_{i+1} - G_i||_F / h_i
max relative step generator variation
local frozen-step log bound in Frobenius superoperator norm
sum 0.5*K_i*h_i^2 in the contractive-form template
```

The Frobenius-growth local form is:

```text
log local defect <= log(0.5*K_i*h_i^2) + 2*M_i*h_i
```

The contraction-form sum is recorded only as a diagnostic because the current
probe estimates `K_i` in Frobenius norm, not the final trace-norm operator
modulus needed for a sharp theorem certificate.

## Result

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

Worst channels by relative generator variation:

```text
NOvA_app_FHC  max_relative_step_generator_variation = 0.03548219834986027
NOvA_app_RHC  max_relative_step_generator_variation = 0.03548213890227382
NOvA_dis_FHC  max_relative_step_generator_variation = 0.035480942862036347
NOvA_dis_RHC  max_relative_step_generator_variation = 0.03548084195006517
MINOS_dis_RHC max_relative_step_generator_variation = 0.03317010113737838
```

## Interpretation

The generator varies smoothly on the physical-baseline 33-point grid. The
largest adjacent generator change is about `3.55%` of the local generator norm.

However, this is not yet a final step-control theorem. The Frobenius-growth
bound is finite but extremely loose:

```text
max_global_log_bound_with_fro_growth = 157.7283380702411
```

The contraction-form number is also not directly usable as a final bound:

```text
max_sum_half_K_h2_contractive_form = 7.507027976883207
```

Therefore the correct conclusion is:

```text
physical-baseline generator variation diagnostic passed
production-grade adaptive step certificate still open
```

## Remaining Theorem Work

The next closure-level numerical item is to replace finite-difference
Frobenius estimates with a real theorem certificate:

```text
derive or compute an operator-norm modulus for dG/dL on each interval
use CP trace-norm contraction to avoid exponential Frobenius growth
build an adaptive mesh certificate from the modulus, not from benchmark values
record a machine-verifiable global state-error bound
```

No benchmark-shaped suppressor, fitted scale, or active-path heuristic was
introduced.

## Verdict

Current label: diagnostic physical-baseline generator certificate exists.

Full physics closure: no.

What was actually done: added and ran a diagnostic probe that measures generator
variation and frozen-step defect forms on the same physical-baseline channels
used by the broad validation proxy.

Legacy/heuristic residue: none added to the active solution path. The probe is
diagnostic-only.

Does this directly serve closure: yes. It identifies exactly why the numerical
runtime remains open: the observed generator path is smooth, but the current
bound is not yet a sharp theorem-grade step certificate.

Benchmark relevance: none.
