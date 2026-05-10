# Weak Route-Free Python 3.14 Fast-PC Validation

Date: 2026-05-09

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: route-free theorem gate green; Python 3.14 fast-PC broad
validation reproduced; diagnostic step/grid convergence checked.

Full physics closure: no.

Targeted open circle: physical-baseline numerical runtime robustness and
reproducibility.

Benchmark relevance: validation/falsification only.

## Environment

Runtime:

```text
Python 3.14.4
```

Validated imports:

```text
numpy 2.4.4
scipy 1.17.1
pandas 3.0.2
matplotlib 3.10.9
h5py 3.16.0
PIL 12.2.0
cv2 4.13.0
```

## Closure Gate

Artifact:

```text
out/weak_batch17_eval_20260401/route_free_closure_gate_probe.json
```

Result:

```text
gate_pass = true
failure_count = 0
full_physics_closure = false
benchmark_ran = false
```

## Fresh Broad Validation Rerun

Command output artifact:

```text
out/weak_batch17_eval_20260401/route_free_broad_validation_adapter_py314_fastpc.json
```

Runtime:

```text
2250 seconds
```

Combined proxy:

```text
NOvA  = -0.00011852165220838096
MINOS = -0.00034628682737913863
T2K   =  0.007327815843904517

total_count_dchi2 = 0.0068630073643169975
t2k_penalty_improvement = -0.001801899694264697
combined_count_plus_t2k_penalty_improvement = 0.0050611076700523006
route_free_better_than_sm_proxy = true
```

Interpretation: this reproduces the previous canonical broad artifact to
roundoff-level numerical difference. It is not a closure proof and not an
official experimental claim.

## Diagnostic Convergence Probe

Probe script:

```text
tmp_route_free_validation_convergence_probe.py
```

Artifact:

```text
out/weak_batch17_eval_20260401/route_free_validation_convergence_probe_17v33_py314_fastpc.json
```

Comparison:

```text
reference_points = 33
probe_points = 17
```

Probability deltas:

```text
max_absolute_probability_delta = 3.899455654904349e-08
max_relative_probability_delta_vs_reference = 1.3145101554771533e-06
```

Combined proxy delta:

```text
total_count_dchi2 probe-minus-reference = 7.070337715875397e-05
combined_count_plus_t2k_penalty probe-minus-reference = 7.070337715875397e-05
```

Probe combined proxy:

```text
combined_count_plus_t2k_penalty_improvement = 0.0051318110472110545
route_free_better_than_sm_proxy = true
```

Interpretation: the fresh 33-point artifact is numerically reproducible under a
coarser 17-point diagnostic run at the probability level. This supports runtime
robustness but does not replace a theorem-side adaptive step certificate.

## Remaining Open Circle

The remaining numerical closure item is still production-grade step control:

```text
adaptive frozen-step controller with theorem-side error certificate
sparse/structured Liouvillian action instead of dense eigensystems
resumable scheduler for full binned validation artifacts
```

No benchmark-shaped suppressor, fitted scale, or active-path heuristic was
added.

## Verdict

Current label: Python 3.14 fast-PC route-free validation reproduced, with
diagnostic 17-vs-33 convergence artifact.

Full physics closure: no.

What was actually done: verified Python 3.14 dependencies, compiled the active
route-free theorem files, regenerated the closure gate, reran the broad
validation proxy, and added a diagnostic-only convergence probe.

Legacy/heuristic residue: none added to the active solution path. Validation
packs remain proxy artifacts outside the theorem construction.

Does this directly serve closure: yes, because physical closure requires a
runtime whose numerical behavior can be reproduced and later certified.

Benchmark relevance: validation/falsification only.
