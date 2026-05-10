# Weak Route-Free Adaptive Mesh Certificate Candidate

Date: 2026-05-10

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: adaptive mesh certificate candidate exists, based on midpoint
sampled combined Hamiltonian + Kossakowski bounds.

Full physics closure: no.

Targeted open circle: interval-enclosed adaptive numerical step-control
certificate.

Benchmark relevance: none.

## Probe

Script:

```text
tmp_route_free_adaptive_mesh_certificate_candidate.py
```

Source artifact:

```text
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_129_py314_fastpc.json
```

Output artifact:

```text
out/weak_batch17_eval_20260401/route_free_adaptive_mesh_candidate_from_129_py314_fastpc.json
```

Active path change:

```text
none
```

## Method

The source artifact provides local midpoint-sampled bounds:

```text
B_i = 0.5 * K_i * h_i^2
```

If a base interval is subdivided into `n_i` substeps and `K_i` is treated as
constant on that interval, its diagnostic contribution becomes:

```text
B_i / n_i
```

The probe greedily subdivides the largest-error intervals until:

```text
sum_i B_i / n_i <= epsilon
```

This is not a proof because the `K_i` are not interval-enclosed. It is an
adaptive mesh candidate for the future certified mesh construction.

## Results

Using the 129-point combined Kossakowski source artifact:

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

Uniform-grid comparison:

```text
epsilon = 0.25: max uniform substep count = 256
epsilon = 0.10: max uniform substep count = 512
epsilon = 0.05: max uniform substep count = 1024
```

The adaptive candidate is cheaper than uniform refinement because it focuses
subdivision on intervals with the largest local bound.

## Interpretation

This makes the next closure target concrete:

```text
the active 33-point mesh is not certificate-grade;
the 129-point diagnostic source can be refined to epsilon=0.1 with about
241 points in the worst representative channel;
epsilon=0.05 requires about 415 points in the worst representative channel;
these point counts are feasible on the faster PC.
```

But the candidate cannot be promoted into the active runtime yet:

```text
K_i is midpoint-sampled;
no interval enclosure exists;
adaptive mesh is diagnostic-only;
no validation has been rerun on this mesh.
```

## Next Closure Step

The next theorem-level step is:

```text
replace each midpoint K_i by an interval-enclosed K_i^cert;
rerun the adaptive mesh calculation with K_i^cert;
then promote the certified mesh generator into active runtime;
then rerun validation as validation/falsification only.
```

No benchmark tuning, synthetic suppressor, fitted scale, or legacy weak bridge
dependency was introduced.

## Verdict

Current label: adaptive mesh candidate exists but is not certified.

Full physics closure: no.

What was actually done: post-processed the combined Kossakowski 129-point
step-bound artifact into adaptive mesh requirements for `epsilon=0.25`,
`epsilon=0.10`, and `epsilon=0.05`.

Legacy/heuristic residue: none added to the active solution path. Numerical
epsilon targets are certificate diagnostics, not benchmark targets.

Does this directly serve closure: yes. It identifies the feasible mesh scale
needed once interval enclosures replace midpoint samples.

Benchmark relevance: none.
