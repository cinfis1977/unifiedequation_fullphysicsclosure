# Weak Route-Free Sample-Hull Adaptive Mesh Candidate

Date: 2026-05-10

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: nested sample-hull adaptive mesh candidate exists.

Full physics closure: no.

Targeted open circle: interval-enclosed combined `K_i^cert` for adaptive
step-control certification.

Benchmark relevance: none.

## Probe

Script:

```text
tmp_route_free_sample_hull_adaptive_mesh_candidate.py
```

Input artifacts:

```text
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_129_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_257_py314_fastpc.json
```

Output artifact:

```text
out/weak_batch17_eval_20260401/route_free_sample_hull_adaptive_mesh_candidate_129_257_py314_fastpc.json
```

Active path change:

```text
none
```

## Method

For each 129-point parent interval, define a nested sample hull:

```text
K_i^hull = max(K_i^parent, K_{i,1}^child, K_{i,2}^child)
```

Then use:

```text
B_i^hull = 0.5 * K_i^hull * h_i^2
```

to construct an adaptive mesh candidate. This is more conservative than the
midpoint-only candidate, but it is still not an interval proof.

## Results

Sample-hull inflation:

```text
parent_points = 129
child_points = 257

max_parent_global_total_bound = 0.37103440515567976
max_sample_hull_global_total_bound = 0.37692045647349315
max_sample_hull_over_parent_global_total_ratio = 1.0158659045038132

max_hull_over_parent_K_ratio_total = 1.1128913174183934
max_hull_over_parent_K_ratio_kossakowski = 1.1040399889811996
```

Adaptive mesh candidates:

```text
epsilon = 0.25
max adaptive point count = 149
max achieved global bound = 0.247161035297383
max subdivision per base step = 2

epsilon = 0.10
max adaptive point count = 244
max achieved global bound = 0.09995725605064856
max subdivision per base step = 5

epsilon = 0.05
max adaptive point count = 421
max achieved global bound = 0.04995960318716452
max subdivision per base step = 11
```

Compared with the midpoint-only adaptive candidate:

```text
epsilon = 0.10: 241 -> 244 points
epsilon = 0.05: 415 -> 421 points
```

## Interpretation

The nested sample hull adds only about `1.6%` to the worst-channel global total
bound and only slightly increases adaptive mesh size. This suggests that a real
interval enclosure may be feasible without explosive runtime cost.

This is not closure:

```text
finite nested samples are not interval enclosures;
no analytic or machine-certified supremum has been proved;
the active runtime still uses the previous fixed mesh;
validation has not been rerun on a certified adaptive mesh.
```

## Next Step

The next closure-level target is:

```text
replace K_i^hull with K_i^cert;
K_i^cert must be derived from an interval enclosure or a verified local
  supremum calculation;
only after that, generate the certified adaptive mesh and promote it into the
  active runtime.
```

No benchmark tuning, synthetic suppressor, fitted scale, or legacy weak bridge
dependency was introduced.

## Verdict

Current label: sample-hull adaptive mesh candidate exists but is not certified.

Full physics closure: no.

What was actually done: built a nested sample-hull adaptive mesh diagnostic
from the 129/257 combined Hamiltonian + Kossakowski artifacts.

Legacy/heuristic residue: none added to the active solution path. The sample
hull is diagnostic-only.

Does this directly serve closure: yes. It quantifies the cost of moving from
midpoint `K_i` toward a conservative interval candidate.

Benchmark relevance: none.
