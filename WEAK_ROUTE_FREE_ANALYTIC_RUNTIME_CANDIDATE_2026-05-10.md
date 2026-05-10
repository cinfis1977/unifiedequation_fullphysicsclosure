# Weak Route-Free Analytic Runtime Candidate

Date: 2026-05-10

## Purpose

This batch promotes the analytic energy-frame connection into an isolated
runtime candidate without changing the canonical finite-difference active
runtime.

The change is construction-side only:

```text
finite-difference d(E_Q^{1/2})/dL
  -> closed-form diagonal d(E_Q^{1/2})/dL induced by substrate RHS
```

It is not a benchmark-tuned modification and does not introduce suppressors,
anchors, gates, fitted windows, or route weights.

## Mathematical Object

The active Q-sector energy metric is diagonal:

```text
E_Q = diag(
  2 mu,
  2 mu,
  mu (1 + cos(phi)^2),
  mu (1 + cos(chi)^2),
  2 mu,
  1, 1, 1, 1, 1
)
```

Therefore:

```text
d/dL sqrt(E_i) = (1/2) E_i^{-1/2} dE_i/dL
d/dL [mu (1 + cos(theta)^2)] = -mu sin(2 theta) theta'
```

The analytic energy gauge is:

```text
G_E = (d/dL E_Q^{1/2}) E_Q^{-1/2}
```

and the full energy-frame generator remains:

```text
A_E = E_Q^{1/2} A_Q E_Q^{-1/2} + G_E
```

The dissipator certificate object remains the Kossakowski/damping matrix:

```text
C_E = -(A_E + A_E^*)
```

not a collapse-factor difference, because the latter is gauge-sensitive.

## Code Added

```text
weak_route_free_energy_frame_cp_analytic_v1.py
weak_route_free_energy_frame_runtime_analytic_v1.py
weak_route_free_active_theorem_path_analytic_v1.py
tmp_route_free_analytic_runtime_candidate_probe.py
tmp_route_free_merge_analytic_runtime_candidate.py
```

The canonical runtime remains:

```text
weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime
```

The analytic candidate runtime is:

```text
weak_route_free_active_theorem_path_analytic_v1.propagate_intrinsic_route_free_energy_frame_runtime_analytic
```

## Validation Artifacts

Fast 17-point analytic smoke/parity run:

```text
out/weak_batch17_eval_20260401/route_free_analytic_runtime_candidate_17_py314_fastpc.json
```

33-point split pack runs:

```text
out/weak_batch17_eval_20260401/route_free_analytic_runtime_candidate_33_NOvA_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_runtime_candidate_33_MINOS_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_runtime_candidate_33_T2K_py314_fastpc.json
```

Merged 33-point analytic result:

```text
out/weak_batch17_eval_20260401/route_free_analytic_runtime_candidate_33_combined_py314_fastpc.json
```

## Numerical Result

Reference:

```text
out/weak_batch17_eval_20260401/route_free_broad_validation_adapter_py314_fastpc.json
```

The 17-point analytic smoke run versus 33-point finite-difference reference:

```text
max absolute probability delta = 3.719395028078942e-08
max relative probability delta = 1.2513522752058394e-06
combined proxy delta = 6.903398544205741e-05
```

The 33-point split-merged analytic candidate versus 33-point finite-difference
reference:

```text
max absolute probability delta = 2.5195665553923163e-09
max relative probability delta = 1.867765955586871e-08
combined proxy delta = -8.473483630311307e-07
```

Merged analytic combined proxy:

```text
NOvA count dchi2 = -0.00011849635054184127
MINOS count dchi2 = -0.00034618264846564273
T2K count dchi2 = 0.00732683901496145
total count dchi2 = 0.006862160015953966
T2K penalty improvement = -0.001801899694264697
combined count plus T2K penalty improvement = 0.005060260321689269
route_free_better_than_sm_proxy = true
```

This is numerical parity with the previous finite-difference runtime to the
level needed for the current validation adapter.

## Closure Status

Current label: analytic energy-frame runtime candidate.

Full physics closure: no.

What is now closed at candidate level:

```text
finite-difference energy-frame connection is no longer structurally necessary
the analytic connection preserves runtime behavior
the analytic path passes source-level residue checks used by the candidate probe
```

What remains open:

```text
derive K_i^cert as interval/supremum enclosure for the analytic generator
use K_i^cert to build a certified adaptive mesh
rerun broad validation on that certified mesh
only then consider promoting analytic runtime into the canonical path
```

Benchmark relevance: validation/falsification only.

