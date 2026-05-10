# Weak Route-Free Energy-Frame Reduced Runtime - 2026-05-08

## Current Label

Route-free physical energy-frame reduced flavor runtime candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the energy-frame enlarged CP trace-out can
produce a reduced weak flavor density whose appearance/disappearance
probabilities are read directly from flavor projectors.

This replaces the old observable pattern:

```text
route table -> connection object -> scalar gate -> benchmark-shaped observable
```

with:

```text
energy-frame exact-history auxiliary -> joint GKSL -> partial trace -> flavor projector
```

## Structural Candidate

Files:

- `weak_route_free_energy_frame_runtime_v1.py`
- `tmp_route_free_energy_frame_runtime_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_energy_frame_runtime_probe.json`

The runtime builds the route-free exact-history states along a substrate path,
constructs the physical energy-frame auxiliary path, propagates the joint GKSL
density, then reads:

```text
P_{alpha -> beta}(L) = <beta| rho_reduced(L) |beta>
```

No route weights, scalar suppressors, connection gates, benchmark anchors, or
profile windows are used.

## Probe Results

Grid:

```text
L in [0, 2]
point count = 17
```

Appearance channel:

```text
source flavor = 1
target flavor = 0
max reduced trace error = 4.107825191113079e-15
max joint trace error = 4.107825191113079e-15
max Hermiticity error = 0.0
min reduced density eig = 0.0
min joint density eig = -3.556684575723887e-15
target probability initial = 0.0
target probability final = 0.011037964936375298
final reduced diag = [0.011037964936375298, 0.9857884192625934, 0.0031736158010329135]
```

Disappearance channel:

```text
source flavor = 1
target flavor = 1
max reduced trace error = 5.329070518200751e-15
max joint trace error = 5.329070518200751e-15
max Hermiticity error = 0.0
min reduced density eig = 0.0
min joint density eig = -4.0612980072111025e-15
target probability initial = 0.9999999999999999
target probability final = 0.9841778629060621
final reduced diag = [0.01106508143964888, 0.9841778629060621, 0.004757055654293361]
```

The small negative joint eigenvalues are numerical roundoff.

## Interpretation

The energy-frame route-free runtime gives a direct reduced-density observable
path:

```text
rho_joint -> Tr_aux(rho_joint) -> flavor projector
```

This is the first current weak route-free path in which:

- the memory sector is exact-history derived
- the auxiliary representation is finite and normalized
- the joint runtime is CP/GKSL
- the observable probability is read directly from the reduced density
- no static topology or benchmark-shaped gate is used

This still does not prove full physics closure. The result is a theorem-runtime
candidate and must next be audited against the full weak production assumptions,
including old-path quarantine.

The active-path legacy residue audit is documented in:

- `WEAK_ROUTE_FREE_ENERGY_FRAME_ACTIVE_PATH_AUDIT_2026-05-08.md`

The stronger canonical active source-path isolation is documented in:

- `WEAK_ROUTE_FREE_ACTIVE_THEOREM_PATH_2026-05-08.md`

## Closure Separation

Core math closure:

- Advanced, not complete.
- The energy-frame auxiliary now supports a reduced density runtime with direct
  flavor-projector probabilities.

Operational observable closure:

- Candidate path exists.
- It has not replaced the old production weak bridge.
- It has not been benchmarked, by design.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Audit whether any old route-table/static-topology/heuristic observable path
   remains in the active theorem candidate.
2. Decide the exact integration boundary for replacing the old weak bridge with
   the energy-frame runtime.
3. Only after the route-free runtime is the sole active theorem path, run
   benchmarks as validation or falsification.

## Verdict

Current label: route-free physical energy-frame reduced flavor runtime
candidate.

Full physics closure: no.

Targeted open circle: direct operational appearance/disappearance probabilities
from the energy-frame enlarged CP trace-out.

What was actually done: added a runtime that propagates the joint
flavor-auxiliary GKSL density and reads probabilities directly from
`rho_reduced[target,target]`.

Legacy/heuristic residue: no benchmark constants, scalar gates, route tables,
synthetic suppressors, clipping, fitted windows, or tuned scales were
introduced.

Does this directly serve closure: yes, because it removes the separate
appearance/disappearance observable object from the active candidate path and
replaces it with a reduced-density projector.

Benchmark relevance: none.
