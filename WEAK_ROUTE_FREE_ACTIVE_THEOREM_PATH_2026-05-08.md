# Weak Route-Free Active Theorem Path - 2026-05-08

## Current Label

Canonical route-free physical energy-frame active theorem path.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the weak route-free energy-frame candidate
can be isolated from legacy bridge, static topology, connection, and benchmark
machinery at the active source-path level.

This matters because a theorem candidate is not clean if it still imports or
computes abandoned bridge objects, even if the final numerical result looks
healthy.

## Structural Change

Files added:

- `weak_route_free_kernel_core_v1.py`
- `weak_route_free_active_theorem_path_v1.py`
- `tmp_route_free_active_theorem_path_probe.py`

The clean kernel core contains only the route-free kernel construction and
primitive directed-edge/flavor/substrate maps. It does not contain the old
observable functions:

```text
appearance_transport
disappearance_transport
h_geo_from_edge_covariance
lindblad_family_from_edge_covariance
```

The canonical active theorem entrypoint is:

```text
weak_route_free_active_theorem_path_v1.py
```

It exposes:

```text
RouteFreeEnergyFrameChannel
propagate_intrinsic_route_free_energy_frame_runtime
propagate_route_free_energy_frame_runtime
pure_energy_frame_flavor_density
route_free_energy_frame_runtime_summary
assert_active_theorem_path_clean
```

Closure claims use:

```text
propagate_intrinsic_route_free_energy_frame_runtime
```

which fixes the accepted intrinsic variational substrate law. The lower-level
generic runtime is retained only as a diagnostic helper.

## Active Source Graph

The active theorem modules are:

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

The old files are not deleted, but they are not part of this active theorem
source graph. They are preserved only as legacy diagnostic artifacts under the
quarantine boundary recorded in:

```text
WEAK_ROUTE_FREE_LEGACY_QUARANTINE_BOUNDARY_2026-05-08.md
```

## Probe

Output:

- `out/weak_batch17_eval_20260401/route_free_active_theorem_path_probe.json`

Source audit:

```text
active module count = 11
forbidden symbol count = 20
finding count = 0
```

Runtime smoke, appearance:

```text
point count = 9
max reduced trace error = 1.3322676295501878e-15
max joint trace error = 1.1102230246251565e-15
max Hermiticity error = 0.0
min reduced density eig = 0.0
min joint density eig = -6.150159473858636e-16
target probability final = 0.004907275040637661
```

Runtime smoke, disappearance:

```text
point count = 9
max reduced trace error = 6.217248937900877e-15
max joint trace error = 6.217248937900877e-15
max Hermiticity error = 0.0
min reduced density eig = 0.0
min joint density eig = -1.4303936529532949e-15
target probability final = 0.9919248212964812
```

The small negative joint eigenvalues are numerical roundoff.

Canonical probe metadata:

```text
canonical entrypoint =
weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime

canonical substrate law =
theta_prime = mu_w * (1 + q^2 + p^2 + (xi_ord - 1)^2) * sin(2 theta)
```

## Interpretation

The active theorem candidate is now source-isolated from:

- old weak bridge adapter
- old static topology path
- old appearance/disappearance transport observables
- old bridge `H_geo`
- old bridge Lindblad extraction
- benchmark strings, anchors, and suppressors

The active theorem path is:

```text
clean route-free kernel core
-> exact Q-sector history
-> physical energy-frame CP auxiliary
-> joint GKSL flavor-auxiliary runtime
-> partial trace
-> flavor projector probability
```

This is a structural improvement over the previous state, where the energy-frame
runtime still imported and computed old bridge objects.

## Closure Separation

Core math closure:

- Advanced, not complete.
- The active theorem source path is now isolated and source-audited.

Operational observable closure:

- Candidate path exists.
- Observable probabilities are read from reduced density projectors.
- The old production benchmark runners still use old code unless explicitly
  replaced later.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. If a production benchmark runner is later used, compute or estimate the
   relevant `M`, `K`, and mesh size `h` for that runner.
2. Only after theorem statement and integration boundary are clean, run
   benchmarks as validation or falsification.

The written theorem statement is documented in:

- `WEAK_ROUTE_FREE_ACTIVE_THEOREM_STATEMENT_2026-05-08.md`

The accepted intrinsic substrate boundary is documented in:

- `WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_ACCEPTANCE_2026-05-08.md`

## Verdict

Current label: canonical route-free physical energy-frame active theorem path.

Full physics closure: no.

Targeted open circle: isolate the active theorem path from legacy bridge and
heuristic observable residue.

What was actually done: split a clean route-free kernel core, removed adapter
and old helper imports from the active path, added a canonical active theorem
entrypoint with accepted intrinsic substrate wrapper, and verified source-audit
plus CP runtime smoke.

Legacy/heuristic residue: none found in the active theorem source graph by the
current forbidden-symbol audit. Legacy files still exist outside the active
path and are preserved only as diagnostic artifacts.

Does this directly serve closure: yes, because it prevents the previous error
of mixing theorem candidates with operational/heuristic bridge code.

Benchmark relevance: none.
