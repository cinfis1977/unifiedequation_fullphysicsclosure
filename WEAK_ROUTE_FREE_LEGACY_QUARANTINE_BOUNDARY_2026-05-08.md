# Weak Route-Free Legacy Quarantine Boundary - 2026-05-08

## Current Label

Route-free active theorem path with legacy diagnostic quarantine.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the old weak production runners should be
deleted, hard-disabled, or preserved.

The closure-only decision is:

```text
Preserve old files as legacy diagnostics, but exclude them from theorem and
closure claims.
```

Deletion would risk losing useful failure evidence. Hard-disabling would be a
production policy change rather than a mathematical closure step. Preservation
with an explicit quarantine boundary keeps the history available while
preventing the previous error: mixing theorem candidates with legacy bridge
machinery.

## Canonical Theorem Entrypoint

The only canonical active theorem entrypoint is:

```text
weak_route_free_active_theorem_path_v1.py
```

Closure claims must flow through:

```text
weak_route_free_active_theorem_path_v1.py
-> propagate_route_free_energy_frame_runtime
-> energy-frame joint GKSL
-> partial trace
-> flavor projector probability
```

The active source graph is the list declared in:

```text
ACTIVE_THEOREM_MODULES
```

inside:

```text
weak_route_free_active_theorem_path_v1.py
```

Current audit:

```text
out/weak_batch17_eval_20260401/route_free_active_theorem_path_probe.json
```

Result:

```text
active module count = 11
forbidden symbol count = 20
finding count = 0
```

## Quarantined Legacy Classes

The following classes of files are legacy diagnostic artifacts unless explicitly
rewritten into the active theorem graph:

```text
weak_clean_* bridge/topology/observable files
weak_full_closure_core_v1_DROPIN.py
weak_closure_native_* runners
weak_clean_pack_runner_v1.py
score_nova_minos_t2k_penalty.py
run_weak_* benchmark/ablation runners
temp_* weak benchmark probes
old BATCH15/BATCH16/BATCH17 handoff files outside the active theorem path
```

They may be used for:

```text
historical comparison
failure autopsy
data-pack inspection
legacy benchmark reproduction
```

They may not be used for:

```text
full physics closure claims
model-faithful theorem claims
active appearance/disappearance observable definitions
proof of benchmark-preserving closure
```

## No Benchmark Drift Rule

Benchmark runners remain outside the theorem boundary.

Before any benchmark can be interpreted, the theorem boundary must be accepted:

```text
accepted substrate law
continuous GKSL theorem boundary
active source graph clean
legacy paths quarantined
```

The accepted substrate law is recorded in:

```text
WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_ACCEPTANCE_2026-05-08.md
```

After that, benchmarks can only be used as:

```text
validation or falsification.
```

They cannot be used to tune route gates, suppressors, anchors, profile windows,
or output rescalings.

## Closure Separation

Core math closure:

- Advanced, not complete.
- The active source graph has a quarantine boundary against legacy code.

Operational observable closure:

- Candidate path exists through reduced density and flavor projectors.
- Legacy production runners have not been made canonical.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. If a production benchmark runner is later used, compute or estimate the
   relevant `M`, `K`, and mesh size `h` for that runner.
2. Only after the theorem boundary is accepted, use benchmarks as validation or
   falsification.

## Verdict

Current label: route-free active theorem path with legacy diagnostic
quarantine.

Full physics closure: no.

Targeted open circle: decide whether old weak production runners are disabled
or preserved.

What was actually done: chose preservation as diagnostic-only legacy material
and recorded that closure claims must use only the canonical route-free active
theorem path.

Legacy/heuristic residue: legacy files still exist, but are outside the active
theorem boundary and cannot support closure claims.

Does this directly serve closure: yes, because it prevents accidental reuse of
legacy bridge machinery as theorem evidence.

Benchmark relevance: none.
