# Weak Route-Free Differential Passivity - 2026-05-08

## Current Label

Route-free physical energy metric passivity result.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is which moving metric can support a theorem-level
path CP dilation for the exact-history Q-sector.

Earlier local frozen auxiliary work used a Lyapunov/contractive coordinate
metric. That metric is valid for a frozen kernel, but the non-autonomous path
test showed that forcing the metric-gauged contractive generator directly into
GKSL/passive form fails.

This diagnostic tests the differential passivity identity directly:

```text
D(L) = -[A(L)^dagger M(L) + M(L) A(L) + dM(L)/dL]
```

where:

```text
A(L) = exact Q-sector first-order generator
M(L) = physical Q energy metric
```

The physical Q energy metric is:

```text
M_Q(L) = diag(K_QQ(L), M_Q(L))
```

and is not fitted to benchmark data.

## Diagnostic

Files:

- `weak_route_free_differential_passivity_v1.py`
- `tmp_route_free_differential_passivity_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_differential_passivity_probe.json`

The probe compares two candidate metrics:

1. Physical Q energy metric:

```text
M_energy = diag(K_QQ, M_Q)
```

2. Contractive Lyapunov metric from the frozen auxiliary coordinate system.

## Probe Results

At the finest grid:

```text
dL = 0.015625
```

Appearance:

```text
physical energy metric differential passive = true
physical differential damping min = -0.0
physical differential damping max = 0.01
contractive metric differential passive = false
contractive differential damping min = -1601.6727792050588
```

Disappearance:

```text
physical energy metric differential passive = true
physical differential damping min = -0.0
physical differential damping max = 0.01
contractive metric differential passive = false
contractive differential damping min = -1601.6727792050588
```

The result is stable under grid refinement from 17 to 129 points.

## Interpretation

The physical energy metric is the correct route-free passivity metric for the
exact-history Q-sector path.

The contractive Lyapunov frame is not the correct theorem object for the
non-autonomous path-level CP dilation. Its frozen-kernel utility does not
survive the differential passivity test.

This is why the previous metric-gauge auxiliary GKSL attempt failed: it tried
to preserve path equivalence in a coordinate frame that is not differentially
passive.

The theorem direction is therefore:

```text
z_E(L) = M_energy(L)^{1/2} z(L)
```

not:

```text
z_P(L) = P(L)^{1/2} z(L)
```

The physical energy-frame consequence is tested in:

- `WEAK_ROUTE_FREE_ENERGY_FRAME_CP_DILATION_2026-05-08.md`

## Closure Separation

Core math closure:

- Advanced, not complete.
- The correct path passivity metric has been identified as the physical Q
  energy metric.
- The frozen contractive Lyapunov metric is rejected for path-level GKSL
  closure.

Operational observable closure:

- Not complete.
- No production weak bridge was changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Promote the physical energy-frame passivity result into an enlarged CP
   runtime theorem.
2. Combine the energy-frame auxiliary with the trace-gauge/source-scale
   normalization for finite auxiliary force-noise reproduction.
3. Connect the reduced CP trace-out to the weak flavor density propagation.
4. Only after theorem-level runtime closure, use benchmarks as validation or
   falsification.

## Verdict

Current label: route-free physical energy metric passivity result.

Full physics closure: no.

Targeted open circle: identify a non-heuristic moving metric that can support a
path-level CP dilation.

What was actually done: tested differential passivity of the physical Q energy
metric and the frozen contractive Lyapunov metric along the same route-free
path.

Legacy/heuristic residue: no benchmark constants, scalar gates, route tables,
synthetic suppressors, clipping, fitted windows, or tuned scales were
introduced.

Does this directly serve closure: yes, because it selects the intrinsic
passivity metric from the exact Q-sector energy instead of a frozen auxiliary
coordinate artifact.

Benchmark relevance: none.
