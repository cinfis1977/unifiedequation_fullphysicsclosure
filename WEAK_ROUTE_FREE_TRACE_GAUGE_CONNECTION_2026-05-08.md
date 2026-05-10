# Weak Route-Free Trace-Gauge Connection - 2026-05-08

## Current Label

Route-free covariance trace-gauge connection candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is the path-level normalization mismatch of the finite
normalized auxiliary representation.

The non-autonomous auxiliary reproduction diagnostic showed:

```text
rho_aux(L) = S_tilde(L) / Tr(S_tilde(L))
```

requires a source-to-observation covariance-trace cocycle to reproduce the
unnormalized physical force-noise kernel exactly.

## Structural Connection

Files added:

- `weak_route_free_trace_gauge_connection_v1.py`
- `tmp_route_free_trace_gauge_connection_probe.py`

Define:

```text
T(L) = Tr(S_tilde(L))
g(L) = sqrt(T(L))
```

The finite normalized auxiliary requires:

```text
G_tr(L,s) = g(s) / g(L)
          = sqrt(T(s) / T(L))
```

as the trace-gauge cocycle from source `s` to observation `L`.

The local differential connection is:

```text
A_tr(L) = - d/dL log g(L)
        = -1/2 d/dL log T(L)
```

so:

```text
G_tr(L,s) = exp(integral_s^L A_tr(u) du)
```

This is not a fit parameter. It is the connection induced by representing an
unnormalized covariance operator with a normalized finite auxiliary density.

## Probe

Output:

- `out/weak_batch17_eval_20260401/route_free_trace_gauge_connection_probe.json`

The probe applies the trace-gauge cocycle to the local-scale auxiliary
regression and compares against the non-autonomous physical force-noise target.

### Appearance

At finest diagnostic grid:

```text
dL = 0.015625
trace relative span = 0.0004704059641981236
connection min = -0.00011846536347093206
connection max = -0.00011673876457507504
exact cocycle min = 0.9997648245405832
exact cocycle max = 1.0
local-scale relative residual = 0.00013473585357956521
exact-gauge relative residual = 1.1011502893760535e-15
integrated-gauge relative residual = 5.269740934610709e-11
```

### Disappearance

At finest diagnostic grid:

```text
dL = 0.015625
trace relative span = 0.0004704059641981236
connection min = -0.00011846536347093206
connection max = -0.00011673876457507504
exact cocycle min = 0.9997648245405832
exact cocycle max = 1.0
local-scale relative residual = 0.00013468871014064027
exact-gauge relative residual = 1.204076063548324e-15
integrated-gauge relative residual = 5.269704195420572e-11
```

Grid refinement:

```text
integrated gauge residual:
  dL = 0.125000  -> ~3.19e-09
  dL = 0.062500 -> ~8.24e-10
  dL = 0.031250 -> ~2.09e-10
  dL = 0.015625 -> ~5.27e-11
```

## Interpretation

The trace-gauge connection closes the finite normalized auxiliary's path-level
force-noise normalization mismatch.

The exact trace-ratio cocycle reproduces the physical force-noise target to
machine precision. The differential connection integrated with the current
finite-difference/trapezoid diagnostic converges toward the same result under
grid refinement.

This still does not prove full weak closure. It closes only the covariance trace
normalization piece of the path-level auxiliary force-noise reproduction.

A second independent path connection is documented in:

- `WEAK_ROUTE_FREE_METRIC_GAUGE_EQUIVALENCE_2026-05-08.md`

That metric-gauge connection is required because the Lyapunov contractive
coordinate frame itself moves along the substrate path.

## Closure Separation

Core math closure:

- Advanced, not complete.
- The finite auxiliary now has a model-derived trace-gauge connection for
  path-level force-noise reproduction.

Operational observable closure:

- Not complete.
- No production weak bridge was changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Combine the trace-gauge and metric-gauge corrected auxiliary path with the
   non-autonomous response/correction identity.
2. Build a full path-level enlarged CP runtime with both gauge connections.
3. Prove the reduced trace-out theorem for response, correction, and force-noise
   together.
4. Only after theorem-level runtime closure, integrate into production weak
   bridge and benchmark as validation or falsification.

## Verdict

Current label: route-free covariance trace-gauge connection candidate.

Full physics closure: no.

Targeted open circle: finite auxiliary covariance trace normalization along
non-autonomous paths.

What was actually done: derived and tested
`A_tr(L) = -1/2 d/dL log Tr(S_tilde(L))`, verified the exact trace-ratio cocycle
reproduces path-level force-noise to machine precision, and verified the
differential connection converges under grid refinement.

Legacy/heuristic residue: no benchmark constants, scalar gates, clipping,
synthetic suppressors, route tables, or fitted scales were introduced. The
cocycle is derived from the physical covariance trace.

Does this directly serve closure: yes, because it removes the finite auxiliary's
path-level covariance normalization mismatch without using a phenomenological
scale.

Benchmark relevance: none.
