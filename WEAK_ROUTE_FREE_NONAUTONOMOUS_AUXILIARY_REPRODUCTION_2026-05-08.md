# Weak Route-Free Non-Autonomous Auxiliary Reproduction - 2026-05-08

## Current Label

Route-free non-autonomous auxiliary force-noise reproduction diagnostic.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the finite normalized auxiliary CP boundary
reproduces the physical force-noise kernel along a changing substrate path.

The local frozen result showed:

```text
rho_aux = S_tilde / Tr(S_tilde)
B_i = sqrt(Tr(S_tilde)) |0><C_i|
```

reproduces the local physical force-noise kernel. The non-autonomous question is
whether the same local rule works when `Tr(S_tilde)` changes along the path.

## Diagnostic

Files added:

- `weak_route_free_nonautonomous_auxiliary_reproduction_v1.py`
- `tmp_route_free_nonautonomous_auxiliary_reproduction_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_nonautonomous_auxiliary_reproduction_probe.json`

The probe compares the auxiliary quantum-regression correlation against the
direct auxiliary amplitude target:

```text
N(L,s) = C(L) U(L,s) S_tilde(s) C(s)^dagger
```

Three finite-density representations are tested:

```text
unscaled:
  B_i(t) = |0><C_i(t)|

local-scale:
  B_i(t) = sqrt(Tr(S_tilde(t))) |0><C_i(t)|

source-scale / trace-gauge:
  B_i(L;s) = sqrt(Tr(S_tilde(s))) |0><C_i(L)|
  B_j(s)   = sqrt(Tr(S_tilde(s))) |0><C_j(s)|
```

The source-scale representation is equivalent to adding a scalar trace-gauge
cocycle:

```text
sqrt(Tr(S_tilde(s)) / Tr(S_tilde(L)))
```

to the local-scale final port.

This is not a benchmark fit. It is the normalization correction induced by
representing an unnormalized covariance as a normalized finite auxiliary
density.

## Probe Results

### Appearance

At finest diagnostic grid:

```text
dL = 0.015625
trace min = 209990.213916167
trace max = 210089.01785925624
trace relative span = 0.0004704059641981236
unscaled relative residual = 0.9999952390071788
local-scale relative residual = 0.00013473585357956521
source-scale / trace-gauge relative residual = 1.031759741840166e-15
```

### Disappearance

At finest diagnostic grid:

```text
dL = 0.015625
trace min = 209990.213916167
trace max = 210089.01785925624
trace relative span = 0.0004704059641981236
unscaled relative residual = 0.9999952390077266
local-scale relative residual = 0.00013468871014064027
source-scale / trace-gauge relative residual = 1.1484358375950906e-15
```

## Interpretation

The finite normalized auxiliary reproduces the non-autonomous force-noise target
only when the covariance trace normalization is transported consistently from
source to observation.

The purely local rule:

```text
B_i(t) = sqrt(Tr(S_tilde(t))) |0><C_i(t)|
```

is close in this diagnostic path, but not exact. The residual does not disappear
under grid refinement because it comes from the path variation of
`Tr(S_tilde)`, not from quadrature error.

Therefore the finite auxiliary path still needs a theorem-level trace-gauge
connection, or an alternative auxiliary representation that carries the
unnormalized covariance directly.

The physical energy-frame successor uses the alternative route. In the energy
frame:

```text
S_E = I
```

so the finite normalized auxiliary has constant covariance trace and does not
need the contractive-frame trace-gauge. That successor diagnostic is documented
in:

- `WEAK_ROUTE_FREE_ENERGY_FRAME_AUXILIARY_REPRODUCTION_2026-05-08.md`

The trace-gauge connection is documented in:

- `WEAK_ROUTE_FREE_TRACE_GAUGE_CONNECTION_2026-05-08.md`

It derives:

```text
A_tr(L) = -1/2 d/dL log Tr(S_tilde(L))
G_tr(L,s) = exp(integral_s^L A_tr(u) du)
          = sqrt(Tr(S_tilde(s)) / Tr(S_tilde(L)))
```

and verifies that applying this gauge to local-scale auxiliary regression
reproduces the path-level physical force-noise target to machine precision.

## Closure Separation

Core math closure:

- Advanced, not complete.
- Path-level force-noise reproduction is exact with source-scale/trace-gauge
  normalization.
- A purely local normalized finite auxiliary is not exact when covariance trace
  changes.

Operational observable closure:

- Not complete.
- No production weak bridge was changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Combine the trace-gauge corrected force-noise reproduction with the
   non-autonomous response/correction identity.
2. Build a path-level enlarged CP runtime and prove the reduced trace-out
   theorem.
3. Only after theorem-level runtime closure, integrate into production weak
   bridge and benchmark as validation or falsification.

## Verdict

Current label: route-free non-autonomous auxiliary force-noise reproduction
diagnostic.

Full physics closure: no.

Targeted open circle: path-level reproduction of the physical force-noise kernel
by the finite enlarged auxiliary.

What was actually done: compared unscaled, local-scale, and trace-gauge
source-scale auxiliary regression against the non-autonomous force-noise target.

Legacy/heuristic residue: no benchmark constants, scalar gates, clipping,
synthetic suppressors, route tables, or fitted covariance scales were
introduced. The trace-gauge factor is derived from `Tr(S_tilde)`.

Does this directly serve closure: yes, because it exposes the exact
normalization connection required for a finite normalized auxiliary to reproduce
path-level force-noise.

Benchmark relevance: none.
