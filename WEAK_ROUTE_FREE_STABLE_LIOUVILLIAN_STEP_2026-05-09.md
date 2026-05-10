# Weak Route-Free Stable Liouvillian Step

Date: 2026-05-09

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: rejected active correction / remaining numerical-analysis open
circle.

Full physics closure: no.

Targeted open circle: production-grade physical-baseline finite-step runtime
stability.

Benchmark relevance: none for construction; validation/falsification only
afterward.

## Problem

The active runtime step is mathematically:

```text
rho(L+dL) = exp(dL G_L) rho(L)
```

where `G_L` is the finite-dimensional GKSL Liouvillian. The previous
implementation formed the exponential action by diagonalizing `G_L`:

```text
V exp(dL Lambda) V^{-1} vec(rho).
```

For non-normal Liouvillian matrices on long physical baselines this is
numerically fragile and can overflow or produce `NaN` even when the intended
finite-dimensional semigroup action is the correct theorem object.

## Attempted Structural Change

File:

```text
weak_route_free_energy_frame_cp_helpers_v1.py
```

Function:

```text
exact_liouvillian_step
```

was tested with a direct semigroup-action fallback:

```text
1. Fast eigensystem action when exp(dL lambda_j) is finite.
2. scipy.sparse.linalg.expm_multiply(dL * G_L, vec(rho)) fallback when the
   eigensystem action would be non-finite or singular.
```

This computes the same mathematical object `exp(dL G_L) rho`.

## Outcome

The attempted direct `expm_multiply` fallback was too slow for the current
1089-dimensional dense Liouvillian broad-validation workload and timed out at
the one-hour command limit. It was therefore not retained as the active runtime
path.

The active runtime remains the eigensystem frozen-step implementation on the
stable `points = 33` validation grid. Coarse-grid long-baseline overflow remains
a numerical-analysis open circle, not a physics closure.

## Why This Is Not A Benchmark Patch

No physics parameter changed:

```text
H_SM unchanged
physical feature pullback unchanged
Q-sector kernel unchanged
intrinsic substrate law unchanged
auxiliary GKSL object unchanged
probability readout unchanged
```

No suppressor, gate, anchor, scale, window, or benchmark-shaped tuning was
introduced.

## Theorem Boundary

The continuous theorem remains the non-autonomous finite-dimensional GKSL
propagator. The finite-grid runtime remains the frozen product:

```text
Phi_h = product_k exp((L_{k+1}-L_k) G_{L_k}).
```

The implementation change is numerical: apply each exponential action directly
instead of diagonalizing a non-normal generator.

## Verdict

Current label: stable Liouvillian semigroup-action runtime candidate.

Full physics closure: no.

What was actually done: tested and rejected an active `expm_multiply` fallback
because it was not production-practical in the current dense implementation.
The active source was restored to the fast eigensystem semigroup step.

Legacy/heuristic residue: none added.

Does this directly serve closure: yes as a diagnostic localization. It shows
that production-grade step control remains open and cannot be solved by naively
dropping dense `expm_multiply` into the active runtime.

Benchmark relevance: none for construction; validation/falsification only.
