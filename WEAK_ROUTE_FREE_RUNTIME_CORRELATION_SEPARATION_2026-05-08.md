# Weak Route-Free Runtime / Correlation Diagnostic Separation

Date: 2026-05-08

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: active runtime boundary correction.

Full physics closure: no.

Targeted open circle: exact-history runtime surviving physical-baseline
validation without importing diagnostic-only global correlation propagators into
the active GKSL runtime.

Benchmark relevance: validation/falsification only.

## Problem

The active runtime previously called:

```text
energy_frame_cp_path(states, ops, L_grid)
```

and then used only:

```text
energy_path.points
```

for propagation.

However, `energy_frame_cp_path` also computes global backward propagators for
correlation reproduction diagnostics:

```text
original_correlation_points
bare_energy_correlation_points
full_energy_correlation_points
```

Those diagnostics require exponentiating Q-sector generators over the full
physical baseline. On long baselines such as NOvA, this can overflow even
though the local finite-dimensional GKSL runtime only needs the local generator
objects.

## Structural Change

File:

```text
weak_route_free_energy_frame_runtime_v1.py
```

Change:

```text
energy_frame_cp_path(...)
```

was replaced in the active runtime by:

```text
energy_frame_points(...)
```

The runtime now constructs only the local energy-frame generator points needed
by:

```text
propagate_energy_frame_enlarged_cp(...)
```

The global correlation reproduction theorem remains in its own diagnostic
module and is not deleted.

## Why This Is Not A Benchmark Patch

No probability rescaling, coupling suppression, baseline window, tuned scalar,
or channel-specific gate was introduced.

The change removes an unused diagnostic calculation from the active runtime
path. It does not alter the local Q-sector kernel construction, the physical SM
feature pullback, the intrinsic substrate law, the auxiliary GKSL generator, or
the partial-trace observable readout.

## Theorem Boundary

The active physical runtime theorem only needs:

```text
local L -> RouteFreeEnergyFramePoint(L)
local L -> GKSL generator G_L
rho_joint(L_{k+1}) = exp((L_{k+1}-L_k) G_{L_k}) rho_joint(L_k)
```

Global correlation reproduction is a separate theorem object:

```text
C(L_f) U(L_f,L) C(L)^dagger
```

It must not be a prerequisite for running a local CPTP flavor propagation.

## Verdict

Current label: active runtime/correlation diagnostic separation.

Full physics closure: no.

What was actually done: separated the local runtime propagation object from the
global correlation reproduction diagnostic object.

Legacy/heuristic residue: none added. A diagnostic-only computation was removed
from the active runtime path.

Does this directly serve closure: yes, because the physical-baseline runtime
must be defined by local GKSL generators, not by an unused global diagnostic
propagator that can overflow independently.

Benchmark relevance: validation/falsification only.
