# Weak Route-Free Runtime Hooks Audit - 2026-05-07

## Current label

Route-free diagnostic runtime boundary exists. Full physics closure is absent.

This document records the first runtime-facing boundary for the route-free weak
kernel. It is not a benchmark branch and it is not an exact-history closure.

## Targeted Open Circle

The targeted open circle is the missing handoff from the route-free theorem
object to fixed-flavor propagation without reintroducing static topology,
route-mode tables, moving-bundle Berry terms, or synthetic damping gates.

The active route-free objects already avoid the old topology route layer:

- Edge space is the six directed flavor-transition operators.
- Channel projectors are built from source-target edge incidence.
- Couplings are pulled from fixed-flavor SM Hamiltonian feature operators.
- `H_geo` is pulled back as a traceless Hermitian fixed-flavor operator.
- The fixed-flavor connection is exactly zero.

The runtime boundary must preserve those facts.

## Runtime Hook Added

File:

- `weak_route_free_runtime_hooks_v1.py`

Public hook objects:

- `RouteFreeRuntimePoint`
- `route_free_bridge_state`
- `route_free_h_geo`
- `route_free_fixed_flavor_connection`
- `route_free_instantaneous_raw_operator_history`

The hook requires explicit runtime data:

- `energy_gev`
- `L_km`
- substrate state `x`
- substrate derivative `dx_dL`
- fixed-flavor `h_sm`

This is intentional. The route-free branch must not reconstruct hidden
phenomenological route weights from baseline, channel name, or benchmark
configuration.

## Diagnostic-Only Memory Shape

`route_free_instantaneous_raw_operator_history` returns the same shape expected
by raw operator-history consumers:

- `gamma`: mode covariance matrix
- `weights`: lag weights
- `ops`: fixed-flavor Lindblad operators

However, this is diagnostic-only. The lag weights are identically zero, so this
is an instantaneous CP family, not a nonlocal exact-history memory kernel.

This object must not be promoted to closure. It exists only to test the runtime
shape produced by the route-free pullback while the nonlocal kernel is still
being derived.

## Probe Result

Probe file:

- `tmp_route_free_runtime_hooks_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_runtime_hooks_probe.json`

Recorded result:

```json
{
  "h_geo": {
    "shape": [3, 3],
    "hermiticity_error": 0.0,
    "trace_abs": 3.308722450212111e-24,
    "norm": 1.5022769598459867e-08
  },
  "memory": {
    "gamma_shape": [2, 2],
    "weights_shape": [8, 2, 2],
    "op_count": 2,
    "gamma_hermiticity_error": 0.0,
    "weights_norm": 0.0,
    "op_norms": [1.0, 1.0]
  },
  "connection": {
    "shape": [3, 3],
    "norm": 0.0
  }
}
```

Interpretation:

- The pulled-back `H_geo` is fixed-flavor, Hermitian, and traceless up to roundoff.
- The runtime connection is zero, as required for the fixed-flavor basis.
- The returned raw-history shape is runtime-compatible at the data-structure level.
- The zero lag-weight norm confirms this is not an exact-history memory closure.

## Closure Separation

Core math closure:

- Not complete.
- The route-free quadratic kernel, projectors, covariance pullback, and fixed
  flavor operator family are theorem-candidate objects.
- The nonlocal exact-history lag kernel has not yet been derived.

Operational observable closure:

- Not complete.
- The active propagation code has not yet been patched to pass `h_sm`,
  source-target channel data, `x`, and `dx_dL` through the route-free adapter.
- The current hook file is an integration boundary, not the active observable path.

Benchmark result:

- None.
- No benchmark inference is made from this hook.
- Benchmark remains validation/falsification only.

## Remaining Open Circles

1. Derive the route-free nonlocal exact-history lag kernel from edge covariance
   dynamics instead of using instantaneous diagnostic weights.
2. Patch a separate route-free integration branch so the runtime passes explicit
   fixed-flavor `h_sm`, source-target channel data, `x`, and `dx_dL`.
3. Remove or quarantine all active static topology bridge calls in the route-free
   integration branch.
4. Only after the above, run benchmarks as falsification tests.

## Verdict

Current label: route-free diagnostic runtime boundary.

Full physics closure: no.

Targeted open circle: route-free runtime handoff without legacy route topology.

What was actually done: a runtime hook and probe boundary were recorded.

Legacy/heuristic residue: yes, the instantaneous raw-history family is
diagnostic-only and is not an active closure object.

Does this directly serve closure: yes, because it defines the allowed runtime
interface while explicitly blocking diagnostic memory shape from being promoted
to theorem closure.

Benchmark relevance: none.
