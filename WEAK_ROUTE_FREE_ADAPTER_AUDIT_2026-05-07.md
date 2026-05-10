# Weak Route-Free Adapter Audit

Current label: diagnostic-only route-free bridge adapter with explicit physical inputs

Full physics closure? no

Targeted open circle:
- prepare route-free runtime integration without hidden SM defaults or channel-name inference

What was actually done:
- added `weak_route_free_bridge_adapter_v1.py`
- added `tmp_route_free_adapter_probe.py`
- compiled adapter and kernel
- ran an explicit-input smoke probe
- did not integrate the adapter into the active benchmark path

Legacy/heuristic residue:
- no static route topology
- no channel-name parsing
- no default PMNS/oscillation parameter insertion
- no benchmark constants
- diagnostic probe uses an explicit sample Hermitian `H_SM`; it is not a benchmark or physical fit

Does this directly serve closure? yes
- it enforces explicit `source_flavor`, `target_flavor`, `H_SM`, `x`, and `dx_dL`
- it prevents the route-free bridge from silently reconstructing physical information unavailable in the old API
- it defines the runtime-facing object shape needed for a proper integration branch

Benchmark relevance: none

Probe output:
- `out/weak_batch17_eval_20260401/route_free_adapter_probe.json`

Probe results:
- appearance `H_geo` Hermiticity error: `0.0`
- appearance `H_geo` trace magnitude: `3.308722450212111e-24`
- appearance Lindblad count: `2`
- appearance min rate: `3.183404779868757e-08`
- disappearance `H_geo` Hermiticity error: `0.0`
- disappearance `H_geo` trace magnitude: `2.6469779601696886e-23`
- disappearance Lindblad count: `4`
- disappearance min rate: `1.8756870800501516e-14`

Core math closure:
- not closed
- adapter is an executable theorem-candidate boundary, not a proof

Operational observable closure:
- not closed
- exact-history runtime still uses the old bridge API

Benchmark result:
- none

Next required structural runtime changes:
- pass `H_SM` explicitly to bridge calls from `propagate_weak_closure`
- pass `dx_dL` explicitly to `h_geo` and memory calls
- add explicit `source_flavor` and `target_flavor` to the runtime/channel configuration
- keep public fixed-flavor `connection = 0`
