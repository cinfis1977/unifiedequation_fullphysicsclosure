# Weak Route-Free Energy-Frame Active Path Audit - 2026-05-08

## Current Label

Route-free energy-frame active theorem path residue audit, superseded by
canonical active path source audit.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the new energy-frame route-free candidate
silently reintroduces old weak-sector residue:

- static topology
- route tables
- `RouteMode`
- `CleanChannelGeometry`
- heuristic appearance/disappearance connection
- benchmark anchors
- scalar gates or suppressors

## Audited Files

The earlier active candidate path was:

- `weak_route_free_energy_frame_cp_v1.py`
- `weak_route_free_energy_frame_auxiliary_reproduction_v1.py`
- `weak_route_free_energy_frame_enlarged_cp_dynamics_v1.py`
- `weak_route_free_energy_frame_runtime_v1.py`

Probe files:

- `tmp_route_free_energy_frame_cp_probe.py`
- `tmp_route_free_energy_frame_auxiliary_reproduction_probe.py`
- `tmp_route_free_energy_frame_enlarged_cp_dynamics_probe.py`
- `tmp_route_free_energy_frame_runtime_probe.py`

## Search Result

Old weak bridge/topology symbols searched:

```text
weak_clean_physical_topology
RouteMode
CleanChannelGeometry
_appearance_transport_map
_conversion_selector
connection(
```

Result:

```text
no matches in active energy-frame candidate files
```

Broad residue terms searched:

```text
route
gate
anchor
benchmark
suppress
window
scale
profile
heuristic
topology
Pi_
connection
```

The only material hit requiring interpretation is:

```text
covariance_port_scale = sqrt(n)
```

where:

```text
n = dim(z_E)
rho_aux = I/n
B_i = sqrt(n) |0><C_E,i|
```

This is not a fitted scale. It is the exact normalization required to represent
the unnormalized covariance:

```text
S_E = I
```

using a normalized finite auxiliary density:

```text
rho_aux = I/n
```

## Interpretation

The active energy-frame path does not depend on the old static topology or
connection machinery.

Later in the same closure cycle, the audit was strengthened. The old
route-free kernel file still contained unused observable functions, and the
runtime still imported helper modules that pulled legacy code. Those residues
were removed from the active source graph by:

- adding `weak_route_free_kernel_core_v1.py`
- adding `weak_route_free_energy_frame_cp_helpers_v1.py`
- adding `weak_route_free_active_theorem_path_v1.py`

The current canonical source audit is documented in:

- `WEAK_ROUTE_FREE_ACTIVE_THEOREM_PATH_2026-05-08.md`

The remaining explicit channel dependence is the fixed source/target flavor
choice used to select edge operators. That is not a route table; it is the
definition of the measured channel.

The active observable readout is:

```text
P_{alpha -> beta}(L) = <beta| Tr_aux(rho_joint(L)) |beta>
```

not a separately constructed appearance/disappearance score object.

## Closure Separation

Core math closure:

- Advanced, not complete.
- The active energy-frame candidate path is clean with respect to the searched
  legacy residues.

Operational observable closure:

- Candidate path exists.
- The old production bridge has not yet been replaced or quarantined.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. If a production benchmark runner is later used, compute or estimate the
   relevant `M`, `K`, and mesh size `h` for that runner.
2. Only after that integration boundary is clean, run benchmarks as validation
   or falsification.

## Verdict

Current label: route-free energy-frame active theorem path residue audit.

Full physics closure: no.

Targeted open circle: legacy residue in the new active energy-frame candidate
path.

What was actually done: searched the active candidate files for old topology,
connection, benchmark-gate, and scalar-suppressor residue.

Legacy/heuristic residue: no active old topology/connection symbols were found.
The only normalization scale is `sqrt(dim(z_E))`, derived from `S_E = I` and
`rho_aux = I/n`.

Does this directly serve closure: yes, because it prevents another accidental
promotion of a heuristic path into a closure claim.

Benchmark relevance: none.
