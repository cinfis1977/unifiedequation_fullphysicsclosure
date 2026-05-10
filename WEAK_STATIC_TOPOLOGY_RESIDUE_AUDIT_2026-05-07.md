# Weak Static Topology Residue Audit

Current label: representation-clean fixed-flavor path with active static-topology residue

Full physics closure? no

Targeted open circle:
- the active fixed-flavor `H_geo` and memory objects still depend on statically generated route weights, delays, locks, gate phases, holonomy phases, and orientations

## Active Dependency Chain

The active path is:

```text
weak_clean_physical_topology_v1.topology_for_channel
  -> ExactWeakBridge._route_modes
  -> ExactWeakBridge._quadratic_kernel
  -> ExactWeakBridge._dynamic_blocks
  -> appearance/disappearance theorem objects
  -> _mode_observables
  -> _response_matrix
  -> projected_weak_geometric_object
  -> h_geo
```

The memory path also depends on the same route-derived objects through:

```text
_mode_observables
  -> _response_matrix
  -> _memory_kernel_moments / _raw_operator_entries
  -> memory_raw_operator_exact_history
```

## Residue Found

The file `weak_clean_physical_topology_v1.py` still defines hardcoded channel-specific route arrays:

```text
weights
delays
locks
gate phases
holonomy phases
orientations
```

These arrays are not derived from the exact-history substrate state, Schur complement, uploaded graph Hessian, or microscopic kernel. They are static topology inputs.

Therefore they are legacy/heuristic residue in the active solution path.

## Additional Active Residues

The BATCH17 bridge also uses derived-but-still-prescriptive energy support constructs:

```text
_transport_phase_window
_support_weighted_energy_stats
_energy_resonance_scale
_auxiliary_hybrid_scale
_auxiliary_sheet_scale
```

Some of these are mathematically motivated by oscillation phase, but they still act as externally prescribed shape functions for the microscopic kernel rather than objects derived from the exact-history operator itself.

The finite energy derivative scale in `_mode_observables` is also prescriptive:

```text
domega = max(0.05 * abs(omega), 1e-3)
```

This is acceptable as a numerical diagnostic step only if the target derivative is independently defined. It is not itself a theorem-level physical object.

## Dormant Residues

The following anchor/reference helpers remain in the file but are not currently active in the public fixed-flavor connection path:

```text
_appearance_tail_anchor_gate
_appearance_reference_pi_metrics
_appearance_reference_pi_profile
_appearance_anchor_blocks
```

These must not be reintroduced into the active solution path unless rederived from a model-faithful theorem object.

## Closure Consequence

The connection cancellation fixed a representation error. It did not close the weak bridge.

The current active path still cannot be labeled `legacy-free, model-faithful, full physics -> math closure` because the microscopic kernel is seeded by static route topology.

## Required Structural Replacement

The static route arrays must be replaced by a route-free or operator-derived construction.

Acceptable closure directions:

- derive the edge/environment quadratic kernel directly from the uploaded full graph Hessian and substrate state, with no `RouteMode` precondition
- derive any reduced route weights from spectral measures of the exact microscopic operator, not from channel-specific arrays
- derive phase/holonomy observables from unitary transport or Schur-complement curvature, not from static `gate_phase` and `holo_phase` arrays

Rejected directions:

- retuning route constants
- replacing one static table with another static table
- using benchmark performance to choose topology weights
- hiding route constants behind smoother analytic windows

Core math closure:
- not closed
- active static topology remains a top-level open circle

Operational observable closure:
- not closed
- near-SM focused propagation after connection cancellation is representation consistency, not closure

Benchmark result:
- validation/falsification only
- no benchmark result can close this residue
