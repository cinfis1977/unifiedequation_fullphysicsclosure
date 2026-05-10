# Weak Route-Free Operator-Modulus Component Audit

Date: 2026-05-09

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: operator-modulus component audit exists.

Full physics closure: no.

Targeted open circle: numerical step-control theorem for the active route-free
runtime.

Benchmark relevance: none.

## Probe

Script:

```text
tmp_route_free_operator_modulus_component_audit.py
```

Artifact:

```text
out/weak_batch17_eval_20260401/route_free_operator_modulus_component_audit_33_py314_fastpc.json
```

Active path change:

```text
none
```

## Result

Maximum sampled `K` by component:

```text
system_hamiltonian      = 0.0
auxiliary_hamiltonian   = 0.00036704706466521444
interaction_hamiltonian = 0.0000011115986520319717
joint_hamiltonian_direct = 0.000367048457632931
collapse_dissipator     = 0.0645366242285073
total_direct            = 0.06472016078640548
```

Maximum global CP-contractive diagnostic bound by component:

```text
system_hamiltonian      = 0.0
auxiliary_hamiltonian   = 0.7012305092579578
interaction_hamiltonian = 0.0007649726821632528
joint_hamiltonian_direct = 0.7012305309594946
collapse_dissipator     = 104.66861450542685
total_direct            = 105.32591538310777
```

Dominant physical component:

```text
collapse_dissipator in 12/12 representative channels
```

## Interpretation

The overly large trace-norm frozen-step diagnostic is not primarily caused by
the system Hamiltonian, auxiliary Hamiltonian, or interaction Hamiltonian. It is
caused by the collapse/dissipator representation.

Therefore, a Hamiltonian-only interaction-picture split would not close the
step certificate. The next theorem target must be the dissipative/Kossakowski
part.

## Verdict

Current label: component-level source of numerical certificate looseness
identified.

Full physics closure: no.

What was actually done: split the operator-modulus diagnostic into system
Hamiltonian, auxiliary Hamiltonian, interaction Hamiltonian, and collapse
dissipator components.

Legacy/heuristic residue: none added to the active solution path.

Does this directly serve closure: yes. It redirects the numerical theorem work
from Hamiltonian splitting to a dissipator/Kossakowski certificate.

Benchmark relevance: none.
