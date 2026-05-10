# Weak Route-Free Split Augmented Memory - 2026-05-08

## Current Label

Route-free split augmented-memory candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is integration of the Q-sector dissipative plus
Lamb-shift split into the augmented memory state itself.

The previous decomposition existed at coefficient-bin level:

```text
C_n = D_n + i S_n
```

where `D_n` feeds the dissipative Kossakowski block and `S_n` feeds a
Hamiltonian/Lamb-shift operator. That was structurally necessary, but not yet an
augmented runtime memory object.

## Structural Change

File added:

- `weak_route_free_split_augmented_memory_v1.py`

The split augmented object carries four auxiliary Q-sector families:

```text
direct_dissipative_aux
adjoint_dissipative_aux
direct_lamb_aux
adjoint_lamb_aux
```

The adjoint families are needed because the Hermitian coefficient block is:

```text
D_ij = (K_ij + K_ji^*) / 2
```

and the Lamb-shift coefficient block is:

```text
S_ij = (K_ij - K_ji^*) / (2i)
```

For the adjoint coefficient, the auxiliary system evolves under the conjugate
Q-sector generator:

```text
z_adj' = A_Q^* z_adj + B_i^* drive_ij
```

This avoids pretending that the full non-Hermitian memory coefficient is a
dissipator. The split is carried by state variables, not by a finite lag table.

## Runtime Hook

`weak_route_free_runtime_hooks_v1.py` now exposes:

- `route_free_zero_split_augmented_memory`

This creates the zero split-auxiliary state for a route-free runtime point.

The object is not yet connected to the active propagation runner.

## Probe

Probe file:

- `tmp_route_free_split_augmented_memory_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_split_augmented_memory_probe.json`

The probe advances the split auxiliary state with constant input and compares it
against the coefficient-bin decomposition sum.

Recorded agreement:

- appearance dissipative relative error: `1.0478438023365048e-13`
- appearance total relative error: `1.0479116234441401e-13`
- disappearance dissipative relative error: `1.0367017025536082e-13`
- disappearance total relative error: `1.0365782745503286e-13`

The Lamb-shift channel is much smaller in this diagnostic point, so its relative
error is less informative; the absolute errors remain around `6e-20`.

Generator invariants:

- split tails are Hermitian up to roundoff
- split tails are trace-free up to roundoff
- no route topology tables or benchmark-shaped suppressors enter the object

## Closure Separation

Core math closure:

- Advanced, not complete.
- The Q-sector memory can now be represented as split augmented state variables
  for dissipative and Lamb-shift channels.

Operational observable closure:

- Not complete.
- The active runtime still does not propagate this split augmented state along
  a non-autonomous baseline grid.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Build the route-free non-autonomous propagation branch that evolves density,
   substrate state, and split Q-sector memory together along `L`.
2. Pass explicit `h_sm`, source-target flavor data, `x`, and `dx_dL` into that
   branch without static route topology.
3. Keep benchmark as validation/falsification only after the structural branch
   exists.

## Verdict

Current label: route-free split augmented-memory candidate.

Full physics closure: no.

Targeted open circle: integrating dissipative plus Lamb-shift memory into the
augmented Q-sector state.

What was actually done: added split auxiliary state families and verified that
they reproduce coefficient-bin decomposition under constant input.

Legacy/heuristic residue: no benchmark constants, route tables, reference
windows, or synthetic suppressors in the new object.

Does this directly serve closure: yes, because it replaces unsplit memory tail
handling with a state-level dissipative/Lamb-shift split.

Benchmark relevance: none.
