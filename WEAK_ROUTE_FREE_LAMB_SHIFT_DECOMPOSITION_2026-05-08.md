# Weak Route-Free Lamb-Shift Decomposition - 2026-05-08

## Current Label

Route-free memory coefficient decomposition candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is the anti-Hermitian part of the Q-sector memory
coefficient.

The route-free exact-history kernel produces a directed-edge coefficient:

```text
C_n = V^dagger [ integral_{n dL}^{(n+1)dL} G_EQ(t) dt ] V
```

The previous raw-history compatibility hook used only:

```text
HermitianPart(C_n)
```

That is acceptable only as a diagnostic dissipative projection. It is not a
complete theorem-level memory generator unless the skew-correlation part is also
accounted for.

## Structural Decomposition

File added:

- `weak_route_free_lamb_shift_v1.py`

For each memory coefficient bin:

```text
C_n = D_n + i S_n
```

with:

```text
D_n = (C_n + C_n^dagger)/2
S_n = (C_n - C_n^dagger)/(2i)
```

Both `D_n` and `S_n` are Hermitian matrices.

The dissipative part remains a Kossakowski block:

```text
Diss_n(rho) = sum_{i,j} (D_n)_{ij} CrossDiss(rho, L_i, L_j)
```

The skew-correlation part is converted into a Lamb-shift candidate:

```text
H_LS,n = TracelessHermitian( sum_{i,j} (S_n)_{ij} L_i^dagger L_j )
```

and acts as:

```text
LS_n(rho) = -i [ H_LS,n, rho ]
```

This is the standard correlation-matrix split: Hermitian real block to
dissipation, Hermitian imaginary/skew block to Hamiltonian renormalization.

## Runtime Hook

`weak_route_free_runtime_hooks_v1.py` now exposes:

- `route_free_q_sector_dissipative_lamb_shift_history`

It returns:

```text
dissipative_weights: (n_lag, n_mode, n_mode)
lamb_shift_ops:      tuple[3x3 operator per lag]
history_ops:         tuple[3x3 Lindblad operator]
```

This is a structural history decomposition API, not an active benchmark path.

## Probe

Probe file:

- `tmp_route_free_lamb_shift_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_lamb_shift_probe.json`

Recorded facts for the diagnostic point:

- appearance dissipative history shape: `(9, 2, 2)`
- disappearance dissipative history shape: `(9, 4, 4)`
- Lamb-shift operator count: `9` per channel
- maximum Lamb-shift operator Hermiticity error: `0.0`
- maximum Lamb-shift operator trace magnitude: below `5e-28`
- decomposed action is trace-preserving and Hermiticity-preserving up to roundoff

The skew-correlation norm is small in this diagnostic point:

- appearance Lamb-shift operator norm sum: `1.575254344945648e-11`
- disappearance Lamb-shift operator norm sum: `2.1501056606820485e-11`

This smallness is an observed diagnostic fact, not a closure assumption.

## Closure Separation

Core math closure:

- Advanced, not complete.
- The memory coefficient now has an explicit dissipative plus Lamb-shift split.
- The split is route-free and uses only the Q-sector impulse coefficient and
  route-free operator family.

Operational observable closure:

- Not complete.
- The active density runner does not yet evolve the Lamb-shift memory channel.
- The augmented memory branch still needs a non-autonomous route-free propagator
  carrying both dissipative auxiliary state and Hamiltonian memory state.

Benchmark result:

- None.
- No benchmark is used or interpreted.

## Remaining Open Circles

1. Integrate the dissipative plus Lamb-shift split into the augmented-state
   route-free propagation branch.
2. Generalize from frozen local coefficients to non-autonomous coefficients
   along `L`.
3. Pass explicit `h_sm`, source-target channel data, `x`, and `dx_dL` through
   the active route-free runtime boundary.
4. Only then run benchmark as validation or falsification.

## Verdict

Current label: route-free memory coefficient decomposition candidate.

Full physics closure: no.

Targeted open circle: anti-Hermitian Q-sector memory coefficient.

What was actually done: added the dissipative/Lamb-shift decomposition and a
probe showing trace/Hermiticity preservation of the decomposed action.

Legacy/heuristic residue: no route tables, synthetic suppressors, reference
energy windows, or benchmark-shaped constants are used in the new object.

Does this directly serve closure: yes, because it prevents the skew memory
coefficient from being silently discarded by the dissipative compatibility hook.

Benchmark relevance: none.
