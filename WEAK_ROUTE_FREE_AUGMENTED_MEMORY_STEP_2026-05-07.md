# Weak Route-Free Augmented Memory Step - 2026-05-07

## Current Label

Route-free augmented Q-sector memory candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is the fixed-window truncation of the route-free
Q-sector exact-history kernel.

The previous step derived the Q-sector impulse response:

```text
G_EQ(t) = C_EQ exp(A_Q t) B_QE
```

The diagnostic lag-table projection showed that the memory tail is long. A
fixed `max_lags=256` table saturated in the probe and therefore cannot be a
closure-preserving runtime representation.

## Structural Change

File added:

- `weak_route_free_augmented_memory_v1.py`

Instead of representing the Q-sector history by a finite lag table, this module
keeps the auxiliary Q-sector convolution state.

For each raw operator pair `(i,j)`:

```text
Z_ij'(L) = A_Q Z_ij(L) + B_j D_ij(rho(L))
```

where:

```text
B_j = B_QE v_j
D_ij(rho) = LindbladCross(rho, L_i, L_j)
```

The memory tail is reconstructed as:

```text
Tail(rho,Z) = sum_{i,j} C_i Z_ij
```

where:

```text
C_i = v_i^dagger C_EQ
```

This is the finite-dimensional augmented-state form of the same Q-sector
history kernel. It is not a benchmark suppressor and it does not use route
tables, synthetic windows, reference energies, or fitted lag times.

## Runtime Hook

`weak_route_free_runtime_hooks_v1.py` now exposes:

- `route_free_zero_augmented_memory`

This returns the zero auxiliary memory state for a route-free runtime point.

The existing instantaneous hook remains diagnostic-only.

## Probe

Probe file:

- `tmp_route_free_augmented_memory_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_augmented_memory_probe.json`

The probe compares two objects for constant input over eight steps:

1. The augmented Q-sector ODE state advanced exactly.
2. The direct sum of Q-sector impulse-response bin integrals.

Recorded agreement:

- appearance relative error: `1.0545647625499741e-13`
- disappearance relative error: `1.0660959318292977e-13`

Recorded shapes:

- appearance auxiliary state: `(2, 2, 10, 3, 3)`
- disappearance auxiliary state: `(4, 4, 10, 3, 3)`

The RK4 smoke step preserves trace to roundoff in the diagnostic point:

- appearance trace: `1.0 + 7.574579303059738e-25 i`
- disappearance trace: `0.9999999999999999 + 2.369527681333645e-24 i`

## Closure Separation

Core math closure:

- Advanced, not complete.
- The fixed lag-window representation is no longer needed at the theorem-object
  level for the Q-sector memory.
- The Q-sector memory has a finite-dimensional augmented-state representation.

Operational observable closure:

- Not complete.
- The active propagation runner has not yet been replaced by the route-free
  augmented-state runtime.
- Current probe is a standalone diagnostic, not an observable benchmark branch.

Benchmark result:

- None.
- No benchmark is used or interpreted.

## Remaining Open Circles

1. Carry the anti-Hermitian part of the Q-sector memory into a theorem-faithful
   Hamiltonian/Lamb-shift memory channel instead of ignoring or manually
   symmetrizing it.
2. Promote the augmented Q-sector state into a separate route-free propagation
   branch that passes explicit `h_sm`, source-target channel data, `x`, and
   `dx_dL`.
3. Generalize the augmented propagation step from frozen local coefficients to
   non-autonomous coefficients along `L`.
4. Only after this, run benchmark as validation or falsification.

## Verdict

Current label: route-free augmented Q-sector memory candidate.

Full physics closure: no.

Targeted open circle: fixed-window Q-sector memory truncation.

What was actually done: added the augmented-memory ODE state and proved by probe
that it reproduces the Q-sector impulse-bin history for constant input.

Legacy/heuristic residue: no route tables or benchmark-shaped suppressors in the
new augmented-memory object. The standalone probe is diagnostic-only.

Does this directly serve closure: yes, because it replaces a truncating lag-table
representation with the finite-dimensional Q-sector memory state.

Benchmark relevance: none.
