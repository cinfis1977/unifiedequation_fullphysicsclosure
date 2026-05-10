# Weak Route-Free Q-Sector Exact-History Derivation - 2026-05-07

## Current Label

Route-free Q-sector finite-dimensional exact-history candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is the missing theorem-level nonlocal memory object for
the route-free weak bridge.

The previous runtime hook returned an instantaneous CP family with zero lag
weights. That was only a shape diagnostic. It did not eliminate the Q-sector and
therefore could not be called exact-history closure.

## Structural Construction

The route-free kernel defines the Q-sector matrices directly:

```text
M_Q
K_QQ
Gamma_Q
B_Q
K_EQ
```

The eliminated Q-sector obeys the second-order linear equation:

```text
M_Q y'' + (Gamma_Q + B_Q) y' + K_QQ y = K_EQ^dagger e
```

Introduce the first-order state:

```text
z = (y, y')
```

Then:

```text
d z / dL = A_Q z + B_QE e
```

with:

```text
A_Q =
[ 0                         I                 ]
[ -M_Q^{-1} K_QQ           -M_Q^{-1}(Gamma_Q+B_Q) ]

B_QE =
[ 0                         ]
[ M_Q^{-1} K_EQ^dagger      ]

C_EQ =
[ K_EQ                      0                 ]
```

The exact finite-dimensional impulse response on directed edge space is:

```text
G_EQ(t) = C_EQ exp(A_Q t) B_QE
```

The raw-history bin sent to the current runtime compatibility layer is:

```text
W_n = HermitianPart( V^dagger [ integral_{n dL}^{(n+1)dL} G_EQ(t) dt ] V )
```

where `V` is the edge lift of the current channel Lindblad operator family.

The anti-Hermitian part is not used as a dissipator coefficient. It belongs to
Hamiltonian renormalization, not to the Kossakowski block consumed by the current
raw-operator history runtime.

## Damping Metric Change

The old route-free diagnostic kernel used a rank-one velocity metric:

```text
Gamma_Q ~ u_eta u_eta^T
```

That is not sufficient for exact-history closure because it leaves most Q-sector
modes undamped.

The active route-free kernel now uses the full feature-pullback Rayleigh metric:

```text
Gamma_Q = mu_w ( I + J_eta^T J_eta )
```

This is not a benchmark suppressor. It is a feature-space kinetic/dissipative
metric derived from the same route-free substrate feature map that defines
`K_QQ`.

The path direction still enters the skew transport form:

```text
B_Q = (mu_w/2) ( eta u_eta^T - u_eta eta^T )
```

## Code Added

Files:

- `weak_route_free_exact_history_kernel_v1.py`
- `tmp_route_free_exact_history_kernel_probe.py`

Runtime hook added:

- `route_free_q_sector_raw_operator_exact_history`

This hook returns the old runtime-compatible shape:

```text
gamma_inst: (n_mode, n_mode)
weights:    (n_lag, n_mode, n_mode)
ops:        tuple[3x3 operator]
```

The instantaneous matrix is zero because the Q-sector is represented by an
explicit finite-dimensional impulse response.

## Probe Result

Output:

- `out/weak_batch17_eval_20260401/route_free_exact_history_kernel_probe.json`

Important recorded facts:

- Q-sector state-space generator shape: `10 x 10`
- appearance raw-history shape: `weights = 9 x 2 x 2`
- disappearance raw-history shape: `weights = 9 x 4 x 4`
- lag-bin Hermiticity error: `0.0`
- gamma instantaneous norm: `0.0`
- Q-sector spectral abscissa after full Rayleigh metric: `-0.0023104416931951145`

This means the Q-sector is now stable in the diagnostic point.

However, the long-tail diagnostic also shows:

- appearance 257-lag peak at lag `88`
- disappearance 257-lag peak at lag `88`
- 257-lag tail remains large
- requested budget with `max_lags=256` saturates at `256`

Therefore the old truncating raw-history runtime is not theorem-level closure
for this object. The memory is finite-dimensional and stable, but too long to
be represented honestly by a fixed short lag window.

## Closure Separation

Core math closure:

- Partially advanced.
- The Q-sector exact-history object now has a route-free finite-dimensional
  state-space form.
- The feature-space Rayleigh metric removes the rank-one damping ansatz.
- The exact augmented-state propagation theorem is not yet implemented.

Operational observable closure:

- Not complete.
- The current raw-history compatibility hook is diagnostic-only because it
  truncates a long memory kernel.
- A closure-faithful runtime should evolve the auxiliary Q-sector state instead
  of forcing the kernel through a fixed lag table.

Benchmark result:

- None.
- No benchmark interpretation is made.

## Remaining Open Circles

1. Replace fixed-window raw-history truncation with route-free augmented-state
   propagation of the Q-sector variables.
2. Carry the Hamiltonian renormalization contribution from the anti-Hermitian
   part of the impulse response.
3. Patch a separate route-free runtime branch that passes explicit `h_sm`,
   source-target channel data, `x`, and `dx_dL`.
4. Only then use benchmark as validation or falsification.

## Verdict

Current label: route-free Q-sector finite-dimensional exact-history candidate.

Full physics closure: no.

Targeted open circle: nonlocal route-free weak memory.

What was actually done: derived and coded a Q-sector state-space impulse kernel,
then showed that fixed lag-table truncation is not closure-preserving for the
diagnostic point.

Legacy/heuristic residue: the compatibility lag table is diagnostic-only. The
old rank-one damping ansatz has been removed from the route-free kernel.

Does this directly serve closure: yes, because it moves memory from synthetic
lag weights toward the finite-dimensional Q-sector equation itself.

Benchmark relevance: none.
