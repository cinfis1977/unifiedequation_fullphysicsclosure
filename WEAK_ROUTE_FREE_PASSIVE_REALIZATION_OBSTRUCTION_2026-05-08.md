# Weak Route-Free Passive Realization Obstruction - 2026-05-08

## Current Label

Route-free passive-realization obstruction isolated.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the route-free Q-sector response kernel can
be promoted directly into an exact CP Hamiltonian dilation.

The CP metric step showed that the Q-sector state-space generator can be made
contractive without changing the response kernel:

```text
C exp(A t) B = C_tilde exp(A_tilde t) B_tilde
```

But contractive auxiliary dynamics is not enough. For a direct passive
Hamiltonian CP dilation, the input and output ports must be compatible. In the
simplest passive realization form, the output map must match the adjoint of the
input map, up to an allowed passive mixing:

```text
C_tilde ~= B_tilde^dagger
```

## Diagnostic

Probe file:

- `tmp_route_free_passive_realization_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_passive_realization_probe.json`

The probe computes, in the contractive Q-sector coordinates:

```text
B_modes = B_tilde V
C_modes = V^dagger C_tilde
```

and tests:

```text
C_modes ?= B_modes^dagger
```

It also checks whether the response-kernel block Toeplitz matrix is positive.

## Recorded Facts

Appearance:

```text
input norm = 0.565123670680154
output norm = 0.00038114970870833557
relative passive mismatch = 1482.681965386169
best left-mixing residual = 1.0
block-Toeplitz lag9 min eig = -1.193258338969608e-05
lag0 min eig = 1.0606551502986964e-07
```

Disappearance:

```text
input norm = 0.6292425993118113
output norm = 0.0004278422589723251
relative passive mismatch = 1470.7353740022804
best left-mixing residual = 1.0
block-Toeplitz lag9 min eig = -1.2157595871053114e-05
lag0 min eig = 1.3902007571926815e-10
```

## Interpretation

The current route-free Q-sector response kernel is not a passive CP correlation
kernel.

The issue is not local lag-0 PSD: lag-0 can be PSD. The issue appears at the
multi-time/block-Toeplitz level. That means the response kernel cannot simply be
inserted as a CP memory correlation kernel.

This explains the previous positivity obstruction:

- fixed-basis Kossakowski bins were PSD locally
- trace and Hermiticity were preserved
- but the memory-of-action equation still left the positive cone

The current response kernel is a susceptibility/retarded response object, not a
complete positive noise-correlation object.

## Rejected Non-Solutions

The following would be non-closure:

- rescale input/output ports to force `C ~= B^dagger`
- add passive damping floors
- discard negative Toeplitz directions
- clip density eigenvalues
- tune route-free memory strength
- use benchmark behavior to choose a port metric

These are rejected.

## Closure Separation

Core math closure:

- Not complete.
- The direct response-kernel-to-CP-dissipator path is obstructed.
- A CP correlation kernel must be derived separately from the Q-sector
  covariance/noise object, or the response kernel must be used only in the
  Hamiltonian/susceptibility channel.

Operational observable closure:

- Not complete.
- No active runtime path is updated.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Derive the Q-sector CP correlation kernel from the contractive auxiliary
   representation rather than using the retarded response kernel as a
   dissipator.
2. Separate response/susceptibility effects from noise/decoherence effects.
3. Build the route-free runtime from the CP correlation kernel plus Hamiltonian
   response channel.
4. Only after that, use benchmark as validation or falsification.

## Verdict

Current label: route-free passive-realization obstruction isolated.

Full physics closure: no.

Targeted open circle: exact CP dilation of the Q-sector response kernel.

What was actually done: tested passive input-output compatibility and
multi-time positive definiteness of the response kernel.

Legacy/heuristic residue: no benchmark constants, density clipping, synthetic
suppressors, or route topology tables were introduced.

Does this directly serve closure: yes, because it prevents a retarded response
kernel from being misused as a CP dissipative memory kernel.

Benchmark relevance: none.
