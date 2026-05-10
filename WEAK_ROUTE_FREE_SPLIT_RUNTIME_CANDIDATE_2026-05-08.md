# Weak Route-Free Split Runtime Candidate - 2026-05-08

## Current Label

Route-free split-runtime candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is the active runtime misuse of the Q-sector retarded
response as a dissipative memory object.

The previous non-autonomous route-free propagator evolved a memory-of-action
tail built from the retarded response. That path preserved trace and
Hermiticity, but it produced a positivity obstruction. The response/noise split
showed why: the response block-Toeplitz matrix is not positive, so it cannot be
the CP decoherence kernel.

## Structural Change

Files added:

- `weak_route_free_split_runtime_v1.py`
- `tmp_route_free_split_runtime_probe.py`
- `tmp_route_free_split_runtime_grid_probe.py`

The new runtime separates the two Q-sector roles:

```text
response kernel   -> Hamiltonian / susceptibility channel only
force-noise kernel -> CP decoherence channel only
```

For each local runtime step, the split object computes:

```text
R_0 = C_V integral_0^dL exp(A t) dt B_V
N_0 = C_V integral_0^dL exp(A t) dt C_V^dagger
```

where `R_0` is the retarded response coefficient. The force-noise coefficient is
now computed with the physical Q-energy covariance:

```text
S_Q = diag(K_QQ^-1, M_Q^-1)
```

so the active force-noise bin is:

```text
N_0 = C_V integral_0^dL exp(A t) S_Q dt C_V^dagger
```

The active density RHS is:

```text
d rho / dL =
  -i [H_SM + H_geo + H_response, rho]
  + D_{N_0}[rho]
```

with:

```text
H_response = LambShift(skew(R_0))
```

and:

```text
D_{N_0}
```

the Kossakowski action built from the force-noise coefficient, not from the
retarded response coefficient.

## Probe

Output:

- `out/weak_batch17_eval_20260401/route_free_split_runtime_probe.json`
- `out/weak_batch17_eval_20260401/route_free_split_runtime_grid_probe.json`

### Appearance

```text
max trace error = 2.220446049250313e-16
max Hermiticity error = 0.0
min density eig = 0.0
max H_geo norm = 1.8792383598694203e-08
max response-Hamiltonian norm = 1.2481005042749769e-15
max force-noise coefficient norm = 0.00032400256361410384
min response block eig = -3.12359865778604e-06
min force-noise block eig = 1.6475746622835746e-09
min force-noise lag0 eig = 8.18649158001719e-05
```

### Disappearance

```text
max trace error = 2.220446049250313e-16
max Hermiticity error = 0.0
min density eig = 0.0
max H_geo norm = 5.440390028560774e-07
max response-Hamiltonian norm = 1.835383636201827e-15
max force-noise coefficient norm = 0.00035131861562531487
min response block eig = -3.1921314919005247e-06
min force-noise block eig = 2.2405030373211498e-12
min force-noise lag0 eig = 1.1742041553268445e-07
```

## Interpretation

The active path no longer uses the non-positive response block as a dissipator.
The probe confirms:

- the response block remains non-positive and is therefore correctly excluded
  from the CP channel
- the force-noise block is positive in the diagnostic point
- trace and Hermiticity are preserved
- appearance has a small residual negative eigenvalue at the numerical level,
  so CP closure is still not proven

The runtime probe now has zero observed negative density eigenvalue for both
diagnostic channels. This is not yet a theorem-level CP proof.

## Grid-Refinement Diagnostic

The split-runtime grid diagnostic was run only to check whether the active
physical-covariance runtime shows density positivity loss under refinement. It
is not an active solution path and introduces no runtime suppressor.

Appearance:

```text
dL = 0.125000, min density eig = 0.0
dL = 0.062500, min density eig = 0.0
dL = 0.031250, min density eig = 0.0
dL = 0.015625, min density eig = 0.0
```

Disappearance:

```text
dL = 0.125000, min density eig = 0.0
dL = 0.062500, min density eig = 0.0
dL = 0.031250, min density eig = 0.0
dL = 0.015625, min density eig = 0.0
```

With the physical Q-energy covariance active in the force-noise channel, the
diagnostic grid shows no observed density negativity. This is evidence, not a
proof of complete positivity.

## Closure Separation

Core math closure:

- Advanced, not complete.
- The response/noise role split is now reflected in an active route-free runtime
  candidate.
- The force-noise channel now uses the model-derived Q-energy covariance rather
  than the coordinate covariance `S = I`.
- The local frozen-kernel FDT port identity connecting response and physical
  Q-energy correlation is verified in
  `WEAK_ROUTE_FREE_FDT_PORT_IDENTITY_2026-05-08.md`.
- The non-autonomous correction form is documented in
  `WEAK_ROUTE_FREE_NONAUTONOMOUS_FDT_EXTENSION_2026-05-08.md`; its correction
  norm is larger than the response norm in the diagnostic path, so it cannot be
  ignored in a theorem-level exact-history runtime.
- The runtime no longer promotes the retarded response into a CP dissipator.

Operational observable closure:

- Not complete.
- This is still a diagnostic route-free runtime, not the production weak
  benchmark bridge.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Decide whether the non-autonomous correction terms can be incorporated into
   the split runtime without breaking CP, or whether they force an enlarged
   auxiliary CP dynamics.
2. Replace the local `N_0` CP action with a full CP non-Markovian enlarged-state
   construction if the weak exact-history theorem requires memory beyond the
   local bin.
3. Prove complete positivity of the split runtime, or replace the local-bin CP
   action with an enlarged auxiliary CP dynamics.
4. Derive the fluctuation-dissipation relation between response and force-noise,
   or explicitly state that they are independent theorem-candidate objects.
5. Only after the theorem-level runtime is complete, use benchmarks as
   validation or falsification.

## Verdict

Current label: route-free split-runtime candidate.

Full physics closure: no.

Targeted open circle: active runtime separation of retarded response from CP
noise/decoherence.

What was actually done: added a runtime candidate that sends the response
skew/Lamb-shift part to the Hamiltonian channel and sends physical-Q-covariance
force-noise to the CP dissipator channel.

Legacy/heuristic residue: no benchmark constants, scalar gates, route tables,
clipping, or synthetic suppressors were introduced. The diagnostic lag count is
used only to report block-Toeplitz positivity and is not an active tuning
parameter.

Does this directly serve closure: yes, because it removes response-as-dissipator
from the active route-free path and enforces the response/noise role separation.

Benchmark relevance: none.
