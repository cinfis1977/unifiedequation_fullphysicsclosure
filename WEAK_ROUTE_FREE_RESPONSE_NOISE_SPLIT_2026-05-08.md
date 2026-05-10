# Weak Route-Free Response/Noise Split - 2026-05-08

## Current Label

Route-free response/noise separation candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is separating the Q-sector retarded response from the
Q-sector CP noise/decoherence kernel.

The passive-realization probe showed that the retarded response object:

```text
C exp(A t) B
```

is not a positive block-correlation kernel. Therefore it must not be used as the
dissipative CP memory object. The response belongs to susceptibility and
Hamiltonian-response analysis. The CP noise kernel must be built from a separate
positive correlation object.

## Structural Candidate

Files added:

- `weak_route_free_response_noise_split_v1.py`
- `tmp_route_free_response_noise_split_probe.py`

The route-free contractive Q-history system provides:

```text
A_tilde + A_tilde^dagger <= 0
```

For a selected edge operator bundle `V`, the split uses two different ports.

Input port:

```text
B_V = B_tilde V
```

Force-output port:

```text
C_V = V^dagger C_tilde
```

The retarded response bin is:

```text
R_n = C_V integral_{n dL}^{(n+1)dL} exp(A_tilde t) dt B_V
```

The force-noise CP candidate bin is:

```text
N_n = C_V integral_{n dL}^{(n+1)dL} exp(A_tilde t) dt C_V^dagger
```

This is a structural split, not a scalar gate. The two objects are deliberately
not identified.

## Probe

Output:

- `out/weak_batch17_eval_20260401/route_free_response_noise_split_probe.json`

### Appearance

Response:

```text
lag0 norm = 3.777103853083857e-07
lag8 norm = 6.3675281509655975e-06
block-Toeplitz min eig = -1.1932583389696083e-05
```

Force-noise:

```text
lag0 norm = 2.9105038293292335e-08
lag8 norm = 2.8510826725766622e-08
block-Toeplitz min eig = 6.092662542869399e-12
```

Norm split:

```text
response/noise history norm ratio = 135.02806378690136
```

### Disappearance

Response:

```text
lag0 norm = 4.0951776893637145e-07
lag8 norm = 6.903447090774836e-06
block-Toeplitz min eig = -1.2157595871053121e-05
```

Force-noise:

```text
lag0 norm = 3.171995055377829e-08
lag8 norm = 3.1068982233246364e-08
block-Toeplitz min eig = 7.155139528470925e-15
```

Norm split:

```text
response/noise history norm ratio = 134.33215973864841
```

## Interpretation

The probe confirms that the response history and force-noise history are
different objects:

- the response block-Toeplitz matrix is not positive
- the force-noise block-Toeplitz matrix is positive in the diagnostic point
- the response history norm is about 134-135 times larger than the force-noise
  history norm

Therefore the earlier positivity obstruction should not be repaired by clipping
or damping the response kernel. The response kernel should be kept as a
susceptibility object, while the force-noise kernel should be used as the
candidate CP decoherence object.

## Closure Separation

Core math closure:

- Advanced, not complete.
- The route-free branch now contains separate response and force-noise
  histories.
- The response-as-dissipator error is explicitly isolated.

Operational observable closure:

- Not complete.
- The non-autonomous runtime does not yet consume the split as:

```text
Hamiltonian/susceptibility <- response
CP decoherence/noise      <- force-noise
```

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Derive the physical Q-sector fluctuation covariance instead of relying on the
   canonical stationary identity covariance if that covariance is not justified
   by the weak substrate.
2. Prove the response/noise relation, or explicitly label the force-noise object
   as a CP correlation approximation rather than a full fluctuation-dissipation
   theorem.
3. Build the route-free runtime that uses the retarded response only for
   Hamiltonian/susceptibility and uses the force-noise kernel only for CP
   decoherence.
4. Recheck complete positivity on the enlarged runtime, not by density clipping.
5. Only after those theorem-level pieces are in place, run benchmarks as
   validation or falsification.

## Verdict

Current label: route-free response/noise separation candidate.

Full physics closure: no.

Targeted open circle: distinguish susceptibility response from CP
noise/decoherence.

What was actually done: added a split construction and diagnostic probe showing
that the response kernel is not a CP correlation kernel, while the force-noise
candidate is block-Toeplitz positive in the diagnostic point.

Legacy/heuristic residue: no benchmark constants, scalar suppressors, route
tables, clipping, or benchmark-shaped gates were introduced.

Does this directly serve closure: yes, because it prevents a non-positive
retarded response object from being reused as the decoherence kernel.

Benchmark relevance: none.
