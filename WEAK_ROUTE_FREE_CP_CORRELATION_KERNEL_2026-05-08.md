# Weak Route-Free CP Correlation Kernel - 2026-05-08

## Current Label

Route-free CP correlation-kernel candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is replacing the invalid use of the retarded Q-sector
response kernel as a dissipative memory kernel.

The passive-realization obstruction showed:

```text
C exp(A t) B
```

is not directly a passive CP noise correlation. Therefore a CP correlation
kernel must be derived from the contractive auxiliary representation instead of
reusing the response kernel as a dissipator.

## Structural Candidate

Files added:

- `weak_route_free_cp_correlation_kernel_v1.py`
- `tmp_route_free_cp_correlation_kernel_probe.py`

In the contractive coordinates:

```text
A + A^dagger = -D
D >= 0
```

with canonical stationary covariance:

```text
S = I
```

because:

```text
A S + S A^dagger + D = 0
```

For a selected coupling port `G`, the CP correlation candidate is:

```text
K_CP(t) = G^dagger exp(A t) G
```

and the binned kernel is:

```text
K_CP,n = integral_{n dL}^{(n+1)dL} G^dagger exp(A t) G dt
```

This is a CP noise-correlation candidate. It is not the retarded response kernel
and is not claimed equivalent to it.

## Probe

Output:

- `out/weak_batch17_eval_20260401/route_free_cp_correlation_kernel_probe.json`

Two diagnostic port choices were tested:

1. input-port coupling: `G = B_tilde V`
2. output-port coupling: `G = (V^dagger C_tilde)^dagger`

### Appearance

Input-port correlation:

```text
lag0 min eig = 0.01706251477660079
block-Toeplitz lag9 min eig = 1.4289661849189725e-06
```

Output-port correlation:

```text
lag0 min eig = 8.440715462014268e-09
block-Toeplitz lag9 min eig = 6.092662542869399e-12
```

Scale mismatch:

```text
lag0 input/output norm ratio = 2235074.9926172844
```

### Disappearance

Input-port correlation:

```text
lag0 min eig = 2.4875364879350148e-05
block-Toeplitz lag9 min eig = 1.9720219089495125e-09
```

Output-port correlation:

```text
lag0 min eig = 1.0477195657409153e-11
block-Toeplitz lag9 min eig = 7.155139528470925e-15
```

Scale mismatch:

```text
lag0 input/output norm ratio = 2201366.0893390956
```

## Interpretation

The CP correlation construction passes the finite block-Toeplitz positivity
probe for both port choices in the diagnostic point.

However, the input and output port correlations differ by more than six orders
of magnitude. This confirms that the retarded response and CP noise correlation
are distinct objects in the current route-free construction.

Therefore:

- response kernel belongs to susceptibility/Hamiltonian-response analysis
- CP correlation kernel belongs to decoherence/noise analysis
- they must not be conflated

## Closure Separation

Core math closure:

- Advanced, not complete.
- A positive-definite CP correlation-kernel candidate now exists.
- Its exact relation to the microscopic Q-sector fluctuation state must still be
  derived.
- The correct physical port choice is still open.

Operational observable closure:

- Not complete.
- No runtime branch consumes this CP correlation kernel yet.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Derive the physical Q-sector fluctuation covariance and determine the correct
   coupling port `G`.
2. Separate the route-free Hamiltonian response channel from the route-free CP
   noise/decoherence channel.
3. Build a non-autonomous route-free runtime from these two separated objects.
4. Only then use benchmark as validation or falsification.

## Verdict

Current label: route-free CP correlation-kernel candidate.

Full physics closure: no.

Targeted open circle: CP noise kernel replacing invalid response-as-dissipator
usage.

What was actually done: added a stationary CP auxiliary correlation kernel and
verified finite block-Toeplitz positivity for diagnostic input/output port
choices.

Legacy/heuristic residue: no benchmark constants, clipping, suppressors, or
route topology tables were introduced. Port choice remains an open theorem
question, not a tuned parameter.

Does this directly serve closure: yes, because it separates response from CP
noise correlation and avoids the positivity failure of memory-of-action.

Benchmark relevance: none.
