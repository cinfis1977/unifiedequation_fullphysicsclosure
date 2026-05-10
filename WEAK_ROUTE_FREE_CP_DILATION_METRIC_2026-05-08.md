# Weak Route-Free CP Dilation Metric - 2026-05-08

## Current Label

Route-free CP-dilation metric candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is positivity preservation for the route-free
Q-sector memory.

The previous obstruction audit isolated the failure to the memory-of-action
equation:

```text
Z_ij' = A_Q Z_ij + B_j D_ij(rho)
rho' = -i[H,rho] + C_i Z_ij
```

Even when the fixed-basis Kossakowski coefficients are PSD, this
memory-of-action form is not automatically a completely positive reduced
dynamics.

## Structural Step

File added:

- `weak_route_free_cp_dilation_v1.py`

For the stable Q-sector state-space generator `A_Q`, solve the Lyapunov equation:

```text
A_Q^dagger P + P A_Q = -I
```

with `P > 0`.

Use the similarity transform:

```text
z_tilde = P^{1/2} z
```

Then:

```text
A_tilde = P^{1/2} A_Q P^{-1/2}
B_tilde = P^{1/2} B
C_tilde = C P^{-1/2}
```

The memory kernel is unchanged:

```text
C exp(A_Q t) B = C_tilde exp(A_tilde t) B_tilde
```

But the transformed generator is contractive:

```text
A_tilde + A_tilde^dagger = -D
D >= 0
```

This gives a finite-dimensional auxiliary amplitude GKSL structure:

```text
H_aux = (i/2)(A_tilde - A_tilde^dagger)
D = sum_r c_r c_r^dagger
```

with collapse operators from the eigensystem of `D`.

## Probe

Probe file:

- `tmp_route_free_cp_dilation_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_cp_dilation_probe.json`

Recorded facts:

- Lyapunov metric shape: `10 x 10`
- metric Hermiticity error: `0.0`
- metric minimum eigenvalue: `100.49998749999932`
- Lyapunov residual norm: `5.2106035811287646e-14`
- transformed generator spectral abscissa: `-0.0023104416931948313`
- Hermitian part max eigenvalue: `-4.2507835785090365e-05`
- damping minimum eigenvalue: `4.2507835785090365e-05`
- auxiliary Hamiltonian Hermiticity error: `0.0`
- collapse count: `10`
- collapse reconstructed damping error: `2.2527273200718358e-17`
- max edge-bin kernel difference over lags 0..8: `8.286184794977738e-19`

The probe was identical for appearance and disappearance because the Q-sector
state-space generator is channel-independent for the same local runtime point.

## Interpretation

This is a real structural advance:

- It does not change the Q-sector kernel.
- It does not add damping by hand.
- It derives the metric from the Q-sector generator itself.
- It exposes a contractive auxiliary representation with a GKSL-compatible
  damping matrix.

However, it is not yet full closure.

The remaining theorem step is to couple this auxiliary CP amplitude dilation to
the flavor density in a way whose reduced dynamics reproduces the route-free
Q-sector memory and preserves positivity. The metric alone proves the Q-sector
amplitude realization can be made contractive; it does not yet prove the full
system reduced map is CP.

## Closure Separation

Core math closure:

- Advanced, not complete.
- A CP-compatible auxiliary metric boundary now exists for the Q-sector memory.
- The reduced system-auxiliary CP dilation theorem remains open.

Operational observable closure:

- Not complete.
- No active propagation runner uses this dilation yet.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Build the enlarged system-plus-auxiliary density dynamics using
   `H_aux`, damping collapse operators, and route-free system-auxiliary coupling.
2. Prove that tracing the auxiliary sector reproduces the intended route-free
   Q-sector memory kernel, or label the result as a CP approximation.
3. Only after the CP reduced dynamics is structural, integrate it into a
   route-free runtime branch.
4. Only after runtime integration, run benchmark as validation or falsification.

## Verdict

Current label: route-free CP-dilation metric candidate.

Full physics closure: no.

Targeted open circle: positivity preservation via CP auxiliary dilation.

What was actually done: solved a Lyapunov metric, transformed the Q-sector
history generator to a contractive realization, extracted auxiliary Hamiltonian
and collapse operators, and verified kernel invariance.

Legacy/heuristic residue: no benchmark constants, synthetic suppressors,
density clipping, or route topology tables were introduced.

Does this directly serve closure: yes, because it moves the positivity problem
from ad hoc density repair toward an enlarged CP dilation structure.

Benchmark relevance: none.
