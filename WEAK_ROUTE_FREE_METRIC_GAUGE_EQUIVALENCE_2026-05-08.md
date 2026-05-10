# Weak Route-Free Metric-Gauge Equivalence - 2026-05-08

## Current Label

Route-free contractive metric-gauge equivalence candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the contractive auxiliary coordinates
represent the original non-autonomous Q-sector path without an additional
connection.

For a frozen local kernel, the Lyapunov metric transform:

```text
w = P^{1/2} z
```

preserves the Q response/correlation kernel. But along a substrate path:

```text
P = P(L)
```

so the transformed generator is not just:

```text
P^{1/2} A_Q P^{-1/2}
```

It must include the metric-basis connection:

```text
G_P(L) = d(P^{1/2})/dL P^{-1/2}
```

and therefore:

```text
A_tilde,path(L) =
  P^{1/2} A_Q P^{-1/2} + G_P(L)
```

## Structural Candidate

Files added:

- `weak_route_free_metric_gauge_equivalence_v1.py`
- `tmp_route_free_metric_gauge_equivalence_probe.py`

The probe compares three path correlations:

1. Original Q-sector path:

```text
C(L_f) U_A(L_f,s) S_Q(s) C(s)^dagger
```

2. Bare contractive path:

```text
C_tilde(L_f) U_{A_tilde}(L_f,s) S_tilde(s) C_tilde(s)^dagger
```

3. Metric-gauge contractive path:

```text
C_tilde(L_f) U_{A_tilde+G_P}(L_f,s) S_tilde(s) C_tilde(s)^dagger
```

## Probe

Output:

- `out/weak_batch17_eval_20260401/route_free_metric_gauge_equivalence_probe.json`

### Appearance

At finest diagnostic grid:

```text
dL = 0.015625
bare contractive relative residual = 0.00010926575370339946
full metric-gauge relative residual = 2.6542384218051717e-09
metric gauge norm min = 0.0004611451162841098
metric gauge norm max = 0.0004683027424469927
metric gauge / generator max = 0.0021120778978672913
```

### Disappearance

At finest diagnostic grid:

```text
dL = 0.015625
bare contractive relative residual = 0.00010127980542634293
full metric-gauge relative residual = 2.4636819568932014e-09
metric gauge norm min = 0.0004611451162841098
metric gauge norm max = 0.0004683027424469927
metric gauge / generator max = 0.0021120778978672913
```

Grid behavior:

```text
bare residual stays near 1e-4
metric-gauge residual decreases to near 1e-9
```

## Interpretation

The contractive auxiliary path requires the metric-gauge connection. Without
`G_P`, the path-level contractive coordinate correlation is not equivalent to the
original Q-sector correlation.

This is not an optional improvement and not a benchmark-tuned correction. It is
the standard connection term induced by using a moving coordinate frame:

```text
w(L) = P(L)^{1/2} z(L)
```

The metric-gauge is distinct from the covariance trace-gauge:

- metric-gauge: moving Lyapunov coordinate frame
- trace-gauge: normalized finite auxiliary covariance intensity

Both are required for a finite normalized auxiliary path theorem.

However, the metric-gauge corrected generator is not directly passive/GKSL in
the same contractive-coordinate inner product. This obstruction is documented in:

- `WEAK_ROUTE_FREE_GAUGED_AUXILIARY_GKSL_OBSTRUCTION_2026-05-08.md`

The current successor direction is the physical Q energy frame, not the frozen
contractive Lyapunov frame. The energy-frame result is documented in:

- `WEAK_ROUTE_FREE_DIFFERENTIAL_PASSIVITY_2026-05-08.md`
- `WEAK_ROUTE_FREE_ENERGY_FRAME_CP_DILATION_2026-05-08.md`

## Closure Separation

Core math closure:

- Advanced, not complete.
- The moving-coordinate metric-gauge connection is now identified and tested.

Operational observable closure:

- Not complete.
- No production weak bridge was changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Build a path-level enlarged CP runtime in the physical energy frame that
   includes the energy connection and the covariance trace-gauge:

```text
A_E,path(L) = E_Q(L)^{1/2} A_Q(L) E_Q(L)^{-1/2}
            + d(E_Q(L)^{1/2})/dL E_Q(L)^{-1/2}
A_tr(L) = -1/2 d/dL log Tr(S_tilde(L))
```

2. Prove that the resulting auxiliary trace-out reproduces the non-autonomous
   response/noise/correction identity.
3. Treat the contractive Lyapunov metric-gauge path as a rejected frozen-frame
   route, not as the active CP dilation target.
4. Only after theorem-level runtime closure, integrate into production weak
   bridge and benchmark as validation or falsification.

## Verdict

Current label: route-free contractive metric-gauge equivalence candidate.

Full physics closure: no.

Targeted open circle: moving Lyapunov coordinate-frame correction for
non-autonomous contractive auxiliary paths.

What was actually done: derived and tested the metric-gauge connection
`G_P = d(P^{1/2})/dL P^{-1/2}`, showing it restores equivalence between original
and contractive non-autonomous Q correlations to near numerical accuracy.

Legacy/heuristic residue: no benchmark constants, scalar gates, clipping,
synthetic suppressors, route tables, or fitted scales were introduced.

Does this directly serve closure: yes, because it prevents a frozen-coordinate
contractive auxiliary from being incorrectly promoted to a non-autonomous
theorem.

Benchmark relevance: none.
