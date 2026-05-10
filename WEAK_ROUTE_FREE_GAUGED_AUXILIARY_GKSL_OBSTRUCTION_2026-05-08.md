# Weak Route-Free Gauged Auxiliary GKSL Obstruction - 2026-05-08

## Current Label

Route-free metric-gauged auxiliary GKSL obstruction.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the metric-gauge corrected contractive
auxiliary generator remains directly GKSL/passive.

The metric-gauge equivalence step showed that path equivalence to the original
Q-sector requires:

```text
A_path = A_tilde + G_P
G_P = d(P^{1/2})/dL P^{-1/2}
```

The question here is whether `A_path` still satisfies:

```text
A_path + A_path^dagger <= 0
```

so that it can be directly represented by a passive auxiliary Hamiltonian plus
collapse operators.

## Diagnostic

Files added:

- `weak_route_free_gauged_auxiliary_gksl_v1.py`
- `tmp_route_free_gauged_auxiliary_gksl_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_gauged_auxiliary_gksl_probe.json`

The probe computes:

```text
D_path = -(A_path + A_path^dagger)
```

and checks whether `D_path >= 0`.

## Probe Results

Appearance and disappearance are identical for this Q-sector diagnostic.

At finest diagnostic grid:

```text
dL = 0.015625
all points GKSL passive = false
damping min eig min = -0.0007319304041720285
damping min eig max = -0.0007202491913450199
damping max eig max = 0.009950250443786135
Hermitian part max eig max = 0.0007319304041720285
spectral abscissa max = -0.0020202762678153546
metric gauge norm min = 0.0004611451162841098
metric gauge norm max = 0.0004683027424469927
metric gauge / bare generator max = 0.0021120778978672913
```

## Interpretation

The metric-gauge corrected generator remains dynamically stable in the probe:

```text
spectral abscissa < 0
```

but it is not passive/GKSL in the simple contractive-coordinate inner product:

```text
D_path has negative eigenvalues
```

Therefore the path-equivalent metric-gauge generator cannot be inserted directly
as the auxiliary GKSL generator with collapse operators from
`-(A_path + A_path^dagger)`.

This obstruction is specific to the frozen contractive Lyapunov coordinate
frame. It does not rule out a physical energy-frame dilation. A later
route-free diagnostic identifies the physical Q energy metric as
differentially passive and verifies an energy-frame path generator that remains
pointwise passive/GKSL:

- `WEAK_ROUTE_FREE_DIFFERENTIAL_PASSIVITY_2026-05-08.md`
- `WEAK_ROUTE_FREE_ENERGY_FRAME_CP_DILATION_2026-05-08.md`

This is a real obstruction, not a numerical artifact:

- the negative damping eigenvalue persists under grid refinement
- the metric-gauge term is small but structurally changes the Hermitian part
- dropping it breaks path equivalence at order `1e-4`

## Closure Separation

Core math closure:

- Advanced, not complete.
- Metric-gauge path equivalence is known.
- Direct GKSL/passive representation of the metric-gauge generator fails.

Operational observable closure:

- Not complete.
- No production weak bridge was changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Derive a moving-frame CP dilation where the metric-gauge term is represented
   by a CP-compatible connection on the enlarged state, not by forcing
   `A_tilde + G_P` to be passive in the same inner product.
2. Decide whether a time-dependent metric/covariance inner product restores
   passivity, or whether additional auxiliary degrees of freedom are required.
3. Combine that moving-frame CP dilation with the trace-gauge force-noise
   normalization.
4. Only after theorem-level runtime closure, integrate into production weak
   bridge and benchmark as validation or falsification.

## Verdict

Current label: route-free metric-gauged auxiliary GKSL obstruction.

Full physics closure: no.

Targeted open circle: whether the metric-gauge corrected auxiliary generator is
directly passive/GKSL.

What was actually done: tested `D_path = -(A_path + A_path^dagger)` and found it
has persistent negative eigenvalues around `-7.3e-4`.

Legacy/heuristic residue: no benchmark constants, scalar gates, clipping,
synthetic suppressors, route tables, or fitted scales were introduced.

Does this directly serve closure: yes, because it prevents a path-equivalent but
non-GKSL generator from being incorrectly promoted into the CP runtime.

Benchmark relevance: none.
