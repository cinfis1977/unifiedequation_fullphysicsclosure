# Weak Route-Free Energy-Frame CP Dilation - 2026-05-08

## Current Label

Route-free physical energy-frame CP dilation candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the exact-history Q-sector admits a
path-level CP-compatible auxiliary representation without route tables,
benchmark gates, or synthetic suppressors.

The differential passivity diagnostic selected the physical Q energy metric:

```text
E_Q(L) = diag(K_QQ(L), M_Q(L))
```

as the intrinsic path metric. The energy-frame coordinate is:

```text
z_E(L) = E_Q(L)^{1/2} z(L)
```

Because the frame moves with L, the transformed generator must include the
energy-frame connection:

```text
G_E(L) = d(E_Q(L)^{1/2})/dL E_Q(L)^{-1/2}
```

so:

```text
A_E,path(L) =
  E_Q(L)^{1/2} A_Q(L) E_Q(L)^{-1/2} + G_E(L)
```

The output map transforms as:

```text
C_E(L) = C_Q(L) E_Q(L)^{-1/2}
```

and the Q covariance becomes identity in energy coordinates:

```text
S_E = I
```

## Structural Candidate

Files:

- `weak_route_free_energy_frame_cp_v1.py`
- `tmp_route_free_energy_frame_cp_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_energy_frame_cp_probe.json`

The probe tests three requirements:

1. Correlation equivalence to the original exact-history Q-sector:

```text
C_Q(L_f) U_A(L_f,s) S_Q(s) C_Q(s)^dagger
```

2. Energy-frame path reconstruction:

```text
C_E(L_f) U_{A_E,path}(L_f,s) I C_E(s)^dagger
```

3. Pointwise passive/GKSL auxiliary form:

```text
D_E(L) = -[A_E,path(L) + A_E,path(L)^dagger] >= 0
```

The passive part can be represented by collapse rows whose outer products
reconstruct `D_E`.

## Probe Results

At the finest grid:

```text
dL = 0.015625
```

Appearance:

```text
bare energy-frame relative residual = 0.00011067093364752818
full energy-gauge relative residual = 6.770437122544548e-09
all points GKSL passive = true
damping min eig min = -0.0
damping max eig max = 0.010000000000000004
spectral abscissa max = -0.002404212334159564
collapse count = 7
collapse reconstruction error max = 1.0311397275968873e-17
```

Disappearance:

```text
bare energy-frame relative residual = 0.00010257870421185211
full energy-gauge relative residual = 6.2776028677624885e-09
all points GKSL passive = true
damping min eig min = -0.0
damping max eig max = 0.010000000000000004
spectral abscissa max = -0.002404212334159564
collapse count = 7
collapse reconstruction error max = 1.0311397275968873e-17
```

Grid behavior:

```text
bare residual stays near 1e-4
full energy-gauge residual decreases with grid refinement to near 1e-9
passivity remains true at all grid sizes
```

## Interpretation

The physical energy frame bypasses the contractive Lyapunov-frame obstruction.

The required connection:

```text
G_E = d(E_Q^{1/2})/dL E_Q^{-1/2}
```

is not a scalar gate and not a benchmark patch. It is the standard connection
induced by changing coordinates with the intrinsic Q-sector energy metric.

Unlike the contractive metric-gauge generator, the energy-frame path generator
remains passive:

```text
-(A_E,path + A_E,path^dagger) >= 0
```

and therefore admits a local passive auxiliary Hamiltonian plus collapse
operators.

This is the current strongest route-free theorem candidate for the weak
exact-history memory sector.

The finite normalized auxiliary quantum-regression realization is documented in:

- `WEAK_ROUTE_FREE_ENERGY_FRAME_AUXILIARY_REPRODUCTION_2026-05-08.md`

## Closure Separation

Core math closure:

- Advanced, not complete.
- A path-equivalent and pointwise passive energy-frame auxiliary candidate now
  exists for the Q-sector force-noise object.
- The exact finite enlarged CP trace-out theorem still needs to be written and
  connected to the flavor density propagation.

Operational observable closure:

- Not complete.
- No production weak bridge was changed.
- No old appearance/disappearance benchmark object was patched.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Prove the enlarged CP trace-out theorem for the non-autonomous weak flavor
   propagation.
2. Derive the operational appearance/disappearance observable construction from
   that trace-out, without route tables or benchmark gates.
3. Only after theorem-level runtime closure, run benchmarks as validation or
   falsification.

## Verdict

Current label: route-free physical energy-frame CP dilation candidate.

Full physics closure: no.

Targeted open circle: path-level CP-compatible exact-history auxiliary for the
weak route-free Q-sector.

What was actually done: transformed the Q exact-history path into the physical
energy frame, included the induced energy connection, verified correlation
reproduction under grid refinement, and verified pointwise passive/GKSL damping
with collapse reconstruction.

Legacy/heuristic residue: no benchmark constants, scalar gates, route tables,
synthetic suppressors, clipping, fitted windows, or tuned scales were
introduced.

Does this directly serve closure: yes, because it gives a non-heuristic
path-equivalent passive auxiliary candidate derived from the exact Q-sector
energy.

Benchmark relevance: none.
