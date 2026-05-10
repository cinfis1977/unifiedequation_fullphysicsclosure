# Weak Route-Free Energy-Frame Auxiliary Reproduction - 2026-05-08

## Current Label

Route-free physical energy-frame finite auxiliary reproduction candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the physical energy-frame CP candidate is
only a matrix-correlation identity, or whether it also admits a finite
normalized auxiliary quantum-regression representation.

The energy-frame coordinate is:

```text
z_E(L) = E_Q(L)^{1/2} z(L)
```

with:

```text
E_Q(L) = diag(K_QQ(L), M_Q(L))
```

Because the physical Q covariance is:

```text
S_Q(L) = E_Q(L)^{-1}
```

the energy-frame covariance is exactly:

```text
S_E(L) = E_Q(L)^{1/2} S_Q(L) E_Q(L)^{1/2} = I
```

This removes the covariance trace-gauge problem that appeared in the frozen
contractive Lyapunov frame.

## Structural Candidate

Files:

- `weak_route_free_energy_frame_auxiliary_reproduction_v1.py`
- `tmp_route_free_energy_frame_auxiliary_reproduction_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_energy_frame_auxiliary_reproduction_probe.json`

The finite auxiliary uses:

```text
rho_aux = diag(0, I/n)
B_i(L) = sqrt(n) |0><C_E,i(L)|
```

where:

```text
n = dim(z_E)
```

The auxiliary Hamiltonian and collapse operators are built from:

```text
A_E,path = -i H_aux - 1/2 sum_alpha L_alpha^dagger L_alpha
D_E = sum_alpha L_alpha^dagger L_alpha
    = -(A_E,path + A_E,path^dagger)
```

No fitted covariance scale is used; the `sqrt(n)` factor is exactly the
normalization needed to represent the unnormalized covariance `I` with the
normalized finite density `I/n`.

## Probe Results

At the finest tested grid:

```text
dL = 0.03125
```

Appearance:

```text
target norm = 0.020695518542409006
regression relative residual = 8.885535863388456e-16
auxiliary dim = 11
excited dim = 10
constant covariance trace = true
covariance trace = 10.0
auxiliary density trace = 1.0
collapse count = 7
```

Disappearance:

```text
target norm = 0.02242591388905875
regression relative residual = 1.0356499062404453e-15
auxiliary dim = 11
excited dim = 10
constant covariance trace = true
covariance trace = 10.0
auxiliary density trace = 1.0
collapse count = 7
```

The residual remains at numerical precision for all tested grids:

```text
point counts = 17, 33, 65
```

## Interpretation

The physical energy-frame auxiliary is stronger than the earlier contractive
frame candidate:

- It is path-equivalent to the exact-history Q-sector.
- It remains pointwise passive/GKSL.
- Its covariance is exactly identity.
- Its finite normalized auxiliary density has constant trace.
- Its quantum-regression correlation reproduces the energy-frame target to
  machine precision.

Therefore the trace-gauge problem is not fundamental to the weak exact-history
memory object. It was a byproduct of representing the Q sector in the frozen
contractive Lyapunov frame.

The active theorem direction should now use the physical energy-frame
auxiliary, not the contractive Lyapunov auxiliary.

The corresponding joint flavor-auxiliary CP runtime diagnostic is documented
in:

- `WEAK_ROUTE_FREE_ENERGY_FRAME_ENLARGED_CP_RUNTIME_2026-05-08.md`

## Closure Separation

Core math closure:

- Advanced, not complete.
- A finite normalized energy-frame auxiliary representation now reproduces the
  exact-history force-noise target at numerical precision.
- The remaining theorem work is to connect this auxiliary trace-out to the
  full weak flavor density propagation and operational observables.

Operational observable closure:

- Not complete.
- No production weak bridge was changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Derive the reduced flavor density update from the energy-frame enlarged CP
   trace-out.
2. Rebuild appearance/disappearance observables from the trace-out object,
   without route tables, scalar gates, or benchmark-shaped suppressors.
3. Only after theorem-level runtime closure, use benchmarks as validation or
   falsification.

## Verdict

Current label: route-free physical energy-frame finite auxiliary reproduction
candidate.

Full physics closure: no.

Targeted open circle: finite normalized auxiliary realization of the
path-level exact-history force-noise object.

What was actually done: represented `S_E = I` by `rho_aux = I/n` and
`sqrt(n)` bath ports, then verified path quantum-regression reproduction of the
energy-frame target to numerical precision.

Legacy/heuristic residue: no benchmark constants, scalar gates, route tables,
synthetic suppressors, clipping, fitted windows, or tuned scales were
introduced.

Does this directly serve closure: yes, because it turns the physical
energy-frame Q-sector memory kernel into a finite normalized CP auxiliary
candidate without synthetic damping.

Benchmark relevance: none.
