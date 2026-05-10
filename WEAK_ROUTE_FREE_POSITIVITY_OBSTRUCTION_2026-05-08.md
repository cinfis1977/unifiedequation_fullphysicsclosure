# Weak Route-Free Positivity Obstruction - 2026-05-08

## Current Label

Route-free positivity obstruction isolated.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is positivity preservation of the route-free
non-autonomous split-memory branch.

The branch already preserves:

- trace
- Hermiticity
- fixed-flavor representation
- route-free source-target structure
- dissipative plus Lamb-shift memory split

But the appearance probe produced a small negative density eigenvalue. This
cannot be hidden by clipping or projection because that would be a synthetic
repair, not closure.

## Diagnostic 1: Grid Refinement

Probe:

- `tmp_route_free_positivity_grid_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_positivity_grid_probe.json`

Appearance minimum eigenvalue under grid refinement:

```text
dL = 0.125      min eig = -2.519765134763412e-08
dL = 0.0625     min eig = -2.522445886615382e-08
dL = 0.03125    min eig = -2.5259576347499515e-08
dL = 0.015625   min eig = -2.527847618839303e-08
dL = 0.0078125  min eig = -2.5288007991641807e-08
```

The violation does not shrink with the step size. Therefore this is not just
RK4 truncation drift.

Disappearance remains nonnegative in the same diagnostic setup.

## Diagnostic 2: Positive-Cone Flux

Probe:

- `tmp_route_free_positive_cone_flux_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_positive_cone_flux_probe.json`

Initial boundary flux for appearance:

```text
null-space fluxes = 0
```

Worst appearance record:

```text
L = 1.96875
min eigenvalue = -2.3331776360266646e-08
min-eigenvector flux = -5.974423313416608e-08
```

The branch enters the negative cone after memory has accumulated. The memory
tail then continues pushing the negative eigenmode downward.

## Diagnostic 3: Fixed-Basis Kossakowski PSD

Probe:

- `tmp_route_free_fixed_basis_kossakowski_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_fixed_basis_kossakowski_probe.json`

Result:

- appearance fixed edge-basis Hermitian coefficient bins are PSD in the probe
- disappearance fixed edge-basis Hermitian coefficient bins are PSD in the probe

Example appearance first record lag min eigenvalues:

```text
2.6522420577542704e-08
7.95430944525547e-08
1.3252442908949387e-07
...
```

Therefore the positivity problem is not caused by an indefinite instantaneous
Kossakowski matrix in the fixed edge basis.

## Isolated Runaway Layer

The failing layer is the memory-of-action form:

```text
Z_ij'(L) = A_Q Z_ij(L) + B_j D_ij(rho(L))
Tail(L) = C_i Z_ij(L)
rho'(L) = -i[H,rho] + Tail(L)
```

Even if the coefficient kernel is PSD, this equation adds a convolution of past
dissipator actions to the current density derivative. That is not automatically
a completely positive dilation.

The correct theorem-level object must be one of:

1. A genuine enlarged-state CP dilation whose reduced equation gives the memory
   term.
2. A rigorously derived time-convolutionless generator with positive
   Kossakowski block at each `L`.
3. A theorem proving that this specific memory-of-action form preserves the
   positive cone.

The current branch has none of these.

## Rejected Non-Solutions

The following would hide the failure and are rejected:

- density eigenvalue clipping
- trace renormalization as a repair
- adding positive floors to rates
- suppressing appearance memory tails
- benchmark-shaped damping windows
- switching basis only because it improves the probe

These would violate the closure-only protocol.

## Closure Separation

Core math closure:

- Not complete.
- Positivity preservation is structurally open.
- The exact missing object is a CP dilation or equivalent positivity theorem for
  route-free Q-sector memory.

Operational observable closure:

- Not complete.
- The non-autonomous branch remains a structural skeleton, not an active
  observable/benchmark path.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Derive a CP enlarged-state dilation for the route-free Q-sector memory.
2. Or derive a time-local route-free generator whose Kossakowski block is PSD at
   every `L` and whose relation to the Q-sector exact history is explicit.
3. Only after positivity is structural, integrate into active runtime.
4. Only after runtime integration, use benchmark as validation or falsification.

## Verdict

Current label: route-free positivity obstruction isolated.

Full physics closure: no.

Targeted open circle: positivity preservation.

What was actually done: grid refinement, positive-cone flux, and fixed-basis
Kossakowski PSD probes isolated the failure to the memory-of-action equation
form.

Legacy/heuristic residue: no benchmark constants or synthetic suppressors were
introduced. Density clipping/projection was explicitly rejected.

Does this directly serve closure: yes, because it identifies the exact theorem
gap instead of hiding it behind numerical repair.

Benchmark relevance: none.
