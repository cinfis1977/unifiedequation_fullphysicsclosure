# Weak Route-Free Non-Autonomous Propagator - 2026-05-08

## Current Label

Route-free non-autonomous propagation skeleton.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is the lack of a runtime equation that evolves:

```text
rho(L)
x(L)
split Q-sector memory(L)
```

together along baseline `L`, without static route topology or finite lag-table
truncation.

The previous route-free objects established:

- directed-edge route-free kernel
- Q-sector finite-dimensional exact-history system
- dissipative plus Lamb-shift memory split
- split augmented memory state

But those were local or constant-input diagnostics. They were not yet a
non-autonomous propagation branch.

## Structural Change

File added:

- `weak_route_free_nonautonomous_propagator_v1.py`

The propagator requires explicit inputs:

```text
energy_gev
L_grid
RouteFreeChannel(source,target,type)
mu_w
rho0
x0
substrate_rhs(L,x)
h_sm_fn(L,x,E)
```

This is intentional. It does not infer channel physics from route names,
benchmark packs, static topology modes, or phenomenological route weights.

## Fixed Edge-Basis Memory

The non-autonomous branch does not transport the instantaneous eigen-Lindblad
basis. That basis can rotate or change rank along `L`.

Instead, the split Q-sector memory uses the fixed directed-edge support basis:

Appearance:

```text
F_{source,target}, F_{target,source}
```

Disappearance:

```text
F_{source,gamma}, F_{gamma,source}, gamma != source
```

This keeps the memory coordinate system fixed along baseline.

## Propagated Equations

At each local step:

```text
x' = substrate_rhs(L,x)
H_total = H_SM(L,x,E) + H_geo_route_free(L,x,E)
rho' = -i[H_total,rho] + Tail_diss(rho,Z) + Tail_LS(rho,Z)
Z' = A_Q(L,x) Z + source(rho,L,x)
```

The current implementation uses a frozen-coefficient RK4 step for `rho` and the
split auxiliary state, and RK4 for `x`. This is a numerical propagation
skeleton, not a theorem-level convergence proof.

## Probe

Probe file:

- `tmp_route_free_nonautonomous_propagator_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_nonautonomous_propagator_probe.json`

Probe setup:

- `L in [0,2]` with 17 grid points
- explicit diagnostic `substrate_rhs`
- explicit diagnostic `h_sm_fn`
- no benchmark data
- no route topology

Recorded results:

Appearance:

- max trace error: `0.0`
- max Hermiticity error: `0.0`
- min density eigenvalue: `-2.519765134763412e-08`
- max `H_geo` norm: `1.8792383598694203e-08`
- max dissipative tail norm: `4.273523238180024e-05`
- max Lamb tail norm: `3.2656695449911944e-08`

Disappearance:

- max trace error: `3.3306690738754696e-16`
- max Hermiticity error: `0.0`
- min density eigenvalue: `0.0`
- max `H_geo` norm: `5.440390028560774e-07`
- max dissipative tail norm: `5.058411478819354e-05`
- max Lamb tail norm: `3.19389815007591e-08`

## Interpretation

The branch now evolves the route-free split memory along `L`.

It preserves trace and Hermiticity in the diagnostic point. However, the small
negative appearance eigenvalue means positivity preservation is not yet proven
at theorem level. No density clipping or projection was added because that would
be a synthetic repair, not closure.

## Closure Separation

Core math closure:

- Advanced, not complete.
- The route-free memory is now represented by non-autonomous split auxiliary
  state variables in a fixed edge basis.
- Positivity theorem remains open.

Operational observable closure:

- Not complete.
- This is a standalone route-free propagation skeleton, not the active weak
  benchmark runner.
- It does not yet replace the old runtime path.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Establish a positivity-preserving theorem form for the non-autonomous split
   memory generator, or identify the exact missing CP dilation condition.
2. Replace frozen-coefficient numerical stepping with a closure-faithful
   non-autonomous integrator or augmented dilation theorem.
3. Integrate this branch into a separate route-free runtime without static
   topology, route modes, or benchmark-shaped constants.
4. Only then run benchmark as validation or falsification.

## Verdict

Current label: route-free non-autonomous propagation skeleton.

Full physics closure: no.

Targeted open circle: simultaneous propagation of density, substrate, and split
Q-sector memory along `L`.

What was actually done: added a standalone route-free propagator using fixed
edge-basis split memory and explicit `h_sm_fn`/`substrate_rhs` inputs.

Legacy/heuristic residue: no route tables, reference windows, synthetic
suppressors, or benchmark constants. The diagnostic probe uses simple explicit
test functions and is not an active solution path.

Does this directly serve closure: yes, because it moves from local memory
objects to the coupled non-autonomous equation structure.

Benchmark relevance: none.
