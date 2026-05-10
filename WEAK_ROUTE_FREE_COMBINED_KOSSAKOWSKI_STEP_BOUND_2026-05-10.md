# Weak Route-Free Combined Kossakowski Step Bound

Date: 2026-05-10

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: combined Hamiltonian + Kossakowski frozen-step bound diagnostic
exists and refines under grid halving.

Full physics closure: no.

Targeted open circle: production-grade numerical step-control theorem for the
active route-free runtime.

Benchmark relevance: none.

## Probe

Script:

```text
tmp_route_free_combined_kossakowski_step_bound_probe.py
```

Artifacts:

```text
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_33_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_65_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_129_py314_fastpc.json
```

Active path change:

```text
none
```

## Bound

Hamiltonian components:

```text
||-i[Delta H, .]||_{1 -> 1} <= 2 ||Delta H||_op
```

Dissipator component:

```text
||D_C - D_D||_{1 -> 1} <= 2 ||C - D||_*
```

where `C` and `D` are damping/Kossakowski matrices.

Local frozen-step diagnostic:

```text
error_i <= 0.5 * K_i * h_i^2
```

Global CP-contractive diagnostic:

```text
error_global <= sum_i error_i
```

This replaces the gauge-sensitive collapse-factor modulus with the
Kossakowski nuclear modulus.

## Results

Grid refinement:

```text
points  auxiliary_H_bound   interaction_H_bound  Kossakowski_bound   total_bound
33      0.7012305092579578  0.0007649726821633  0.8847352030940961  1.5619541133599555
65      0.3376668804082765  0.0003762061895940  0.4287106260008570  0.7598404371359191
129     0.1653210506500728  0.0001865328263592  0.2075085246375869  0.3710344051556800
```

Total-bound refinement ratios:

```text
33 -> 65   ratio = 2.0556343635085526
65 -> 129  ratio = 2.047897517258817
```

Dominant non-total component:

```text
Kossakowski dissipator nuclear bound in 12/12 representative channels
```

## Interpretation

This is the strongest numerical certificate candidate so far:

```text
collapse-gauge blowup is removed;
Hamiltonian and dissipator terms are bounded in trace-norm compatible form;
the total global diagnostic bound refines by about 2x under mesh halving;
the 129-point global diagnostic bound is below 0.4.
```

This still does not close numerical theorem-level runtime control:

```text
K_i is midpoint-sampled, not interval-enclosed;
there is no certified adaptive mesh yet;
the active runtime still uses the fixed 33-point validation mesh;
full binned validation has not been run on a certified mesh.
```

## Next Closure Step

The next theorem-level step is now precise:

```text
derive an interval enclosure for the combined K_i:
  2||dH_system/dL||_op
  2||dH_aux/dL||_op
  2||dH_int/dL||_op
  2||dC/dL||_*

use the enclosure to construct an adaptive mesh satisfying a chosen
state-error certificate epsilon;

only after that, promote the adaptive mesh into the active runtime.
```

No benchmark tuning, synthetic suppressor, fitted scale, or legacy weak bridge
dependency was introduced.

## Verdict

Current label: combined Kossakowski step-bound certificate candidate exists.

Full physics closure: no.

What was actually done: added and ran a diagnostic-only combined
Hamiltonian-plus-Kossakowski frozen-step bound at 33, 65, and 129 points.

Legacy/heuristic residue: none added to the active solution path.

Does this directly serve closure: yes. It gives the correct gauge-invariant
numerical certificate form and shows stable refinement behavior.

Benchmark relevance: none.
