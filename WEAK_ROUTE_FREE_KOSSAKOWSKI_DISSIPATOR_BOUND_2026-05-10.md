# Weak Route-Free Kossakowski Dissipator Bound

Date: 2026-05-10

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: gauge-invariant Kossakowski dissipator bound diagnostic exists
and refines under grid halving.

Full physics closure: no.

Targeted open circle: dissipator-side numerical step-control theorem.

Benchmark relevance: none.

## Probe

Script:

```text
tmp_route_free_kossakowski_dissipator_bound_probe.py
```

Artifacts:

```text
out/weak_batch17_eval_20260401/route_free_kossakowski_dissipator_bound_33_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_kossakowski_dissipator_bound_65_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_kossakowski_dissipator_bound_129_py314_fastpc.json
```

Active path change:

```text
none
```

## Bound

Use the fixed auxiliary lowering basis:

```text
A_a = |0><a|
```

For a damping/Kossakowski matrix `C`, define:

```text
D_C(rho) = sum_ab C_ab (A_a rho A_b^dag - 0.5 {A_b^dag A_a, rho})
```

For two damping matrices `C` and `D`, set `Delta = C - D`.
Diagonalizing the Hermitian `Delta` gives:

```text
Delta = sum_r lambda_r v_r v_r^dag
L_r = sum_a v_{r,a} A_a
```

Since the `v_r` are orthonormal, `||L_r||_op <= 1`, and each single-collapse
Lindblad dissipator satisfies:

```text
||D_{L_r}||_{1 -> 1} <= 2
```

Therefore:

```text
||D_C - D_D||_{1 -> 1} <= 2 * ||C - D||_*
```

where `||.||_*` is the nuclear norm. This bound is invariant under collapse
basis rotations because it is written directly in the damping/Kossakowski
matrix.

The diagnostic also records:

```text
2*q*||C-D||_op
2*sum_ab |C_ab-D_ab|
auxiliary vectorized dissipator spectral norm
```

These are comparison diagnostics, not active-path objects.

## Results

Grid refinement:

```text
points  max_K_nuclear       global_bound_nuclear  aux_spectral_global
33      0.000551947293716   0.8847352030940961    0.3404148805792313
65      0.000556619481362   0.42871062600085696   0.1667137145427338
129     0.000558509059761   0.20750852463758687   0.08072738863427875
```

Global nuclear-bound refinement ratios:

```text
33 -> 65   ratio = 2.063711859319129
65 -> 129  ratio = 2.065990429788844
```

Interpretation:

```text
sampled K is stable across refinement
global bound scales approximately linearly with mesh size
the Kossakowski nuclear bound removes the collapse-factor gauge blowup
```

## Relation To Previous Diagnostics

The earlier collapse-factor bound gave:

```text
max_global_collapse_operator_bound = 104.66861450542685
```

The Kossakowski nuclear bound gives:

```text
33-point global bound = 0.8847352030940961
65-point global bound = 0.42871062600085696
129-point global bound = 0.20750852463758687
```

This confirms that the collapse-factor diagnostic was not the correct theorem
object. The damping/Kossakowski matrix is the right dissipator-side certificate
object.

## Remaining Closure Work

This still does not close the numerical theorem because:

```text
K_i is midpoint-sampled, not interval-enclosed;
the state-error bound is diagnostic, not yet machine-certified;
the adaptive mesh has not been promoted into the active runtime;
full binned validation has not been run on a certified mesh.
```

The next theorem-level step is:

```text
derive interval enclosures for the Kossakowski nuclear modulus on each interval;
use the enclosure to choose an adaptive certified mesh;
prove the frozen-step global error from CP trace-norm contraction;
then rerun validation as validation/falsification only.
```

No benchmark tuning, synthetic suppressor, fitted scale, or legacy weak bridge
dependency was introduced.

## Verdict

Current label: Kossakowski dissipator bound is the correct numerical
certificate candidate.

Full physics closure: no.

What was actually done: added and ran a gauge-invariant Kossakowski/damping
matrix dissipator bound diagnostic at 33, 65, and 129 points.

Legacy/heuristic residue: none added to the active solution path.

Does this directly serve closure: yes. It replaces the gauge-sensitive
collapse-factor modulus with a theorem-relevant Kossakowski matrix modulus and
shows expected refinement behavior.

Benchmark relevance: none.
