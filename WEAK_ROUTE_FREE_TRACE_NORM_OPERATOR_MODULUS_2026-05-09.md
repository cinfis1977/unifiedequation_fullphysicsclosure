# Weak Route-Free Trace-Norm Operator Modulus Diagnostic

Date: 2026-05-09

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: trace-norm operator modulus diagnostic exists; final adaptive
step certificate still open.

Full physics closure: no.

Targeted open circle: theorem-side physical-baseline step-control certificate.

Benchmark relevance: none.

## Probe

Script:

```text
tmp_route_free_trace_norm_operator_modulus_probe.py
```

Artifact:

```text
out/weak_batch17_eval_20260401/route_free_trace_norm_operator_modulus_33_py314_fastpc.json
```

Active path change:

```text
none
```

## Theorem Form Used

The probe uses GKSL component bounds instead of the full Liouvillian Frobenius
growth bound.

Hamiltonian part:

```text
|| -i[Delta H, .] ||_{1 -> 1} <= 2 ||Delta H||_op
```

Dissipator difference:

```text
|| D_L - D_M ||_{1 -> 1}
  <= 2 ||L - M||_op (||L||_op + ||M||_op)
```

Local frozen-step diagnostic:

```text
error_i <= 0.5 * K_i * h_i^2
```

Global CP-contractive diagnostic:

```text
error_global <= sum_i error_i
```

The midpoint-sampled `K_i` is not yet a final interval supremum. Therefore this
is a diagnostic theorem candidate, not a closed adaptive certificate.

## Result

Summary:

```text
channel_count = 12
max_mesh_h = 25.3125
max_sampled_operator_modulus_K_trace = 0.06472016078640548
max_local_cp_contractive_error_bound = 6.658734830579761
max_global_cp_contractive_error_bound = 105.32591538310778
max_relative_generator_variation_trace_bound = 1.037849346040805
```

Worst channels by global CP-contractive diagnostic bound:

```text
NOvA_dis_FHC  global_bound = 105.32591538310778  K = 0.020785076867897195
NOvA_dis_RHC  global_bound = 105.32591538044502  K = 0.02078507686789719
NOvA_app_FHC  global_bound = 105.32591536329994  K = 0.020785076867897174
NOvA_app_RHC  global_bound = 105.32591536318382  K = 0.020785076867897174
MINOS_dis_FHC global_bound = 76.58859740058135   K = 0.024323202488387576
MINOS_app_FHC global_bound = 76.58859740048726   K = 0.024323202488375717
MINOS_app_RHC global_bound = 76.58859740024272   K = 0.024323202488344856
MINOS_dis_RHC global_bound = 76.58859739515579   K = 0.02432320248770392
```

## Interpretation

This is stronger structurally than the Frobenius-growth diagnostic because it
uses CP trace-norm contraction and component-level GKSL bounds. But it still
does not close the numerical theorem:

```text
the 33-point physical-baseline mesh is too coarse for this bound;
the midpoint K_i is sampled, not an interval supremum;
the component bound is conservative enough that global bounds exceed 1;
therefore the artifact is diagnostic, not a production certificate.
```

This rules out promoting the current 33-point frozen-step validation grid as a
theorem-grade numerical certificate.

## Next Closure-Level Requirement

The next real step is not benchmark tuning and not increasing probability gain.
It is one of:

```text
derive interval enclosures for K_i rather than midpoint samples;
move to an interaction-picture/split generator certificate that removes
  exactly-handled oscillatory Hamiltonian flow from the frozen defect;
build an adaptive mesh from a proved K_i enclosure and rerun validation on that
  certified mesh;
or derive a sharper generator-specific bound than the generic GKSL component
  inequality used here.
```

No synthetic suppressor, gate, fitted scale, or benchmark-shaped construction
was added.

## Verdict

Current label: trace-norm operator-modulus diagnostic is present but does not
close step control.

Full physics closure: no.

What was actually done: added and ran a diagnostic-only probe that converts
adjacent GKSL generator changes into trace-norm induced bounds and CP
contractive global frozen-step diagnostics.

Legacy/heuristic residue: none added to the active solution path.

Does this directly serve closure: yes, because it falsifies the idea that the
current 33-point physical-baseline frozen grid already has a theorem-grade
state-error certificate.

Benchmark relevance: none.
