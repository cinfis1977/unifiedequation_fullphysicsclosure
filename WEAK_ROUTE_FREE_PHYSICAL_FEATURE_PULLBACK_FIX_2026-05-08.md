# Weak Route-Free Physical Feature Pullback Fix

Date: 2026-05-08

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: active structural unit-handoff fix candidate.

Full physics closure: no.

Targeted open circle: physical dimensionalization of the SM feature pullback
inside the route-free kernel.

Benchmark relevance: validation/falsification only.

## Problem

The active kernel previously constructed the SM feature bundle as normalized
Hilbert-Schmidt directions:

```text
g_i -> g_i / ||g_i||_HS
```

This erased the physical magnitude of the SM Hamiltonian features. Since
`H_SM` is supplied as a per-kilometer Hamiltonian, normalizing its feature
columns converts weak physical off-diagonal fields into unit-size abstract
directions before the Q-sector coupling is built.

That is not a model-faithful physical unit handoff.

## Structural Change

File:

```text
weak_route_free_kernel_core_v1.py
```

Change:

```text
sm_feature_operators(h_sm)
```

now returns the physical feature operators directly:

```text
(g_q, g_p, g_phi, g_chi, g_xi)
```

without HS normalization.

No benchmark scalar, gate, window, suppressor, anchor, or output rescaling was
introduced.

## Diagnostic Evidence Before Promotion

The diagnostic-only probe:

```text
tmp_route_free_physical_feature_magnitude_probe.py --points 5
```

preserved physical SM feature magnitudes in-process without modifying source.

Output:

```text
out/weak_batch17_eval_20260401/route_free_physical_feature_magnitude_probe.json
```

Result:

```text
T2K_app_FHC
  P_SM = 0.044548
  P_route_free = 0.044557
  ratio = 1.000213
  A_int / A_SM = 0.040717

T2K_app_RHC
  P_SM = 0.024627
  P_route_free = 0.024635
  ratio = 1.000324
  A_int / A_SM = 0.039984

T2K_dis_FHC
  P_SM = 0.804795
  P_route_free = 0.804780
  ratio = 0.999982
  A_int / A_SM = 0.140995

T2K_dis_RHC
  P_SM = 0.865331
  P_route_free = 0.865320
  ratio = 0.999987
  A_int / A_SM = 0.135182
```

The previous normalized active path had `A_int / A_SM = 30` to `114`. The
physical-magnitude pullback gives `A_int / A_SM = 0.04` to `0.14`.

This diagnostic is not itself closure. It only identifies the structural
normalization error.

## Theorem Interpretation

The route-free kernel uses:

```text
C_x = C_f(H_SM) J_eta(x)
K_EQ = mu_w C_x
```

For physical-baseline propagation, `C_f(H_SM)` must carry the units and
magnitude induced by the Hamiltonian that drives flavor transport. Replacing
`C_f` by normalized directions makes `K_EQ` insensitive to the physical size of
the weak Hamiltonian features and breaks the unit handoff.

The corrected object is:

```text
C_f(H_SM) = edge_lift(physical SM feature operators)
```

not:

```text
edge_lift(normalized SM feature directions)
```

## Remaining Obligations

1. Rerun the active theorem probes and closure gate after the source change.
   Current rerun: `gate_pass = true`, `failure_count = 0`.
2. Rerun the route-free T2K validation adapter only as validation/falsification.
   Current rerun: `combined_improvement_proxy = 0.01687366989807837`,
   `route_free_better_than_sm_proxy = true`.
3. Record whether the physical feature pullback remains stable under broader
   T2K/NOvA/MINOS validation.
4. If a non-SM improvement is required, derive it from the exact-history
   substrate law or kernel transport, not from benchmark fitting.

## Verdict

Current label: active physical feature pullback fix candidate.

Full physics closure: no.

What was actually done: removed HS normalization from the SM feature pullback in
the active route-free kernel.

Legacy/heuristic residue: one heuristic normalization was removed from the
active source path. No new heuristic object was added.

Does this directly serve closure: yes. It restores the physical magnitude and
units of the SM Hamiltonian features entering the exact-history kernel.

Benchmark relevance: validation/falsification only.
