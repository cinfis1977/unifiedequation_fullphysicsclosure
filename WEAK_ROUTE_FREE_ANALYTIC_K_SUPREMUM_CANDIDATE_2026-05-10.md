# Weak Route-Free Analytic K Supremum Candidate

Date: 2026-05-10

## Purpose

This batch adds a parallel dyadic supremum-search diagnostic for the analytic
generator variation bound.

It is not a theorem certificate. It is the last numerical bridge before a real
interval/supremum enclosure for `K_i^cert`.

## Parallel Execution

The new worker runs independent channels in parallel:

```text
tmp_route_free_analytic_k_supremum_candidate_parallel.py
```

The full run used:

```text
workers = 12
parent_points = 129
dyadic_depth = 6
dense_points_per_channel = 8193
channel_count = 12
```

This exploits pack/channel independence. No benchmark-facing path is changed.

## Bound Being Searched

For each parent interval `[L_i, L_{i+1}]`, dyadic subintervals are sampled and
the largest observed componentwise difference quotient is retained:

```text
K_i^sample =
  sup_sample [
    2 ||Delta H_system||_op / delta L
    + 2 ||Delta H_aux||_op / delta L
    + 2 ||Delta H_int||_op / delta L
    + 2 ||Delta C||_* / delta L
  ]
```

where:

```text
C = -(A_E + A_E^*)
A_E = E_Q^{1/2} A_Q E_Q^{-1/2} + (dE_Q^{1/2}/dL) E_Q^{-1/2}
```

The local sampled bound is:

```text
local_bound_i = 0.5 K_i^sample h_i^2
```

This remains sampled, not interval-certified.

## Artifacts

```text
out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_candidate_smoke_17_depth1_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_candidate_129_depth3_workers12_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_candidate_129_depth4_workers12_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_candidate_129_depth5_workers12_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_candidate_129_depth6_workers12_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_depth_audit_129_d3_d4_d5_d6_py314_fastpc.json
```

## Results

Global sampled total bounds:

```text
depth 3 -> 0.37971416216213394
depth 4 -> 0.3810125462044243
depth 5 -> 0.381654386671668
depth 6 -> 0.3819734374473796
```

Maximum sampled total K:

```text
depth 3 -> 0.0008730099737969545
depth 4 -> 0.0008730261328079865
depth 5 -> 0.0008730290409835715
depth 6 -> 0.0008730292025992434
```

Depth growth:

```text
depth 3 -> 4 max channel global total ratio = 1.003419751592279
depth 4 -> 5 max channel global total ratio = 1.0016847455045332
depth 5 -> 6 max channel global total ratio = 1.000836051183626
```

Worst local interval is stable across all depth audits:

```text
pack = NOvA
channel = NOvA_app_RHC
parent_step_index = 127
L interval = [803.671875, 810.0] km

depth 3 -> 4 local total ratio = 1.0237008342006984
depth 4 -> 5 local total ratio = 1.0115240961930871
depth 5 -> 6 local total ratio = 1.005683093435805
```

Depth-6 adaptive candidate sizes:

```text
epsilon = 0.25 -> max adaptive point count = 150
epsilon = 0.10 -> max adaptive point count = 247
epsilon = 0.05 -> max adaptive point count = 427
```

## Interpretation

The numerical obstruction is now narrow:

```text
dominant burden: Kossakowski nuclear term
worst channel/interval: NOvA_app_RHC near the baseline endpoint
sampled global total bound appears stable below 0.382
adaptive epsilon 0.05 mesh remains around 427 points
```

This does not close full physics mathematically because sampled dyadic
suprema do not exclude an unsampled spike.

## Closure Status

Current label: parallel dyadic sampled-supremum candidate.

Full physics closure: no.

What improved:

```text
12-channel parallel diagnostic path exists
dyadic depth stability is measured through depth 6
the K_i^cert target is localized to a small set of endpoint intervals
runtime planning for certified adaptive mesh is now stable
```

What remains open:

```text
replace K_i^sample with K_i^cert
prove or interval-bound sup_L on each parent interval
especially for C(L)=-(A_E(L)+A_E(L)^*) in nuclear norm
then promote certified adaptive mesh only after the interval proof exists
```

Benchmark relevance: none for this step.

