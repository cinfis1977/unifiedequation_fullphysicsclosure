# Weak Route-Free Analytic K Cauchy Envelope

Date: 2026-05-10

## Purpose

This batch extends the dyadic sampled-supremum diagnostic to depth 8 and builds
a sampled Cauchy-tail envelope candidate.

This is not `K_i^cert`. It is a numerical enclosure candidate that quantifies
how much tail margin remains between the deepest sampled value and a plausible
dyadic supremum limit.

## Artifacts

```text
out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_candidate_129_depth8_workers12_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_k_supremum_depth_audit_129_d4_d5_d6_d7_d8_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_k_cauchy_envelope_candidate_d5_d6_d7_d8_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_universal_aux_kossakowski_audit_depth8_py314_fastpc.json
```

## Depth-8 Result

Depth-8 settings:

```text
workers = 12
parent_points = 129
dyadic_depth = 8
dense_points_per_channel = 32769
channel_count = 12
```

Depth-8 sampled global total bound:

```text
0.38221214200843856
```

Depth-8 maximum sampled total K:

```text
0.000873029485228679
```

Depth-8 adaptive candidate sizes:

```text
epsilon = 0.10 -> max adaptive point count = 247
epsilon = 0.05 -> max adaptive point count = 427
```

## Depth Stability

Worst local interval remains:

```text
pack = NOvA
channel = NOvA_app_RHC
parent_step_index = 127
L interval = [803.671875, 810.0] km
```

Local total growth:

```text
depth 4 -> 5 = 1.0115240961930871
depth 5 -> 6 = 1.005683093435805
depth 6 -> 7 = 1.0028221333023368
depth 7 -> 8 = 1.0014062541306095
```

Global total growth:

```text
depth 4 -> 5 = 1.0016847455045332
depth 5 -> 6 = 1.000836051183626
depth 6 -> 7 = 1.0004168632974493
depth 7 -> 8 = 1.0002080380614096
```

## Cauchy-Tail Envelope Candidate

Using depths 5, 6, 7, and 8:

```text
ratio_cap = 0.75
default_tail_factor = 2.0
```

Candidate envelope global total bound:

```text
0.3822914594897
```

Candidate maximum envelope total K:

```text
0.0008730294933012317
```

Candidate adaptive point counts:

```text
epsilon = 0.10 -> max adaptive point count = 247
epsilon = 0.05 -> max adaptive point count = 427
```

The envelope adds only:

```text
0.3822914594897 - 0.38221214200843856
= 0.00007931748126144
```

to the depth-8 sampled global total bound.

## Universality Reduction

The depth-8 channel-universality audit shows:

```text
within-pack auxiliary_hamiltonian K spread = 0.0
within-pack kossakowski_dissipator_nuclear K spread = 0.0
within-pack total K spread <= 7.161150021978667e-07
```

Interpretation:

```text
H_aux and C=-(A_E+A_E^*) are induced by the Q-sector energy-frame generator
and are channel-independent for a fixed pack/baseline.

Channel dependence enters only through H_int, which is much smaller.
```

Therefore the remaining `K_i^cert` proof is not twelve independent channel
proofs. It reduces to:

```text
1. interval/supremum enclosure for universal Q-sector H_aux
2. interval/supremum enclosure for universal Q-sector Kossakowski C
3. small interaction remainder H_int for channel-specific ports
```

## Closure Status

Current label: sampled Cauchy-tail envelope candidate plus universality
reduction.

Full physics closure: no.

What improved:

```text
dyadic search extended to depth 8 with 12 workers
sampled Cauchy-tail envelope is numerically stable
dominant Q-sector K terms are proven by artifact to be channel-independent within each pack
K_i^cert target is now reduced from 12 channel proofs to 3 baseline Q-sector proofs plus small interaction remainders
```

What remains open:

```text
replace sampled Cauchy-tail envelope with actual interval/supremum proof
bound H_aux'(L), C'(L), and H_int'(L) on each parent interval
carry those bounds into certified adaptive mesh construction
```

Benchmark relevance: none for this step.

