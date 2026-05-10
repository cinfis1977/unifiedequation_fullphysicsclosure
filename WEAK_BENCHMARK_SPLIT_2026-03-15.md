# Weak Benchmark Split

This note separates two distinct benchmark tracks for the weak sector.

## 1. Current benchmark

The current scorer definition is fixed by
`score_nova_minos_t2k_penalty.py`:

- `TOTAL SCORE = (dchi2_NOvA + dchi2_MINOS) - T2K_penalty`

So if this benchmark is preserved, then:

- `MINOS` cannot simply be dropped
- `NOvA/T2K` cannot replace the benchmark
- any missing MINOS rate-data semantics remain a real open loop

Current clean no-fit status under this benchmark:

- official NOvA + current explicit MINOS + real T2K penalty:
  - medium-res: `TOTAL = +0.020377`
  - higher-res: `TOTAL = +0.058377`
- official NOvA + hybrid MINOS + real T2K penalty:
  - medium-res: `TOTAL = +0.102377`
  - higher-res: `TOTAL = +0.045377`

Interpretation:

- the weak clean math/hook is now operational and positive
- the remaining dominant uncertainty is `MINOS rate-data semantics`
- especially the added MINOS channels still lack a fully official background decomposition

## 2. Auxiliary benchmark

A separate auxiliary validation track can be defined using richer official data,
for example:

- `NOvA-only`
- `NOvA + T2K penalty`

This auxiliary track is useful because:

- official NOvA public release material is much stronger than current MINOS added-channel material
- it stresses the weak clean math with lower external data ambiguity
- it can show whether the model survives on the best-documented datasets

But this auxiliary track does **not** do the following:

- it does not close the current `NOvA + MINOS - T2K penalty` benchmark
- it does not replace the existing scorer definition
- it does not resolve the missing MINOS rate-data loop

## 3. Practical conclusion

If the goal is to preserve the current benchmark, the main open loop is:

- `MINOS experiment-native background/rate semantics`

If the goal is to build a cleaner support benchmark, the best side track is:

- `official NOvA + T2K`

The two tracks should not be mixed.

## 4. Recommended rule

Use the following rule going forward:

- `current benchmark` answers whether the existing weak scorer passes
- `auxiliary benchmark` answers whether the weak clean math survives on the best-supported public data

These are complementary, not interchangeable.
