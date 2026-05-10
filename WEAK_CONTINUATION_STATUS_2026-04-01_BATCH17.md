# Weak continuation status — 2026-04-01 batch17

## What this batch attempted
This batch implemented a **shadow-mode re-derivation** for both the appearance theorem-object and the disappearance theorem-object.

The goal was not an operational rescue and not a benchmark retune. The goal was to replace the remaining single-secondary-object intrinsic fixing with a more explicit **primary + B + shadow** intrinsic bundle.

## What changed in code
- Appearance theorem-object now takes both `Pi_conv` and a shadow selector `Pi_shadow = Pi_ret`.
- Disappearance theorem-object now takes both `Pi_ret` and a shadow selector `Pi_shadow = Pi_conv`.
- Appearance intrinsic basis now resolves degeneracy lexicographically using:
  1. `C_app`
  2. `H2_app = T_conv_B^dagger T_conv_B`
  3. `H3_app = C_shadow`
- Disappearance intrinsic basis now resolves degeneracy lexicographically using:
  1. `C_dis`
  2. `H2_dis = T_ret_B^dagger T_ret_B`
  3. `H3_dis = C_shadow`
- Appearance connection now uses the derivative bundle of `(C_app, H2_app, H3_app)`.
- Disappearance connection now uses the derivative bundle of `(C_dis, H2_dis, H3_dis)`.

## Honest status
This batch **did not run the weak benchmark suite**. So it does **not** establish benchmark-preserving closure.

What it does establish is narrower:
- the active theorem-candidate path is now more intrinsic than batch16,
- the active theorem-candidate path no longer relies only on a single secondary operator inside near-degenerate clusters,
- the new active path is now explicitly shadow-mode on both appearance and disappearance sides.

## Current honest label after batch17
- Full physics closure? **no**
- Benchmark-preserving disappearance connection object? **still unproven**
- Benchmark-preserving appearance object? **still unproven**
- Exact-history runtime + benchmark together? **still unproven**

## Why this batch still matters
The user asked specifically for a shadow-mode re-derivation. That has now been done in code/math construction terms.

The remaining question is no longer “did we add a shadow-mode theorem-candidate?” but “does this shadow-mode theorem-candidate survive benchmark/runtime together?”
