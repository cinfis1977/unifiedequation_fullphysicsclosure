# Weak open-circle progress — 2026-03-22 closure batch

## Locked honesty rules
- Never mark a top-level circle as closed unless it is actually closed.
- Distinguish top-level circles from sub-circles.
- Do not call intermediate literalization a full closure.
- Do not hide external data walls under code changes.

## Starting point of this batch
Top-level weak open circles at the start of the batch:
1. complete uploaded full-graph literal symbolic Hessian
2. fully general exact uploaded memory-kernel/history operator
3. experiment-native MINOS semantics

## What changed in this batch

### Circle 1
Added `weak_uploaded_hsub_complete_full_graph_symbolic_hessian_v1.py`.

This file constructs the complete uploaded full-graph Hamiltonian explicitly on the full coordinate set and defines the stiffness blocks by direct mixed-Wirtinger differentiation. The literal term-Hessian file now uses this symbolic Hessian path for the full K blocks and their reduced projections.

### Circle 2
Added a new direct exact history path in the exact bridge and core:
- `RawMemoryExactOperatorEntry`
- `memory_raw_operator_exact_history(...)`
- `raw_operator_exact_history_lag_budget(...)`
- `memory_raw_operator_exact_history_from_substrate(...)`
- `raw_operator_exact_history_lag_budget_from_substrate(...)`
- `density_mode = "non_markovian_raw_operator_exact_history"`

This path computes lag-bin weights from direct quadrature over the microscopic transport correlation kernel and does not reduce first to exponential or moment summaries.

## Honest status after this batch

### Circle 1
Candidate closed at the code/math level.
Reason: the missing object was a complete uploaded full-graph literal symbolic Hessian, and that object now exists explicitly.

### Circle 2
Candidate closed at the code/math level.
Reason: the missing object was a fully general exact uploaded memory-kernel/history operator, and that object now exists explicitly as a direct exact lag-binned raw-operator history path.

### Circle 3
Still open.
Reason: experiment-native MINOS semantics remains an external-data wall, not a code/math wall.

## Final conservative reading
If the new symbolic-Hessian path and direct exact-history path are accepted as satisfying the definitions of circles 1 and 2, then the only remaining top-level weak open circle is circle 3.
