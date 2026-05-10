# Weak Route-Free Physical Unit Handoff Audit

Date: 2026-05-08

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: diagnostic-only physical unit handoff audit.

Full physics closure: no.

Targeted open circle: physical dimensionalization / baseline-unit handoff of
the route-free flavor-auxiliary coupling.

Benchmark relevance: falsification/localization only.

## Why This Audit Exists

The active route-free theorem path has a clean finite-dimensional GKSL runtime:

```text
rho_joint' =
  -i [H_SM(L) x I + I x H_aux(L) + H_int(L), rho_joint]
  + D_aux,L(rho_joint).
```

The physical T2K validation proxy uses `H_SM` as a Hamiltonian per kilometer.
The open question is whether the route-free auxiliary objects `H_aux`,
`H_int`, and `D_aux` have also been derived as per-kilometer physical
generators.

If not, using the physical baseline `L = 295 km` directly in the auxiliary
sector is not a theorem-level closure. It is a unit handoff assumption.

## Diagnostic Run

Script:

```text
tmp_route_free_physical_unit_handoff_audit.py --points 5
```

Output:

```text
out/weak_batch17_eval_20260401/route_free_physical_unit_handoff_audit.json
```

The audit does not add an active solution object. It measures accumulated
operator actions:

```text
A_X = integral ||X(L)|| dL
```

for the physical T2K baseline and for a compact same-generator reference
interval.

## Results

```text
T2K_app_FHC
  E = 0.432655 GeV
  P_SM = 0.044548
  P_route_free = 0.381140
  ratio = 8.555739
  A_int / A_SM = 30.085558
  A_int = 51.849431
  A_SM = 1.723399
  A_Liouvillian = 993.340625

T2K_app_RHC
  E = 0.522354 GeV
  P_SM = 0.024627
  P_route_free = 0.405117
  ratio = 16.450140
  A_int / A_SM = 35.800020
  A_int = 52.038693
  A_SM = 1.453594
  A_Liouvillian = 993.698765

T2K_dis_FHC
  E = 0.997270 GeV
  P_SM = 0.804795
  P_route_free = 0.515025
  ratio = 0.639946
  A_int / A_SM = 98.207107
  A_int = 72.672294
  A_SM = 0.739990
  A_Liouvillian = 1075.007143

T2K_dis_RHC
  E = 1.214635 GeV
  P_SM = 0.865331
  P_route_free = 0.517257
  ratio = 0.597756
  A_int / A_SM = 114.169388
  A_int = 72.348013
  A_SM = 0.633690
  A_Liouvillian = 1073.484198
```

The physical-over-compact interaction-action ratios are approximately
`134` to `137`, consistent with direct physical-baseline accumulation.

## Interpretation

The first failure layer is not trace preservation, positivity, or Hermiticity.
Those remain numerically stable.

The first failure layer is the physical unit handoff:

```text
dimensionless route-free auxiliary generator
  -> inserted as a physical per-km generator
  -> integrated over a 295 km baseline
  -> auxiliary interaction dominates the SM phase action
```

This explains why the route-free T2K proxy overshoots appearance and suppresses
disappearance. The auxiliary sector is not weak on the physical baseline under
the current handoff.

## What Is Not Allowed As A Fix

The following would violate the closure-only protocol if promoted into the
active path:

```text
post-hoc scalar suppressor
benchmark-fitted coupling constant
baseline window
probability rescaling
T2K/NOvA/MINOS anchor
hand-tuned interaction gate
```

## Required Theorem-Level Fix

A valid next step must derive a physical unit map from the exact-history kernel
itself. The theorem must specify the units of:

```text
C_E(L)            energy-frame output rows
B_i(L)            auxiliary bath ports
H_aux(L)          auxiliary Hamiltonian
H_int(L)          flavor-auxiliary interaction Hamiltonian
D_aux,L           auxiliary dissipator
dL                physical baseline coordinate
```

The map must prove that the generator used in:

```text
rho_joint'(L) = G_phys(L) rho_joint(L)
```

has units of inverse length without introducing a benchmark-shaped scalar.

Equivalently, if the route-free kernel naturally defines an intrinsic transport
coordinate `tau`, the theorem must derive `dtau/dL` from microscopic
exact-history data and prove the coordinate-covariant generator relation:

```text
G_L(L) = (dtau/dL) G_tau(tau(L))
```

This cannot be selected from benchmark performance.

## Verdict

Current label: route-free theorem path with diagnostic physical-unit failure
localized.

Full physics closure: no.

What was actually done: measured the physical-baseline operator-action budget
of the theorem-clean route-free runtime.

Legacy/heuristic residue: none added to the active solution path. The compact
reference and T2K pack are diagnostic-only.

Does this directly serve closure: yes, because it identifies the missing
theorem object required before physical-baseline benchmark interpretation.

Benchmark relevance: validation/falsification only.

## Follow-Up Structural Candidate

A diagnostic-only physical feature magnitude probe showed that preserving the
SM feature magnitudes instead of HS-normalizing them reduces the physical T2K
interaction-action ratio from `30-114` down to `0.04-0.14`.

The resulting active source change is documented in:

```text
WEAK_ROUTE_FREE_PHYSICAL_FEATURE_PULLBACK_FIX_2026-05-08.md
```
