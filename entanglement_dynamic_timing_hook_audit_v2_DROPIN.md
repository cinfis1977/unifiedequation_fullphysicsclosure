# entanglement_dynamic_timing_hook_audit_v2_DROPIN

## What was checked

I checked the new dynamic-time entanglement runner against the uploaded `unified_gksl.py` and against the requirement that entanglement should be **dynamic, microphysical, model-faithful, and timing-aware**.

## Hard findings

### 1) Dynamic-time requirement
Yes: the new runner now evolves the density matrix in an explicit physical-time variable `t`.

The evolution is no longer expressed only in an abstract event variable.
The runner now uses:

- source emission time,
- Alice arrival time,
- Bob arrival time,
- early/late split,
- detach time,
- coincidence gate half-width,
- optional jitter-smeared gate acceptance.

### 2) Timing now changes observed Bell bookkeeping
Yes.
The runner now distinguishes:

- base quantum probabilities from the measurement map,
- timing-gated observed probabilities after coincidence acceptance/rejection.

Missed coincidences are explicitly re-routed into single-arm channels by an early-side spill rule.

### 3) Probability bookkeeping check
Smoke-run verification showed:

- base per-setting sums remained `~1`,
- observed per-setting sums remained `~1` after timing reclassification.

So the timing layer is at least internally probability-consistent in the tested example.

### 4) Honest limitation: current unified host still does not close this sector
The uploaded `unified_gksl.py` remains a 2×2 two-flavor wrapper.
Therefore the new 9×9 entanglement runner still cannot honestly be claimed to be code-level unified through that host.

So the current status is:

- conceptual GKSL compatibility: **yes**
- code-level hook into uploaded unified host: **no**

## Smoke-run result
A basic smoke run with timing mismatch on settings `01` and `10` gave:

- gate acceptance `00 = 1`
- gate acceptance `01 = 0`
- gate acceptance `10 = 0`
- gate acceptance `11 = 1`
- `J_model_prob < 0`

This is a good honesty check.
The new timing layer did **not** create an artificial pass.

## What this file does not claim

This file does **not** claim:

- that the bubble-kiss / lock-plane / shear microphysics is now proven,
- that the timing form is uniquely correct,
- that the entanglement sector is now unified at code level,
- that the model matches real Bell data.

## Bottom line

The entanglement build is now structurally closer to what "dynamic and model-faithful" should mean:

- explicit no-click sector,
- explicit time evolution,
- explicit arrival mismatch,
- explicit coincidence window,
- explicit probability-preserving reclassification.

But the current uploaded `unified_gksl.py` is still too narrow to host it directly.
