# entanglement_dynamic_hook_audit_v1_DROPIN

## Honest verdict after inspecting `unified_gksl.py`

### 1) Dynamic requirement
Yes. For a model-faithful entanglement sector, **dynamic evolution is required**.
A static correlator map is not enough if the claim is that the model can simulate real physical propagation, transport, loss, lock-plane phase carry, and measurement-time coincidence structure.

That means the sector must include an explicit evolution parameter and propagation law,
not just a source state and end-of-line readout.

### 2) What the current full-reset runner already does
The current `entanglement_fullreset_runner_v1_DROPIN.py` is **dynamic** in the narrow mathematical sense:

- it evolves a density matrix step-by-step,
- under a GKSL-type generator,
- with coherent and dissipative terms,
- over an evolution parameter `lambda`.

So it is **not** a static one-shot Bell calculator.

### 3) What is still missing for a truly model-faithful dynamic closure
The current runner does **not yet prove** that its evolution parameter is the correct physical time / path variable for the substrate story.
To make the sector honestly "real-life simulable", the following must be locked from microphysics:

- what the evolution parameter actually is (`t`, path length, affine parameter, coincidence-window parameter, or another substrate variable),
- how source emission timing enters,
- how wing propagation timing enters,
- how detector gate / coincidence window enters,
- how analyzer settings couple during finite-time evolution,
- how the shared plane / lock reference evolves in time.

Without this, the runner is dynamic, but not yet **fully physically timed**.

### 4) `unified_gksl.py` compatibility result
After inspection, the uploaded `unified_gksl.py` is a **2x2 two-flavor wrapper** around a neutrino-style solver.
Its interface and implementation are hard-wired to:

- `vacuum_hamiltonian_2flavor(...)`,
- 2x2 Hamiltonians,
- 2x2 density matrices,
- a solver intended for `(L_km, E_GeV)` evolution.

Therefore:

- the new 9x9 entanglement sector is **mathematically compatible** with the same abstract GKSL idea,
- but it is **not code-compatible** with the current `UnifiedGKSL` implementation,
- unless the unified layer is generalized beyond fixed 2x2 sector assumptions.

### 5) Consequence
So the honest statement is:

- **dynamic math hook:** yes,
- **current repository `UnifiedGKSL` hook:** no, not as-is,
- **reason:** current unified layer is sector-specific and dimension-fixed.

### 6) What must happen next
For entanglement to be both dynamic and model-faithful, one of these must be done:

#### Path A — Generalize the unified layer
Refactor `unified_gksl.py` into a dimension-agnostic GKSL integrator that accepts:

- arbitrary `rho0`,
- arbitrary `H(lambda, ...)`,
- arbitrary `D(lambda, rho, ...)`,
- arbitrary dimension `N`.

Then the entanglement sector can plug in honestly.

#### Path B — Keep a sector-local dynamic solver
Keep entanglement as its own self-contained 9x9 dynamic solver,
while exposing a repo-level contract that mirrors the unified equation conceptually.

This is weaker architecturally, but more honest than pretending the current 2x2 wrapper already supports it.

### 7) Falsification-first status
The current full-reset runner is acceptable only as a **dynamic falsification scaffold**.
It is not yet a validated real-data Bell forward model,
and it must not be described as already closed or already unified-hooked.
