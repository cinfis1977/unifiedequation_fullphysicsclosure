# unified_gksl_v2_dimension_agnostic_design_v1_DROPIN

## 0) Purpose

This file defines a **dimension-agnostic v2 core** to replace the current uploaded `unified_gksl.py`, which is explicitly 2x2 / two-flavor specific.

The goal is not to force all sectors into identical physics.
The goal is to give all sectors an honest common host for:

- arbitrary Hilbert-space dimension,
- explicit evolution variable,
- sector-supplied Hamiltonian terms,
- sector-supplied dissipator terms,
- sector-supplied instruments / observables,
- and auditable state evolution.

---

## 1) Hard problem with the current file

The uploaded `unified_gksl.py` is a safe wrapper, but it is specialized to:

- two-flavor vacuum neutrino structure,
- 2x2 density matrices,
- `(L_km, E_GeV)` solver contract,
- mass-to-flavor rotation specific to that sector.

This is fine for that sector.
It is not an honest host for entanglement on a 9x9 state space.

So v2 must separate:

- **general evolution engine**,
- from **sector-specific physics builders**.

---

## 2) Design principle

The v2 host should know only the following generic things:

1. state dimension `dim`,
2. initial state `rho0`,
3. evolution interval `[t0, t1]` or more generally `[u0, u1]`,
4. how to evaluate `H(u, ctx)`,
5. how to evaluate dissipative contributions `D(u, rho, ctx)`,
6. how to project/monitor state validity,
7. how to evaluate observables or instruments after evolution.

The v2 host should **not** know what a neutrino, photon, bubble, or lock-plane is.
That belongs in sector modules.

---

## 3) Proposed API split

### 3.1 Core host

A generic class like:

`UnifiedGKSLv2(dim, evolution_variable='t')`

Responsibilities:

- register Hamiltonian contributions,
- register dissipator contributions,
- store optional metadata,
- integrate density matrix,
- maintain trace / hermiticity / positivity audits,
- compute registered observables,
- optionally return trajectory snapshots.

### 3.2 Sector adapter layer

Each sector builds its own adapter or factory that supplies:

- `rho0(ctx)` or fixed `rho0`,
- `H_terms`,
- `D_terms`,
- optional instrument / observables,
- any sector-side declared metadata.

Example adapters:

- `WeakSectorAdapter`
- `EMSectorAdapter`
- `EntanglementSectorAdapter`
- `PhotonSectorAdapter`

This keeps the unified host honest.

---

## 4) Function signatures

### 4.1 Hamiltonian term

A Hamiltonian term should have the signature:

`H_term(u: float, ctx: dict) -> ndarray(dim, dim)`

or, if needed,

`H_term(u: float, rho: ndarray, ctx: dict) -> ndarray(dim, dim)`

but the simpler `H(u, ctx)` form is preferred unless state-dependent coherent terms are truly required.

### 4.2 Dissipator contribution

A dissipator contribution should have the signature:

`D_term(u: float, rho: ndarray, ctx: dict) -> ndarray(dim, dim)`

This returns the matrix contribution already in GKSL/Lindblad-generator form.

### 4.3 Observable / instrument

An observable may be either:

`Obs(rho: ndarray, ctx: dict) -> Any`

or, for trajectory-aware reporting,

`Obs(traj: list[dict], ctx: dict) -> Any`

The host should support both final-state and trajectory-side observables.

---

## 5) Evolution variable

The v2 host must not hard-code `(L_km, E_GeV)`.
Instead it should support a generic evolution variable `u`.

For example:

- neutrinos may choose `u = L_km`,
- entanglement may choose `u = t`,
- another sector may choose a proper time or scan variable.

What matters is that the meaning of `u` is declared by the sector adapter.

---

## 6) Integrator requirements

The host should provide a self-contained integrator so that sectors are not blocked by a solver that assumes a special dimension.

Minimal requirements:

- complex density matrices of arbitrary finite dimension,
- RK4 or similarly stable explicit stepping,
- optional positivity projection,
- optional trace renormalization,
- optional trajectory snapshots.

The host should expose state-audit data such as:

- trace error,
- hermiticity error,
- minimum eigenvalue,
- purity.

---

## 7) Positivity policy

Projection to the positive semidefinite cone is acceptable as a **numerical stabilization tool**, but it must be:

- optional,
- declared,
- parameterized,
- and visible in telemetry.

It must never be used to hide a physically unstable model while pretending the evolution was exact.

---

## 8) Observable policy

The host should not hard-code sector-specific outputs such as oscillation probabilities or Bell scores.

Instead it should let sectors register observables like:

- `P_ee`
- `J_model`
- `S_model`
- `telemetry`
- `instrument_probabilities`

This is critical for the entanglement rebuild.

---

## 9) Honest entanglement hook under v2

Entanglement becomes honest under v2 only if:

1. `dim=9`,
2. the sector adapter supplies the 9x9 `rho0`,
3. all coherent terms are 9x9,
4. all dissipator terms are 9x9,
5. the measurement instrument is supplied as a sector observable,
6. the timing gate is applied in a declared observable/interface layer,
7. and no 2x2 reduction is inserted silently.

---

## 10) Migration path

### Stage A

Create the dimension-agnostic host.
No physics claims change.
Only architecture changes.

### Stage B

Write a neutrino adapter reproducing the existing 2x2 behavior as a regression check.

### Stage C

Write an entanglement adapter that plugs the 9x9 dynamic model into the v2 host.

### Stage D

Only after regression checks, call it “code-level unified.”

This sequence matters because otherwise the word “unified” becomes misleading.

---

## 11) Bottom line

The current uploaded `unified_gksl.py` is a sector-specific helper, not a genuine sector-agnostic host.

A true v2 core must be:

- arbitrary-dimension,
- sector-neutral,
- explicit about its evolution variable,
- auditable,
- and extensible enough to host entanglement without compression tricks.
