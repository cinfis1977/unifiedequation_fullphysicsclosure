# Entanglement Bell v2 Runner Architecture Blueprint

## 0) Scope

This document converts the finalized v2 math stack into an implementation architecture.

It is **not** the final code.
It is the runner/module design that should be implemented next.

Core ordering:

1. substrate PDE state evolution
2. observable extraction
3. Bell state/source map build
4. Bell coherent Hamiltonian + dissipator build
5. measurement / gate
6. real-data evaluation

This ordering is locked.

---

## 1) Top-level design goals

The implementation must preserve these constraints:

- math-first, model-faithful
- dynamic in physical/evolution time
- no target-run fitting
- real data evaluation only through external observed summaries/builders
- detector inefficiency only in measurement map
- analyzer settings only in measurement layer, not propagation
- support full-source mode and post-contact mode as explicitly separate modes

---

## 2) Top-level package layout

Recommended files:

- `substrate_fields_v2.py`
- `substrate_solver_v2.py`
- `substrate_observables_v2.py`
- `bell_source_builder_v2.py`
- `bell_hamiltonian_builder_v2.py`
- `bell_dissipator_builder_v2.py`
- `bell_measurement_builder_v2.py`
- `bell_gate_builder_v2.py`
- `bell_forward_model_v2.py`
- `run_bell_forward_model_v2.py`
- `bell_realdata_eval_v2.py`
- `bell_scorecard_v2.py`

Optional infrastructure:

- `bell_params_locked_v2.json`
- `bell_run_ctx_v2.json`
- `bell_consistency_audit_v2.py`

---

## 3) Strict module responsibilities

### 3.1 `substrate_fields_v2.py`
Defines the fundamental substrate state and derived field helpers.

Must contain:
- data class for `SubstrateState`
- fields: `b1`, `b2`, `phi`
- derived functions for:
  - `compute_fluxes`
  - `compute_pi`
  - `compute_sigma`
  - `compute_u`
  - `compute_attenuation`
  - `compute_coherence_support`

Must **not** contain:
- Bell density matrix
- detector settings
- observed data parsing

### 3.2 `substrate_solver_v2.py`
Evolves the PDE system for the fundamental fields.

Must contain:
- mode separation:
  - full-source mode
  - post-contact mode
- time stepping
- positivity-preserving update strategy
- boundary condition handling
- state snapshots

Must output:
- time-indexed substrate snapshots

Must **not** contain:
- Bell Kraus operators
- NIST file parsing

### 3.3 `substrate_observables_v2.py`
Extracts Bell-relevant observables from substrate snapshots.

Must contain:
- source contact extraction
- path tracing from flux integral curves
- path averages
- source observables:
  - `O_s, C_s, M_s, phi_s, tau_s`
- path observables:
  - `tau_A, tau_B, sigma_A, sigma_B`
  - averaged `omega, b, a, c, ell, kappa`

Must **not** contain:
- density matrix evolution
- measurement probabilities

### 3.4 `bell_source_builder_v2.py`
Builds source-side Bell objects from extracted source observables.

Must contain:
- source bridge constants
- source coefficients:
  - `A_s`
  - `chi_s`
  - `epsilon_s`
  - `kappa_src`
  - `Delta_same`
- `build_H_src(...)`
- `build_rho0(...)`

Must output:
- `rho0`
- source diagnostics

### 3.5 `bell_hamiltonian_builder_v2.py`
Builds propagation/lock/shear Hamiltonians from extracted path observables.

Must contain:
- `build_H_prop(...)`
- `build_H_lock(...)`
- `build_H_shear(...)`
- `build_H_total(t, ...)`

Must enforce:
- propagation bias from fixed local substrate bases only
- no analyzer setting dependence here

### 3.6 `bell_dissipator_builder_v2.py`
Builds dissipator channels.

Must contain:
- local transport loss
- local dephasing
- odd-sector dephasing
- pair-break

Must enforce:
- no detector inefficiency channel

### 3.7 `bell_measurement_builder_v2.py`
Builds analyzer-setting-dependent local and joint Kraus maps.

Must contain:
- setting-to-angle map
- local rotated basis
- local three-outcome Kraus sets
- joint Kraus construction

Must enforce:
- detector inefficiency enters only here

### 3.8 `bell_gate_builder_v2.py`
Builds gate/coarse-graining layer.

Must contain:
- gate handling for all double-click outcomes
- reclassification of missed double-click weight into singles/no-click channels
- experiment-window-aware coarse-grain adapter

Must enforce:
- same event model used for both `J` and `S`

### 3.9 `bell_forward_model_v2.py`
Main Bell forward engine.

Inputs:
- locked universal constants
- locked Bell bridge constants
- external experiment interface inputs
- extracted instance observables

Pipeline:
1. source build
2. Hamiltonian build
3. dissipator build
4. density matrix evolution
5. measurement map
6. gate/coarse-grain
7. compute `J_model`, `S_model`

Outputs:
- summary dict
- state audit
- telemetry

### 3.10 `run_bell_forward_model_v2.py`
CLI wrapper.

Responsibilities:
- load params
- choose mode
- run model
- write artifacts

Must **not** contain:
- raw HDF5 parsing logic

### 3.11 `bell_realdata_eval_v2.py`
Connects observed real-data summaries with the forward model.

Inputs:
- observed Bell summary
- locked params
- optional substrate snapshot / extracted observables / run context

Outputs:
- `*_summary.json`
- `*_state_audit.json`
- `*_telemetry.json`

### 3.12 `bell_scorecard_v2.py`
Aggregates multiple run/window evaluations.

Outputs:
- CSV
- markdown summary
- no-fit flags
- sign-match / delta columns

---

## 4) Locked input classes

### 4.1 Universal constants
`Theta_U_min = {d_B, r_c, gamma_A, r_phi, gamma_C, lambda_L}`

### 4.2 Bell bridge constants
`Theta_B_min = {beta_C, r_M, r_kappa, r_LSigma, r_pb}`

### 4.3 Experimental interface inputs
- analyzer settings
- detector efficiencies
- slot semantics

### 4.4 Instance observables
Per run / per extracted substrate snapshot:
- source observables
- path observables

---

## 5) Two legal execution modes

### Mode F: Full-source substrate mode
Used for future full microphysics simulation.

Flow:
1. initialize substrate PDE before source contact
2. evolve PDE
3. detect source-contact event
4. extract observables
5. run Bell forward model

### Mode P: Post-contact Bell mode
Default mode for near-term Bell falsification runs.

Flow:
1. substrate snapshot or extracted observables provided externally
2. no substrate source injection
3. build Bell source and forward model directly
4. evaluate against real data

For scorecard/eval work, default to **Mode P**.

---

## 6) Recommended artifact outputs

Every Bell forward/eval run should write:

- `*_summary.json`
- `*_state_audit.json`
- `*_telemetry.json`

Recommended summary fields:
- run id
- mode
- provider
- engine
- universal param hash
- bridge param hash
- observed payload hash
- `J_observed`
- `J_model`
- `J_model_prob`
- `S_model`
- `sign_match`
- policy flags

Recommended state audit fields:
- positivity checks
- trace checks
- probability normalization
- gate normalization
- parameter provenance
- mode separation confirmation
- detector-double-count check result

Recommended telemetry fields:
- contact observables
- path observables
- lock/shear diagnostics
- dissipator rates
- gate acceptances

---

## 7) Consistency tests that must pass before real-data runs

### 7.1 Math consistency
- `rho >= 0`
- `Tr(rho)=1`
- all probabilities in `[0,1]`
- gated probabilities normalized after reclassification

### 7.2 Separation checks
- detector inefficiency absent from dissipator
- analyzer settings absent from propagation builder
- mode F and mode P have different validated entry points

### 7.3 Limit tests
- `O_s -> 0` kills source pair generation
- `M_s -> 1` increases leakage and suppresses source coherence
- `gamma_C -> inf` destroys coherence
- `r_pb -> 0` removes pair-break channel
- symmetric paths imply `Xi_sh -> 0`

### 7.4 Real-data plumbing checks
- real-data builder produces observed terms
- forward model consumes observed terms without injecting observed probabilities
- scorecard only aggregates, never tunes

---

## 8) Recommended implementation order

1. `substrate_fields_v2.py`
2. `substrate_observables_v2.py`
3. `bell_source_builder_v2.py`
4. `bell_hamiltonian_builder_v2.py`
5. `bell_dissipator_builder_v2.py`
6. `bell_measurement_builder_v2.py`
7. `bell_gate_builder_v2.py`
8. `bell_forward_model_v2.py`
9. `bell_realdata_eval_v2.py`
10. `bell_scorecard_v2.py`
11. only then CLI wrappers

This order is locked.

---

## 9) What is intentionally excluded from v2

The following are explicitly not part of the first implementation:

- detector inefficiency inside dissipator
- analyzer-setting-dependent propagation bias
- raw waveform reconstruction
- target-run fit/tuning
- hidden bridge constants in gate semantics
- sector-specific patching inside substrate PDE

---

## 10) Honest status

After the math v2 corrections, this architecture is implementation-ready.

That does **not** imply:
- the physics is validated
- the model will pass Bell real-data evaluation
- the universal constants are already externally fixed

It means only this:

The stack is now structured enough to be implemented without cheating, double-counting, or category confusion.