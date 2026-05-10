# WEAK_MINIMAL_FULL_CLOSURE_RUNNER_SPEC_v1_DROPIN

Status: locked runner specification for the **new weak minimal full-closure path**.

This spec is **not** the same thing as the current paper-canonical weak path.
The current paper-facing weak result remains tied to the legacy reproducibility route:

- `score_nova_minos_t2k_penalty.py`
- `nova_mastereq_forward_kernel_BREATH_THREAD_v2.py`

That route is still the paper-canonical performance path.
This document defines a **new physics-first runner target** built from the locked minimal weak full-closure math.

---

## 0) Goal

Implement the weak sector with the following hard order:

1. build substrate-derived weak observables
2. build full `H_geo_min(L,E)` as a **3x3 Hermitian matrix**
3. build minimal diagonal dephasing rates `gamma_3(L,E)`, `gamma_8(L,E)`
4. propagate 3-flavor density matrix
5. produce probabilities and experiment-facing score outputs

The runner must **not** jump directly from a scalar phase proxy to score.

---

## 1) Locked math contract

The runner must implement exactly this reduced evolution:

\[
\frac{d\rho_w}{dL}
=
-\frac{i}{c}
\big[
H_{vac}(E)+H_{mat}(L,E)+H_{geo}^{min}(L,E)-\mathcal A(L),\rho_w
\big]
+
\frac{1}{c}
\Big(
\gamma_3(L,E)\,\mathcal D[\lambda_3]\rho_w
+
\gamma_8(L,E)\,\mathcal D[\lambda_8]\rho_w
\Big).
\]

with

- `H_vac(E)` from standard 3-flavor vacuum mixing
- `H_mat(L,E)` from matter potential
- `H_geo_min(L,E)` from minimal weak closure observables only
- `A(L)` the moving-basis connection term
- dephasing only through `lambda_3` and `lambda_8` in the minimal core

Excluded from the minimal core:

- bubble-memory extension terms
- junction-mismatch extension terms
- incoherent hop channels
- sink/loss state

---

## 2) Minimal observables that must exist

The runner must compute these observables explicitly as first-class outputs:

- `Delta_alpha(L)` : edge-bulk timing mismatch per weak mode
- `Omega_even_alpha(L)` : CP-even oriented holonomy contribution per mode
- `Omega_odd_ab(L)` : CP-odd oriented holonomy contribution per mode pair
- `Lambda_alpha(L)` : lock mismatch per mode
- `DeltaLambda_ab(L)` : relative lock mismatch per mode pair
- `Phi_gate_ab(L)` : TT2 / phase-gate crossing phase per mode pair
- `R_Delta_ab(L)` : timing-overlap contribution to coherent mixing magnitude
- `R_Lambda_ab(L)` : lock-overlap contribution to coherent mixing magnitude
- `A_ab(L)` : moving-basis connection matrix

If the code cannot produce one of these observables, it is **not** a valid implementation of the new path.

---

## 3) Exact `H_geo_min` construction

The runner must build the Hermitian matrix

\[
H_{geo}^{min}
=
\begin{pmatrix}
\varepsilon_e & \Xi_{e\mu} & \Xi_{e\tau}\\
\Xi_{e\mu}^* & \varepsilon_\mu & \Xi_{\mu\tau}\\
\Xi_{e\tau}^* & \Xi_{\mu\tau}^* & \varepsilon_\tau
\end{pmatrix}
\]

with

\[
\varepsilon_\alpha
=
a_\Delta(E)\,\Delta_\alpha
+
a_\Omega(E)\,\Omega^{even}_\alpha
+
a_\Lambda(E)\,\Lambda_\alpha
\]

and

\[
\Xi_{\alpha\beta}
=
J_{\alpha\beta} e^{i\Phi_{\alpha\beta}}
\]

where

\[
J_{\alpha\beta}
=
b_\Delta(E)\,R^{(\Delta)}_{\alpha\beta}
+
b_\Lambda(E)\,R^{(\Lambda)}_{\alpha\beta}
\]

and

\[
\Phi_{\alpha\beta}
=
\phi^{(0)}_{\alpha\beta}
+
c_\Omega(E)\,\Omega^{odd}_{\alpha\beta}
+
c_{lock}(E)\,\delta\Lambda_{\alpha\beta}
+
c_{TT2}(E)\,\phi^{gate}_{\alpha\beta}.
\]

The global trace of `H_geo_min` must be removed before propagation.

---

## 4) Minimal dephasing contract

The runner must compute two and only two minimal-core dephasing rates:

- `gamma_3(L,E)`
- `gamma_8(L,E)`

These must be built from observable variances, not inserted as unrelated knobs.

Allowed minimal sources:

- variance of timing mismatch
- variance of lock mismatch

Formally:

- mean(`Delta`) -> coherent diagonal/off-diagonal terms in `H_geo_min`
- var(`Delta`) -> dephasing rates
- mean(`Lambda`) -> coherent diagonal/off-diagonal terms in `H_geo_min`
- var(`Lambda`) -> dephasing rates

Forbidden in the minimal core:

- feeding `Omega_odd` into dephasing
- treating `Phi_gate` as a pure dephasing knob

---

## 5) Energy dependence contract

All coefficient families must be explicit functions or fixed-rule maps of energy:

- `a_Delta(E)`
- `a_Omega(E)`
- `a_Lambda(E)`
- `b_Delta(E)`
- `b_Lambda(E)`
- `c_Omega(E)`
- `c_lock(E)`
- `c_TT2(E)`

In the first runner version, these may be implemented as:

- fixed constants,
- simple analytic functions,
- or frozen preregistered tables,

but they must be visible and auditable.

Hidden effective phase shortcuts are forbidden.

---

## 6) Solver contract

The propagation state is a density matrix, not a scalar probability vector.

Required behavior:

- propagate `rho_w(L,E)` directly
- maintain Hermiticity numerically
- maintain unit trace numerically
- enforce physical positivity checks in audits

Preferred first implementation:

- RK4 or equivalent deterministic integrator over baseline steps

Required per-step computed objects:

- `H_total(L,E) = H_vac + H_mat + H_geo_min - A`
- `drho_dL`
- optional checkpoint eigenvalues of `rho_w`

---

## 7) Frozen execution order

The runner must execute in this exact order:

### Stage 1 — experiment inputs
Load:

- experiment energy binning
- baseline information
- matter profile inputs
- standard oscillation parameters

### Stage 2 — weak observable engine
Compute over baseline:

- `Delta_alpha`
- `Omega_even_alpha`
- `Omega_odd_ab`
- `Lambda_alpha`
- `DeltaLambda_ab`
- `Phi_gate_ab`
- `R_Delta_ab`
- `R_Lambda_ab`
- `A_ab`

### Stage 3 — geometric Hamiltonian builder
Build `H_geo_min(L,E)` element by element.

### Stage 4 — dephasing builder
Build `gamma_3(L,E)` and `gamma_8(L,E)` from observable variances.

### Stage 5 — density-matrix propagation
Integrate `rho_w` over baseline.

### Stage 6 — probability extraction
Compute

- `P(mu->e)`
- `P(mu->mu)`
- `P(mu->tau)`
- and conjugate / matter variants as needed

### Stage 7 — pack/scorer interface
Only now map probabilities into experiment score machinery.

No earlier stage may emit final score numbers.

---

## 8) Hard prohibitions

The following are forbidden in the new runner path:

1. **Scalar legacy shortcut**
   - no direct `base_dphi_dL * frozen_generator -> score` path

2. **CP-odd into dissipator**
   - `Omega_odd` cannot be used as a dephasing source in the minimal core

3. **Gate-as-noise shortcut**
   - `Phi_gate` cannot be inserted as a stand-alone decoherence term

4. **Bubble as mandatory core**
   - bubble memory cannot enter v1 minimal core unless explicitly opening extension mode

5. **Junction as primary weak source**
   - junction mismatch cannot replace edge-addressed weak observables in the minimal core

6. **Probability-level fitting shortcut**
   - no direct fit of final probabilities using weak-sector knobs that bypass the observable -> Hamiltonian chain

---

## 9) Required audit artifacts

Every run must emit auditable intermediate files.

Minimum required outputs:

- `weak_obs_profile.csv`
  - columns for `L`, `E`, `Delta_*`, `Omega_*`, `Lambda_*`, `Phi_gate_*`, overlap terms

- `weak_Hgeo_profile.json`
  - sampled `H_geo_min` matrices along baseline and energy points

- `weak_A_profile.json`
  - moving-basis connection matrices

- `weak_gamma_profile.csv`
  - `gamma_3`, `gamma_8` vs `L,E`

- `weak_rho_checkpoints.json`
  - sampled density matrices and positivity diagnostics

- `weak_probabilities.csv`
  - final oscillation probabilities

- `weak_mechanism_flags.json`
  - booleans that show whether each mechanism path was actually active

- `weak_run_summary.json`
  - top-level metadata, params, invariants, and score summary

These files are not optional for audit runs.

---

## 10) Mechanism-gate tests

The runner must support explicit ablations.

Required switches:

- `--disable-delta`
- `--disable-omega`
- `--disable-lambda`
- `--disable-gate`
- `--disable-A`
- `--disable-dephasing`

Each switch must zero only its own mechanism pathway.

Purpose:

- verify that each declared mechanism actually changes the produced `H_geo_min` and/or `gamma` structure
- prevent hidden fallback to a legacy effective path

---

## 11) Acceptance criteria for v1

A run counts as a valid new-path run only if all are true:

1. observables are emitted explicitly
2. `H_geo_min` is built from those observables only
3. `gamma_3, gamma_8` are variance-derived
4. `rho_w` remains Hermitian and trace-1 within tolerance
5. positivity violations are absent or explicitly flagged
6. ablation switches measurably affect intermediate artifacts
7. final probabilities are produced only after density-matrix propagation

If any one of these fails, the run is not a valid implementation of the new minimal full-closure weak path.

---

## 12) Relationship to current paper path

This spec does **not** invalidate the current paper-canonical weak result.
It defines a separate, stricter implementation target.

So we keep the distinction locked:

- **paper-canonical weak path** = historical reproducibility path
- **new weak minimal full-closure path** = physics-first audit/rebuild path

They must not be conflated.

---

## 13) First implementation file set

Recommended first drop-in file set:

1. `weak_minimal_closure_params_v1.json`
2. `weak_minimal_observables_v1.py`
3. `weak_minimal_hgeo_builder_v1.py`
4. `weak_minimal_dissipator_v1.py`
5. `weak_minimal_density_runner_v1.py`
6. `weak_minimal_pack_bridge_v1.py`
7. `weak_minimal_audit_report_v1.py`

---

## 14) One-line lock

**First observables, then full 3x3 H_geo, then minimal diagonal dephasing, then 3-flavor density-matrix evolution, then score. Legacy scalar shortcut forbidden.**
