# entanglement_microphysics_blueprint_v3_DROPIN

## 0) Purpose

This file locks the **mathematical blueprint** for a full-reset entanglement sector that is meant to be:

- falsification-first,
- real-data-facing,
- non-fitting,
- geometry-aware,
- detector-aware,
- and explicitly **dynamic in physical time**.

This is **not** a claim that the mechanism is correct.
It is a claim that if the entanglement sector is rebuilt honestly, these mathematical blocks must be stated explicitly.

---

## 1) Facts vs assumptions

### 1.1 Facts already established from the repo artefacts

From the uploaded Bell-sector artefacts and current paper status:

1. the old Bell scaffold is not a model-faithful closure of the entanglement sector;
2. the old host `unified_gksl.py` is 2x2 / two-flavor specific;
3. Bell-sector closure still requires an honest source model, an honest dynamic evolution law, and an honest measurement map;
4. Bell-sector evaluation should be **J-first** and not merely CHSH-first;
5. real-data comparison must be no-fit.

### 1.2 Explicit modeling assumptions for the rebuilt sector

The following are not facts; they are **declared model assumptions**:

1. a bubble-kiss source creates a pair-dominated microscopic state near an odd / opposite-spin sector;
2. a shared auxiliary-field / lock-plane reference exists during an early common-transport phase;
3. this shared structure weakens after the first arrival / analyzer interaction;
4. geometry and shear can imprint transport-phase or analyzer-axis modifications;
5. local no-click outcomes are not merely detector bookkeeping but must be representable in the local state space or in an equivalent completely positive instrument;
6. timing, arrival mismatch, and coincidence gating are part of the physical forward model, not post hoc statistics.

These assumptions are separated from facts on purpose.

---

## 2) Sector target

The entanglement-sector forward model must ultimately produce, from locked parameters and declared real-data-side metadata,

\[
P(++|ab),\quad P(+0|ab'),\quad P(0+|a'b),\quad P(++|a'b')
\]

and therefore

\[
J_{\rm model}
\]

as the **primary** Bell observable,
with CHSH-type correlators and

\[
S_{\rm model}
\]

reported only as **secondary** outputs.

This ordering matters because detector-aware event structure is the primary honesty test.

---

## 3) State space

### 3.1 Minimal honest local basis

Use a local three-level basis

\[
\mathcal H_{\rm local} = \operatorname{span}\{|0\rangle, |\uparrow\rangle, |\downarrow\rangle\},
\]

where:

- \(|0\rangle\) = local no-click / vacuum-like sector,
- \(|\uparrow\rangle, |\downarrow\rangle\) = occupied spin/polarization-like sector.

Then

\[
\mathcal H = \mathcal H_A \otimes \mathcal H_B,
\qquad
\dim \mathcal H = 9.
\]

This is the minimal finite-dimensional choice that allows `++`, `+0`, `0+`, `00` to be represented without hiding no-click in an ad hoc scalar efficiency wrapper.

### 3.2 Alternative equivalent route

A larger Hilbert space is allowed, or a POVM/instrument construction on another sectorized state space is allowed, **provided** it remains completely positive and still makes the no-click channel explicit.

The user preference is to stay close to physically interpretable microphysics, so the 3x3 pair basis is the current honest baseline.

---

## 4) Physical evolution parameter

The evolution variable must be explicit physical time,

\[
t \in [t_0, t_{\rm read}],
\]

not only an abstract event coordinate.

The minimal timing data are:

- emission time \(t_0\),
- arrival times \(t_A, t_B\),
- timing mismatch \(\Delta t = t_A - t_B\),
- coincidence gate half-width \(\tau_g\),
- detector / timestamp jitter \(\sigma_t\).

The forward model is therefore an **open-system time evolution problem** plus an **instrument / timing classification problem**.

---

## 5) Dynamic equation

The sector is described by a GKSL-type master equation

\[
\frac{d\rho}{dt}
=
-i[H_{\rm ent}(t),\rho]
+
\mathcal D_t[\rho].
\]

This is a structural requirement only.
The exact final operator content still remains to be falsified against data.

---

## 6) Hamiltonian decomposition

Write

\[
H_{\rm ent}(t) = H_{\rm src}(t) + H_{\rm loc}(t) + H_{\rm sh}(t) + H_{\rm geo}(t) + H_{\rm meas-pre}(t).
\]

Each term must have an operational role.

### 6.1 Source term \(H_{\rm src}\)

This term encodes source-prepared pair structure near emission.

It must answer:

- which pair subspace is initially populated,
- whether opposite-spin / odd-sector dominance is assumed,
- whether there is an initial phase relation tied to bubble-kiss geometry,
- whether source preparation is mixed or pure.

### 6.2 Local transport term \(H_{\rm loc}\)

This term carries arm-local phase accumulation during flight,
for example analyzer-independent precession-like contributions:

\[
H_{\rm loc}(t)
\sim
\omega_A w_A(t) Z_A + \omega_B w_B(t) Z_B.
\]

### 6.3 Shared term \(H_{\rm sh}\)

This is the common auxiliary-field / lock-plane coupling.
It must not be described as signalling.
Its role is to encode a **shared reference structure** active during common transport and decaying after branch separation in the relevant operational sense.

A generic form is

\[
H_{\rm sh}(t) = w_{\rm sh}(t) \, H_{\rm pair},
\]

with a locked weight \(w_{\rm sh}(t)\).

### 6.4 Geometry/shear term \(H_{\rm geo}\)

This term allows geometry-derived locked scalars or tensors to modify either:

- local transport phases,
- effective analyzer axes,
- or pair coupling strength.

This term must remain pre-measurement and dynamical.
It should not be inserted afterward as a score correction.

### 6.5 Measurement-preparation term \(H_{\rm meas-pre}\)

If analyzers interact with the state over a finite interval rather than instantaneously, a pre-readout measurement-coupling term may be required.
If not used, this must be explicitly stated rather than silently omitted.

---

## 7) Dissipator decomposition

Write

\[
\mathcal D_t[\rho]
=
\sum_k \gamma_k(t)
\left(L_k\rho L_k^\dagger - \frac12\{L_k^\dagger L_k,\rho\}\right).
\]

The dissipator must be decomposed by mechanism.

### 7.1 Local transport loss

Arm-resolved channels such as

\[
|\uparrow\rangle \to |0\rangle,
\qquad
|\downarrow\rangle \to |0\rangle
\]

may be active only while the arm is in flight.

### 7.2 Shared-memory / shared-plane decay

A common-memory channel may be present while the shared reference is still active.
It must have an explicit operational role and a locked decay structure.

### 7.3 Pair-collapse / pair-destruction channel

If the microphysics claims pair-specific loss or collapse during common transport, that must be represented explicitly and separately from local single-arm loss.

### 7.4 What is forbidden

It is forbidden to hide systematic detector inefficiency, coincidence loss, or selection effects inside an unexplained scalar that is tuned to Bell outcomes.

---

## 8) Time weights and propagation logic

Define arm-flight indicators

\[
w_A(t)=\mathbf 1[t<t_A],
\qquad
w_B(t)=\mathbf 1[t<t_B].
\]

Define a shared-transport weight \(w_{\rm sh}(t)\) that is maximal before the first arrival and then decays.

These weights are not final truths; they are an explicit place where physical timing assumptions live.
What matters is that such assumptions are named rather than hidden.

---

## 9) Measurement map / instrument

This is the most important structural block.

The Bell instrument must map the evolved state to explicit event probabilities.

### 9.1 Local instrument objects

For each side and each setting, define a completely positive instrument with outcomes at least including:

- `+`,
- complement / non-`+`,
- and if needed explicit `-` and `0` refinement.

For J-first work the minimal required local distinction is enough to build:

- coincidence `++`,
- Alice-only `+0`,
- Bob-only `0+`,
- neither `00` or complement channel.

### 9.2 Bell probabilities

For setting pair \((x,y)\),

\[
P_{xy}(o_A,o_B) = \operatorname{Tr}\left[(M^{(A)}_{o_A|x}\otimes M^{(B)}_{o_B|y})\,\rho_{\rm read}(x,y)\right].
\]

This is where state dynamics and detector readout meet.

### 9.3 Why this is not just “Alice/Bob knowledge”

The measurement map is **not** a communication assumption.
It is the state-to-outcome rule.
Whether or not the theory is local, the model still needs an explicit instrument map.

---

## 10) Coincidence-window classification

Timing must affect the observed Bell bookkeeping.

The model must include a declared rule mapping base event probabilities to observed coincidence / single / miss classes using:

- arrival mismatch,
- gate width,
- jitter,
- and any declared hardware-side timing metadata.

A minimal honest structure is:

1. compute base Bell outcome probabilities from the instrument;
2. compute acceptance of the coincidence gate from timing;
3. reclassify missed coincidences into observed singles or rejected events using a declared probability-preserving rule.

This layer must be explicit because J is detector-event sensitive.

---

## 11) Real-data interface

The forward model may consume only declared real-data-side information such as:

- run-level counts,
- setting-pair counts,
- declared detector gate width,
- timestamp jitter summaries,
- declared arm-delay metadata,
- predeclared analyzer settings.

It may **not** infer parameters by fitting directly to the Bell outcomes under evaluation.

---

## 12) Locked outputs

For each run or analysis unit, the model should output at least:

- final state audit,
- per-setting base event probabilities,
- per-setting timing-gated observed probabilities,
- `J_model_prob`,
- `J_model_count`,
- optional `E_model(x,y)` and `S_model_cond`,
- timing diagnostics,
- parameter hash,
- provider label,
- and a clear declaration of which parameters are fixed vs data-fed metadata.

---

## 13) Falsification logic

The correct logic is:

1. build the microphysics explicitly;
2. propagate dynamically;
3. read out explicit Bell event probabilities;
4. compare to real data without fitting;
5. let the sector fail if it fails.

What is not allowed:

- tuning toward Bell success,
- retrofitting the measurement map after reading the result,
- or calling the sector “unified” if it is only conceptually similar but not honestly code-hosted.

---

## 14) Most important bottom line

A model-faithful entanglement sector is **not** just “correlator math.”
It is a coupled chain:

\[
\text{source microphysics}
\to
\text{time evolution}
\to
\text{detector instrument}
\to
\text{timing gate}
\to
\text{observed Bell events}
\to
J_{\rm model}, S_{\rm model}.
\]

If any one of these blocks is implicit, tuned, or replaced by a convenience shortcut, the Bell-sector closure is not yet honest.
