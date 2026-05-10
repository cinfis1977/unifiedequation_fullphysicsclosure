# entanglement_fullreset_microphysics_spec_v1_DROPIN

## 0) What this file is, and what it is not

This is a **from-scratch microphysics specification** for the entanglement/Bell sector.
It is written to replace the current Bell scaffold with a more model-faithful chain:

1. source microphysics,
2. transport/open-system dynamics,
3. explicit no-click sector in the state space,
4. Bell measurement map,
5. `J`-first observable construction.

This file is **not** a proof that the mechanism is physically correct.
It is a falsification-first candidate specification that is more faithful to the stated geometry story than the current qubit+POVM scaffold.

---

## 1) Facts established from the current uploaded artefacts

### 1.1 Paper-level fact
The paper explicitly states that the entanglement sector is **not yet closed** and is still missing a locked first-principles Bell forward model consisting of:

- the state space,
- the coherent generator $H_s$,
- the dissipative generator $\mathcal D_s$,
- the measurement map,
- and model-generated Bell observables `J_model` / `E_ab^{model}`.

### 1.2 Current Bell scaffold fact
The current Bell forward model already has:

- a two-qubit density matrix,
- a Bell-state-like source (`psi_minus`, etc.),
- generic `XX/YY/ZZ` couplings,
- dephasing / amplitude damping / common-memory channels,
- and a local POVM with
  $$M_+ = \eta\,\Pi_+, \qquad M_0 = I - M_+.$$

### 1.3 Consequence
Therefore the present issue is **not** merely “there is no measurement map at all”.
The issue is that the current map and current state space are **not derived from the intended substrate microphysics**, and the current no-click channel is represented mainly as a detector-efficiency complement on a **qubit** space.

### 1.4 Critical modeling correction
For CH/Eberhard `J`, a physically faithful model should treat “no click” as an **actual local physical sector** of the state, not merely as a detector-efficiency wrapper around a two-level state.

That means the local Hilbert space should be at least:
$$
\mathcal H_{\text{local}} = \operatorname{span}\{ |0\rangle, |\uparrow\rangle, |\downarrow\rangle \},
$$
where:

- $|0\rangle$ = no delivered excitation / vacuum-at-detector-input,
- $|\uparrow\rangle, |\downarrow\rangle$ = the two local spin/polarization-like occupied states.

So the pair state lives in
$$
\mathcal H = \mathcal H_A \otimes \mathcal H_B,
\qquad \dim \mathcal H = 3\times 3 = 9.
$$

This is the single most important structural change.

---

## 2) Model-faithful microphysics story to be encoded

The intended physical reading is taken to be the following candidate chain:

1. **Bubble-kiss source region** creates a paired excitation.
2. The source favors an **opposite-spin / odd-parity pair sector**.
3. The two wings then propagate with a shared **auxiliary-field / lock-plane reference**.
4. **Shear / ordered-junction effects** modify phase transport and local analyzer orientation.
5. Local transport/loss can move an occupied wing into the local `|0\rangle` sector.
6. Bell observables are built from the resulting state using a local instrument map.

This section is an **assumption block** for the new sector model.
It is not yet a validated derivation from substrate coordinates.

---

## 3) State space

### 3.1 Local basis
For each wing $i\in\{A,B\}$ define the ordered basis
$$
|0\rangle_i,\ |\uparrow\rangle_i,\ |\downarrow\rangle_i.
$$

Define local projectors
$$
P^{(i)}_0 = |0\rangle_i\langle 0|,
\qquad
P^{(i)}_{\text{occ}} = |\uparrow\rangle_i\langle \uparrow| + |\downarrow\rangle_i\langle \downarrow|.
$$

### 3.2 Spin operators on the occupied subspace
On the occupied subspace define
$$
\sigma_x = |\uparrow\rangle\langle\downarrow| + |\downarrow\rangle\langle\uparrow|,
$$
$$
\sigma_y = -i|\uparrow\rangle\langle\downarrow| + i|\downarrow\rangle\langle\uparrow|,
$$
$$
\sigma_z = |\uparrow\rangle\langle\uparrow| - |\downarrow\rangle\langle\downarrow|,
$$
with all three annihilating $|0\rangle$.

### 3.3 Relevant subspaces
The total 9D space contains several physically distinct sectors:

- **pair-occupied sector:** one excitation on each wing,
- **single-arm-loss sectors:** one side occupied, the other in `0`,
- **double-loss sector:** `|00\rangle`.

This directly supports `++`, `+0`, `0+`, `00` bookkeeping.

---

## 4) Source microphysics: bubble-kiss initialization

### 4.1 Opposite-spin pairing
A minimal odd-parity pair basis is
$$
|\uparrow\downarrow\rangle,\qquad |\downarrow\uparrow\rangle.
$$

Define the bubble-kiss source state
$$
|\Psi_K\rangle
=
\cos\alpha_K\,|\uparrow\downarrow\rangle
-
 e^{i\phi_K}\sin\alpha_K\,|\downarrow\uparrow\rangle.
$$

The simplest antisymmetric case is
$$
\alpha_K = \frac{\pi}{4},\qquad \phi_K = 0,
$$
so that
$$
|\Psi_K\rangle = \frac{|\uparrow\downarrow\rangle - |\downarrow\uparrow\rangle}{\sqrt2}.
$$

### 4.2 Source density matrix
Allowing source mixing without fitting,
$$
\rho_K(0) = (1-p_{\text{mix}}-p_{00})|\Psi_K\rangle\langle\Psi_K|
+ p_{\text{mix}}\,\rho_{\text{mix}}
+ p_{00}\,|00\rangle\langle 00|.
$$

Where:

- $p_{\text{mix}}$ is a **locked** source impurity parameter,
- $p_{00}$ is a **locked** source-pair failure probability,
- both must be fixed before any real-data evaluation.

No fitting rule: these may not be tuned to Bell outputs.

---

## 5) Coherent generator $H_{\mathrm{ent}}$

We propose the sector Hamiltonian
$$
H_{\mathrm{ent}}
=
H_{\mathrm{loc}}
+
H_{\mathrm{kiss}}
+
H_{\mathrm{plane}}
+
H_{\mathrm{shear}}.
$$

### 5.1 Local term
$$
H_{\mathrm{loc}}
=
\frac{\omega_A}{2}\,\sigma_z^{(A)}\otimes I
+
\frac{\omega_B}{2}\,I\otimes\sigma_z^{(B)}.
$$

This is a local occupied-subspace splitting term.

### 5.2 Bubble-kiss coupling term
A minimal opposite-spin-favoring interaction is
$$
H_{\mathrm{kiss}}
=
J_{xy}(\sigma_x^{(A)}\sigma_x^{(B)} + \sigma_y^{(A)}\sigma_y^{(B)})
+
J_z\,\sigma_z^{(A)}\sigma_z^{(B)}.
$$

Interpretation:

- $J_{xy}$ controls coherent spin-exchange / odd-sector mixing,
- $J_z$ controls parity-sector energetic preference.

The current scaffold already uses an `XX/YY/ZZ` pattern, but **without** explicit embedding of the vacuum/no-click sector.
This spec preserves the useful exchange structure while changing the state space.

### 5.3 Shared plane / lock-reference term
To encode a shared auxiliary-field / lock-plane reference without nonlocal signalling, use a common phase variable $\Phi_{\mathrm{LP}}$ and define
$$
H_{\mathrm{plane}}
=
\frac{g_{\mathrm{LP}}\,\Phi_{\mathrm{LP}}}{2}
\left(
\sigma_z^{(A)}\otimes I - I\otimes\sigma_z^{(B)}
\right).
$$

Interpretation:

- both wings couple to the same lock-plane reference,
- with opposite sign in the minimal odd-pair channel,
- but no direct “Alice reads Bob’s setting” term is inserted.

### 5.4 Shear / ordering term
Let the geometry provide a small local shear tensor $S$ or a reduced pair of scalars $(q_+,q_\times)$.
A minimal setting-independent transport term is
$$
H_{\mathrm{shear}}
=
\frac{\chi_+ q_+ + \chi_\times q_\times}{2}
\left(
\sigma_z^{(A)}\otimes I + I\otimes\sigma_z^{(B)}
\right).
$$

This term represents geometry-induced phase shifts caused by ordered-junction/shear effects during transport.

### 5.5 What is *not* done here
This file does **not** claim a completed derivation of
$(\omega_A,\omega_B,J_{xy},J_z,g_{\mathrm{LP}},\chi_+,\chi_\times)$
from explicit cube/plane coordinates.
That deeper derivation is still future work.

---

## 6) Dissipator $\mathcal D_{\mathrm{ent}}$

The deterministic unified-equation form is
$$
\frac{d\rho}{d\lambda}
=
-i[H_{\mathrm{ent}}(\lambda),\rho]
+
\mathcal D_{\mathrm{ent}}[\rho].
$$

### 6.1 Single-arm transport loss
To represent one side arriving while the other is lost, define jump operators
$$
L_{A,\uparrow} = |0\rangle_A\langle \uparrow| \otimes I_B,
\qquad
L_{A,\downarrow} = |0\rangle_A\langle \downarrow| \otimes I_B,
$$
$$
L_{B,\uparrow} = I_A \otimes |0\rangle_B\langle \uparrow|,
\qquad
L_{B,\downarrow} = I_A \otimes |0\rangle_B\langle \downarrow|.
$$

Then
$$
\mathcal D_{\mathrm{loss}}[\rho]
=
\sum_{r\in\{A\uparrow,A\downarrow,B\uparrow,B\downarrow\}}
\gamma_r
\Bigl(L_r\rho L_r^\dagger - \tfrac12\{L_r^\dagger L_r,\rho\}\Bigr).
$$

This is the key mechanism that generates `+0`, `0+`, and `00` from the dynamics itself.

### 6.2 Common lock-plane dephasing
A minimal common-mode dephasing operator is
$$
L_{\mathrm{com}} = \sigma_z^{(A)}\otimes I + I\otimes\sigma_z^{(B)}.
$$

Then
$$
\mathcal D_{\mathrm{com}}[\rho]
=
\gamma_{\mathrm{com}}
\Bigl(L_{\mathrm{com}}\rho L_{\mathrm{com}}^\dagger - \tfrac12\{L_{\mathrm{com}}^\dagger L_{\mathrm{com}},\rho\}\Bigr).
$$

Interpretation: shared lock-plane jitter / common reference decoherence.

### 6.3 Optional pair-collapse loss
If the source/transport can fail jointly, define
$$
L_{\mathrm{pair}} = |00\rangle\langle \Psi_K|,
$$
with rate $\gamma_{\mathrm{pair}}\ge 0$.

This is optional and should only be kept if a geometry argument supports it.

### 6.4 Full dissipator
$$
\mathcal D_{\mathrm{ent}} = \mathcal D_{\mathrm{loss}} + \mathcal D_{\mathrm{com}} + \mathcal D_{\mathrm{pair}}\quad(\text{optional}).
$$

---

## 7) Measurement map

### 7.1 Local analyzer basis
For each setting $x\in\{a,a'\}$ on Alice and $y\in\{b,b'\}$ on Bob define a unit vector
$$
\mathbf n(\theta,\phi)
=
(\sin\theta\cos\phi,\ \sin\theta\sin\phi,\ \cos\theta).
$$

On the occupied subspace define
$$
\Pi_{+,n} = \frac12(I_{\mathrm{occ}} + \mathbf n\cdot\boldsymbol\sigma),
\qquad
\Pi_{-,n} = \frac12(I_{\mathrm{occ}} - \mathbf n\cdot\boldsymbol\sigma).
$$

### 7.2 Shear-corrected local orientation
If the geometry produces local analyzer corrections $(\delta\theta,\delta\phi)$ from shear/ordering, use
$$
\theta_{\mathrm{eff}} = \theta_{\mathrm{nom}} + \delta\theta,
\qquad
\phi_{\mathrm{eff}} = \phi_{\mathrm{nom}} + \delta\phi.
$$

This is where shear influences the readout axis, not Alice/Bob communication.

### 7.3 Local instrument operators
With optional detector efficiency $\eta_x$ for Alice and $\eta_y$ for Bob:
$$
M^A_{x,+} = \eta_x\,\Pi^A_{+,x},
\qquad
M^A_{x,-} = \eta_x\,\Pi^A_{-,x},
$$
$$
M^A_{x,0} = |0\rangle_A\langle 0| + (1-\eta_x)P^{(A)}_{\mathrm{occ}}.
$$

Similarly for Bob.

Important: if detector calibration is unavailable, set
$$
\eta_x = \eta_y = 1,
$$
and let the no-click structure come from the dynamical `|0\rangle` sector.
This is cleaner than hiding no-click inside an arbitrary efficiency template.

### 7.4 Joint probabilities
For outcomes $\mu,\nu\in\{+, -, 0\}$,
$$
P(\mu,\nu|x,y) = \operatorname{Tr}\Big[(M^A_{x,\mu}\otimes M^B_{y,\nu})\,\rho^{\mathrm{out}}_{xy}\Big].
$$

### 7.5 Primary Bell observable
The `J`-first model output is
$$
J^{(p)}_{\mathrm{model}}
=
P(++|ab) - P(+0|ab') - P(0+|a'b) - P(++|a'b').
$$

For observed valid-setting trial counts $(N_{ab},N_{ab'},N_{a'b},N_{a'b'})$:
$$
J_{\mathrm{model}}
=
N_{ab}P(++|ab)
-
N_{ab'}P(+0|ab')
-
N_{a'b}P(0+|a'b)
-
N_{a'b'}P(++|a'b').
$$

### 7.6 Secondary CHSH observable
For the occupied coincidence sector define
$$
E_{xy}^{\mathrm{cond}}
=
\frac{P(++|xy)+P(--|xy)-P(+-|xy)-P(-+|xy)}
{P(++|xy)+P(--|xy)+P(+-|xy)+P(-+|xy)}.
$$

Then
$$
S_{\mathrm{model}}
=
E_{ab}^{\mathrm{cond}} + E_{ab'}^{\mathrm{cond}} + E_{a'b}^{\mathrm{cond}} - E_{a'b'}^{\mathrm{cond}}.
$$

This makes CHSH explicitly secondary and conditional on coincident occupied detections.

---

## 8) Hook into the unified equation

The sector-agnostic paper contract is:
$$
\frac{d\rho}{d\lambda}
=
-i\bigl[H_{\mathrm{vac}} + \sum_s H_s,\rho\bigr]
+
\sum_s \mathcal D_s[\rho].
$$

This entanglement specification hooks into that contract by taking
$$
H_s \to H_{\mathrm{ent}},
\qquad
\mathcal D_s \to \mathcal D_{\mathrm{ent}}.
$$

The Bell measurement map is then a **sector-level observable map**, applied after evolution.

### 8.1 Important honesty note
This is a **mathematical hook check**, not yet a repository-level code hook verification, because `unified_gksl.py` was not uploaded in the current conversation.

So the following is justified:

- **Mathematically compatible with the unified-equation contract:** yes.
- **Verified against the current implementation of `UnifiedGKSL`:** not yet.

---

## 9) Why this is more faithful than the current Bell scaffold

### 9.1 Current scaffold limitation
The current uploaded Bell model uses a 4D two-qubit state plus a detector-efficiency complement map.
That can compute `J`, but the no-click structure is not represented as a true transport/loss sector of the state.

### 9.2 New structure
This full-reset spec changes that by:

1. putting no-click into the Hilbert space,
2. generating single-arm loss with explicit jump operators,
3. keeping CHSH secondary,
4. making `J` the first-class observable,
5. separating source microphysics from readout.

### 9.3 Falsification consequence
If this 9D microphysics still cannot generate the right `J` direction on real data under locked parameters, that is a cleaner falsification than a qubit+POVM failure.

---

## 10) Real-data discipline

1. No fitting to observed `J`.
2. No fitting to observed `S`.
3. No run-seeded memory templates.
4. No slot-seeded Bell provider.
5. The forward model must output model-side probabilities before comparison with observed Bell summaries.
6. Only after the locked model exists may it be evaluated on real NIST branches.

---

## 11) Minimal implementation requirements

A runner implementing this spec must expose at least:

```python
compute_entanglement_bell_probabilities(run_ctx: dict, params: dict) -> dict
```

Required output fields:

```python
{
  "P_pp": {"00": ..., "01": ..., "10": ..., "11": ...},
  "P_pm": {"00": ..., "01": ..., "10": ..., "11": ...},
  "P_mp": {"00": ..., "01": ..., "10": ..., "11": ...},
  "P_mm": {"00": ..., "01": ..., "10": ..., "11": ...},
  "P_p0": {"00": ..., "01": ..., "10": ..., "11": ...},
  "P_0p": {"00": ..., "01": ..., "10": ..., "11": ...},
  "P_00": {"00": ..., "01": ..., "10": ..., "11": ...},
  "J_model_prob": ...,
  "J_model_count": ...,
  "S_model_cond": ...,
  "__state_audit__": {...},
  "__telemetry__": {...}
}
```

---

## 12) Bottom line

The main mathematical decision of this full reset is:

> **Bell no-click events must be represented as a real local physical sector of the state, not only as a detector complement on a qubit state.**

That is the cleanest model-faithful correction to the current entanglement scaffold.
