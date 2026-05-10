# entanglement_fullreset_dynamic_timing_spec_v2_DROPIN

## 0) Scope

This file upgrades the previous full-reset entanglement microphysics spec by adding an explicit **physical evolution variable** and an explicit **coincidence-window timing map**.

This is a falsification-first specification.
It is **not** a claim that the mechanism is correct.
It is a claim that a model-faithful Bell build should not hide the timing structure.

---

## 1) Facts vs assumptions

### 1.1 Facts from the uploaded repo artefacts

The uploaded Bell v1 scaffold is dynamic in an abstract event variable, but it does **not** close the entanglement sector in a model-faithful way because:

- it uses a 2-qubit state rather than an explicit local no-click sector,
- its no-click map is mainly a detector-efficiency complement on a qubit space,
- its evolution variable is a dimensionless internal coordinate rather than an explicit physical time,
- and the currently uploaded `unified_gksl.py` is a 2×2 two-flavor wrapper, so it is **not** an honest code-level host for the 9×9 entanglement sector as-is.

### 1.2 Assumption block for the new entanglement build

The following are **model assumptions**, not established facts:

1. the bubble-kiss source creates an odd-pair dominated state;
2. both wings initially share a common auxiliary-field / lock-plane reference;
3. shared coupling weakens once the first arm reaches its analyzer/detector;
4. local transport loss acts only while a wing is still in flight;
5. coincidence classification is controlled by a physical gate window and timing jitter.

These assumptions are explicit because hidden assumptions are exactly what we are trying to avoid.

---

## 2) State space

Keep the local 3-level basis

\[
\mathcal H_{\text{local}} = \operatorname{span}\{|0\rangle, |\uparrow\rangle, |\downarrow\rangle\},
\]

with total pair state

\[
\mathcal H = \mathcal H_A \otimes \mathcal H_B, \qquad \dim \mathcal H = 9.
\]

This is required so that `+0`, `0+`, and `00` can arise from state dynamics rather than from a qubit wrapper trick.

---

## 3) Physical evolution variable

### 3.1 Replace abstract event coordinate by time

The evolution variable for the dynamic entanglement build is the physical propagation / interaction time

\[
t \in [t_0, t_{\rm read}].
\]

The Bell-sector master equation becomes

\[
\frac{d\rho}{dt}
=
-i[H_{\rm ent}(t), \rho]
+
\mathcal D_t[\rho].
\]

This is a structural requirement.
If the model is supposed to simulate real experiments, the timing variable must be explicit.

### 3.2 Arrival times

For each event or event-class define

- source emission time: \(t_0\),
- Alice arrival time: \(t_A\),
- Bob arrival time: \(t_B\),
- early arrival: \(t_{\rm early}=\min(t_A,t_B)\),
- late arrival: \(t_{\rm late}=\max(t_A,t_B)\),
- mismatch: \(\Delta t = t_A - t_B\).

The minimal readout horizon is

\[
t_{\rm read} = t_{\rm late}.
\]

An optional fixed post-readout pad may be added, but it must be declared.

### 3.3 Allowed timing inputs

The model may use **real-data-side** timing metadata such as:

- per-run or per-window arrival summaries,
- per-setting coincidence-gap metadata,
- declared detector gate half-width,
- declared detector timing jitter,
- declared arm lengths / delays / propagation velocities.

The model may **not** back-solve timing parameters from observed Bell outcomes.

---

## 4) Time-dependent transport weights

Define arm-flight indicators

\[
w_A(t) = \mathbf 1[t < t_A], \qquad w_B(t) = \mathbf 1[t < t_B].
\]

These encode that transport-only effects on arm \(A\) or \(B\) should switch off once that arm has arrived.

Define a shared-reference weight

\[
w_{\rm sh}(t) =
\begin{cases}
1, & t \le t_{\rm early}, \\
\exp\!\left[-\dfrac{t-t_{\rm early}}{\tau_{\rm detach}}\right], & t_{\rm early} < t < t_{\rm late}, \\
0, & t \ge t_{\rm late},
\end{cases}
\]

where \(\tau_{\rm detach}\) is a locked transport-detach time.

Interpretation:

- before the first arrival, both wings still share the common transport/lock structure;
- after the first arrival, the shared channel can only persist as a decaying remnant;
- after the second arrival, transport evolution is over.

This is an explicit modeling assumption.

---

## 5) Time-dependent Hamiltonian

Decompose

\[
H_{\rm ent}(t) = H_{\rm loc}(t) + H_{\rm kiss}(t) + H_{\rm plane}(t) + H_{\rm shear}(t).
\]

### 5.1 Local transport terms

Write

\[
H_{\rm loc}(t)
=
\frac{\omega_A}{2} w_A(t)\, \sigma_z^{(A)}\otimes I
+
\frac{\omega_B}{2} w_B(t)\, I\otimes \sigma_z^{(B)}.
\]

So local precession is active only while the corresponding wing is still in flight.

### 5.2 Bubble-kiss exchange term

\[
H_{\rm kiss}(t)
=
 w_{\rm sh}(t)
\left[
J_{xy}(\sigma_x^{(A)}\sigma_x^{(B)} + \sigma_y^{(A)}\sigma_y^{(B)})
+ J_z\,\sigma_z^{(A)}\sigma_z^{(B)}
\right].
\]

### 5.3 Shared lock-plane term

\[
H_{\rm plane}(t)
=
\frac{g_{\rm LP}\,\Phi_{\rm LP}}{2}
\, w_{\rm sh}(t)
\left(\sigma_z^{(A)}\otimes I - I\otimes\sigma_z^{(B)}\right).
\]

This is a shared reference term, not a signalling term.

### 5.4 Shear term

Let geometry provide locked scalars \((q_+,q_\times)\), and define a scalar

\[
Q_{\rm sh}=\chi_+ q_+ + \chi_\times q_\times.
\]

Then use arm-resolved transport contributions

\[
H_{\rm shear}(t)
=
\frac{Q_{\rm sh}}{2}
\left[
 w_A(t)\,\sigma_z^{(A)}\otimes I
+
 w_B(t)\,I\otimes\sigma_z^{(B)}
\right].
\]

This keeps shear as a transport effect rather than as a post-detection effect.

---

## 6) Time-dependent dissipator

Use

\[
\mathcal D_t[\rho]
=
\sum_k \gamma_k(t)
\left(
L_k \rho L_k^\dagger - \frac12\{L_k^\dagger L_k,\rho\}
\right).
\]

### 6.1 Local transport loss

For arm-resolved losses:

\[
\gamma_{A,\uparrow}(t)=\gamma_{A,\uparrow}^{(0)} w_A(t),
\qquad
\gamma_{A,\downarrow}(t)=\gamma_{A,\downarrow}^{(0)} w_A(t),
\]
\[
\gamma_{B,\uparrow}(t)=\gamma_{B,\uparrow}^{(0)} w_B(t),
\qquad
\gamma_{B,\downarrow}(t)=\gamma_{B,\downarrow}^{(0)} w_B(t).
\]

So a wing stops suffering transport loss after arrival.

### 6.2 Common-memory / shared-plane decay

\[
\gamma_{\rm common}(t) = \gamma_{\rm common}^{(0)} w_{\rm sh}(t).
\]

### 6.3 Optional pair-collapse channel

\[
\gamma_{\rm pair}(t) = \gamma_{\rm pair}^{(0)} w_{\rm sh}(t).
\]

This represents a pair-to-vacuum or pair-destruction leakage that is only meaningful while the shared pair channel is still active.

---

## 7) Coincidence timing map

The Bell event classification cannot ignore timing.
Even if the quantum state predicts two local clicks, the event may fail the coincidence gate.

### 7.1 Gate half-width

Define a declared coincidence half-width

\[
W_{1/2} > 0.
\]

The hard gate accepts the event as a coincidence if

\[
|\Delta t| \le W_{1/2}.
\]

### 7.2 Jitter-smeared acceptance

If the timing readout has Gaussian jitter \(\sigma_t\), define the acceptance probability

\[
G(\Delta t; W_{1/2},\sigma_t)
=
\Pr\big(|\Delta t + \epsilon| \le W_{1/2}\big),
\qquad
\epsilon \sim \mathcal N(0,\sigma_t^2).
\]

Equivalently,

\[
G
=
\Phi\!\left(\frac{W_{1/2}-\Delta t}{\sigma_t}\right)
-
\Phi\!\left(\frac{-W_{1/2}-\Delta t}{\sigma_t}\right),
\]

where \(\Phi\) is the standard normal CDF.

Hard-gate limit:

\[
\sigma_t \to 0
\quad\Rightarrow\quad
G = \mathbf 1[|\Delta t|\le W_{1/2}].
\]

### 7.3 Early-side spill rule

When a two-click event fails the coincidence gate, it should not remain a coincidence.
A minimal explicit bookkeeping rule is:

- if Alice is earlier, missed coincidences spill into Alice-single channels;
- if Bob is earlier, missed coincidences spill into Bob-single channels;
- if simultaneous, split 50/50.

Define spill fractions

\[
s_A =
\begin{cases}
1, & t_A < t_B,\\
1/2, & t_A=t_B,\\
0, & t_A>t_B,
\end{cases}
\qquad
s_B = 1-s_A.
\]

This is a modeling assumption and must remain explicit.

---

## 8) Observed Bell probabilities after timing gate

Let base probabilities from the quantum instrument be

\[
P_{\rm base}(\mu,\nu|x,y), \qquad \mu,\nu\in\{+, -, 0\}.
\]

Then the **accepted coincidence** channels are

\[
P_{\rm obs}(++,xy) = G\,P_{\rm base}(++,xy),
\]
\[
P_{\rm obs}(+-,xy) = G\,P_{\rm base}(+-,xy),
\]
\[
P_{\rm obs}(-+,xy) = G\,P_{\rm base}(-+,xy),
\]
\[
P_{\rm obs}(--,xy) = G\,P_{\rm base}(--,xy).
\]

Singles absorb the missed two-click mass:

\[
P_{\rm obs}(+0,xy)
=
P_{\rm base}(+0,xy)
+
s_A(1-G)\big[P_{\rm base}(++,xy)+P_{\rm base}(+-,xy)\big],
\]

\[
P_{\rm obs}(-0,xy)
=
P_{\rm base}(-0,xy)
+
s_A(1-G)\big[P_{\rm base}(-+,xy)+P_{\rm base}(--,xy)\big],
\]

\[
P_{\rm obs}(0+,xy)
=
P_{\rm base}(0+,xy)
+
s_B(1-G)\big[P_{\rm base}(++,xy)+P_{\rm base}(-+,xy)\big],
\]

\[
P_{\rm obs}(0-,xy)
=
P_{\rm base}(0-,xy)
+
s_B(1-G)\big[P_{\rm base}(+-,xy)+P_{\rm base}(--,xy)\big].
\]

The genuine double-no-click channel stays

\[
P_{\rm obs}(00,xy)=P_{\rm base}(00,xy).
\]

This bookkeeping preserves total probability.

---

## 9) Bell statistics with timing

The timing-aware primary observable becomes

\[
J_{\rm model}^{(p)}
=
P_{\rm obs}(++|ab)
-
P_{\rm obs}(+0|ab')
-
P_{\rm obs}(0+|a'b)
-
P_{\rm obs}(++|a'b').
\]

The count-level statistic remains

\[
J_{\rm model}
=
N_{ab}P_{\rm obs}(++|ab)
-
N_{ab'}P_{\rm obs}(+0|ab')
-
N_{a'b}P_{\rm obs}(0+|a'b)
-
N_{a'b'}P_{\rm obs}(++|a'b').
\]

For CHSH consistency, use the **accepted coincidence** outcomes only:

\[
E^{\rm cond}_{xy}
=
\frac{P_{\rm obs}(++,xy)+P_{\rm obs}(--,xy)-P_{\rm obs}(+-,xy)-P_{\rm obs}(-+,xy)}
{P_{\rm obs}(++,xy)+P_{\rm obs}(--,xy)+P_{\rm obs}(+-,xy)+P_{\rm obs}(-+,xy)}.
\]

---

## 10) Required runner-side timing inputs

The runner should support either:

### 10.1 Direct timing inputs

- `t_emit_s`
- `t_arrive_a_s`
- `t_arrive_b_s`
- `gate_half_width_s`
- `jitter_sigma_s`

### 10.2 Derived timing inputs

or derivation from

- `arm_a_length_m`, `arm_b_length_m`
- `v_a_mps`, `v_b_mps`
- `arm_a_delay_s`, `arm_b_delay_s`
- `source_t0_s`
- `gate_half_width_s` or `gate_width_s`
- `jitter_sigma_s`

Per-setting overrides are allowed, but they must come from declared metadata, not from Bell-target back-solving.

---

## 11) What this spec does and does not fix

### 11.1 What it fixes

It removes the hidden omission of real timing physics from the Bell forward model.
In particular, it forces the model to expose:

- physical evolution time,
- arm-specific arrival times,
- shared transport interval,
- gate-window classification,
- jitter-smearing,
- and spill bookkeeping from missed coincidences into singles.

### 11.2 What it still does not prove

It still does **not** prove that the chosen microphysics is true.
It only gives a cleaner falsifiable target.

### 11.3 Unified-equation boundary

The uploaded `unified_gksl.py` remains 2×2/two-flavor-specific.
Therefore this dynamic 9×9 Bell build can only be said to match the **conceptual GKSL contract**, not the current code-level unified host.
