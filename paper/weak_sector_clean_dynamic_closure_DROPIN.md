### 5.1.X Weak sector: clean dynamic closure from edge transport

This subsection records the current **clean no-fit weak-sector closure**. Its purpose is to replace a purely effective geometric perturbation by a forward chain in which the weak-sector generator is built from a reduced substrate dynamics. The intended chain is
$$
\text{substrate microphysics}
\;\longrightarrow\;
\text{edge-resolved transport}
\;\longrightarrow\;
\{\Delta,\Omega,\Lambda,\phi_{\mathrm{gate}}\}
\;\longrightarrow\;
H_{\mathrm{geo}},\ \gamma_3,\ \gamma_8,\ \mathcal A
\;\longrightarrow\;
\rho_{\mathrm w}(L,E)
\;\longrightarrow\;
P_{\alpha\to\beta}(L,E).
$$
The present section refers only to the **clean** path:

- no channel-specific branch engineering,
- no score-conditioned observable remapping,
- no data-derived observable profiles.

The remaining external ambiguity is now predominantly on the **MINOS rate-data side**, not in the reduced weak mathematics itself.

#### 5.1.X.1 Linearized microscopic substrate generator

Let
$$
X(L)=\{q_i,b_{i\mu},x_{ia},y_{ij,mn},\phi_c,\tau_c,\kappa_c\}
$$
denote the ordered substrate state along the propagation coordinate. Expanding around a background trajectory $X_\star(L)$,
$$
X(L)=X_\star(L)+\delta X(L),
$$
the substrate Hamiltonian is linearized as
$$
H_{\mathrm{sub}}[X_\star+\delta X]
=
H_\star
+
\frac12\,\delta X^{\mathsf T}K(L)\,\delta X
+
\mathcal O(\delta X^3),
$$
with quadratic kernel
$$
K_{AB}(L)
=
\left.
\frac{\partial^2 H_{\mathrm{sub}}}{\partial X_A\partial X_B}
\right|_{X_\star(L)}.
$$
The damped microscopic generator is
$$
\mathcal L(L)=J\,K(L)-\Gamma,
$$
where $J$ is the symplectic structure and $\Gamma$ collects microscopic damping.

The exact resolvent is
$$
\mathcal R(z;L)=\bigl(z\mathbf 1-\mathcal L(L)\bigr)^{-1},
\qquad
z=i\omega(E)+0^+.
$$
This is the common starting point for all weak-sector reduced objects.

#### 5.1.X.2 Exact edge reduction and weak transport subspace

Let $P_E$ project to the edge-thread sector and $Q_E=\mathbf 1-P_E$ to the complement. The exact edge-resolved resolvent is the Schur complement
$$
\mathcal R_E(z;L)
=
\Bigl[
z\mathbf 1_E
-
\mathcal L_{EE}(L)
-
\Sigma_E(z;L)
\Bigr]^{-1},
$$
with edge self-energy
$$
\Sigma_E(z;L)
=
\mathcal L_{EQ}(L)\,
\bigl(z\mathbf 1_Q-\mathcal L_{QQ}(L)\bigr)^{-1}
\mathcal L_{QE}(L).
$$
Thus relay, bubble, and plane/order sectors enter the weak branch through the exact edge self-energy rather than through an external effective phase insertion.

Define the positive Hermitian edge coherence matrix
$$
C_E(L,E)=\mathcal R_E^\dagger(z;L)\,\mathcal R_E(z;L).
$$
The three weak collective modes are the top three eigenvectors,
$$
C_E(L,E)\,|n(L,E)\rangle
=
\sigma_n^2(L,E)\,|n(L,E)\rangle,
\qquad n=1,2,3,
$$
continued along $L$ by maximal-overlap continuity. The weak projector is then
$$
P_{\mathrm w}(L,E)=\sum_{n=1}^3 |n(L,E)\rangle\langle n(L,E)|.
$$
So the weak $3\times 3$ space is not postulated by hand; it is the dominant three-mode edge-transport subspace of the microscopic dynamics.

#### 5.1.X.3 Moving-basis connection and gauge fixing

Because the weak basis varies with $(L,E)$, the reduced generator carries the connection
$$
\mathcal A_{\alpha\beta}(L,E)
=
i\langle \alpha(L,E)|\partial_L\beta(L,E)\rangle.
$$
To remove phase ambiguity, we impose the parallel-transport gauge
$$
\langle n|\partial_L n\rangle=0,
$$
and fix the residual phase by requiring
$$
\langle n(L+\Delta L)|n(L)\rangle\in\mathbb R_{>0}.
$$
This makes $\mathcal A(L,E)$ operational rather than purely formal.

#### 5.1.X.4 Exact weak observables

The primitive weak observables are extracted mode-by-mode from the same resolvent reduction.

First define the mode-resolved edge and bulk-conditioned amplitudes
$$
\mathcal A_E^{(n)}(L,E)
=
\langle n|\mathcal R_E(z;L)|n\rangle,
$$
$$
\mathcal A_B^{(n)}(L,E)
=
\langle n|P_E\,\mathcal R(z;L)\,P_B\,\mathcal R(z;L)\,P_E|n\rangle.
$$
The corresponding group delays are
$$
T_E^{(n)}=\partial_\omega \arg \mathcal A_E^{(n)},
\qquad
T_B^{(n)}=\partial_\omega \arg \mathcal A_B^{(n)},
$$
so the exact timing mismatch is
$$
\Delta_n(L,E)=T_B^{(n)}(L,E)-T_E^{(n)}(L,E).
$$

For each oriented loop $\ell$ in the edge transport graph, let
$$
U_e(L,E)=\Pi_e\,\mathcal R_E(z;L)\,\Pi_e,
\qquad
W_\ell(L,E)=\prod_{e\in \ell}U_e(L,E),
$$
and define the loop holonomy
$$
\Omega_\ell(L,E)=\mathrm{Im}\,\log\det W_\ell(L,E).
$$
Its even and odd parts are
$$
\Omega_\ell^{\mathrm{even}}
=
\frac12(\Omega_\ell+\Omega_{\bar\ell}),
\qquad
\Omega_\ell^{\mathrm{odd}}
=
\frac12(\Omega_\ell-\Omega_{\bar\ell}).
$$
Mode-resolved holonomies are obtained by loop-localization weights:
$$
\Omega_n^{\mathrm{even/odd}}(L,E)
=
\sum_\ell w_{\ell n}(L,E)\,
\Omega_\ell^{\mathrm{even/odd}}(L,E).
$$

The lock mismatch is defined from the linearized lock operator $\widehat\Lambda(L)$:
$$
\Lambda_n(L,E)
=
\langle n(L,E)|\widehat\Lambda(L)|n(L,E)\rangle.
$$
Similarly, the gate phase is the projected TT2/plane-gate operator,
$$
\phi_{\mathrm{gate},n}(L,E)
=
\langle n(L,E)|\widehat\Phi_{\mathrm{gate}}(L)|n(L,E)\rangle.
$$

These four quantities,
$$
\{\Delta_n,\Omega_n,\Lambda_n,\phi_{\mathrm{gate},n}\},
$$
are the exact reduced weak observables entering the clean bridge.

#### 5.1.X.5 Appearance-active and disappearance-active transport

Appearance and disappearance do not probe the same transport object.

For appearance, the relevant structure is conversion overlap. For disappearance, the relevant structure is same-branch return. Accordingly, the clean weak chain uses two active-band transport objects built from the same microscopic reduction.

For disappearance, define the atmospheric phase
$$
\Phi_{31}(L,E)=\frac{1.267\,\Delta m_{31}^2\,L}{E},
$$
and center the first survival-active band at
$$
E_{\mathrm{act}}^{(\mathrm{dis})}(L)
=
\frac{2\times 1.267\,\Delta m_{31}^2\,L}{\pi}.
$$
With active-band envelope
$$
W_{\mathrm{act}}^{(\mathrm{dis})}(E;L)
=
\exp\!\left[
-\frac{(E-E_{\mathrm{act}}^{(\mathrm{dis})}(L))^2}
{2\,\sigma_{\mathrm{act,dis}}^2(L)}
\right],
$$
the same-branch return operator is
$$
\mathcal T_{\mathrm{ret}}(z;L)
=
P_{\mathrm w}\,
\mathcal R_E(z;L)\,
\Pi_{\mathrm{ret}}(L)\,
\mathcal R_E(z;L)\,
P_{\mathrm w},
$$
where $\Pi_{\mathrm{ret}}$ is the return selector in the weak edge subspace. The disappearance coherence matrix is then
$$
C_{\mathrm{dis}}(L,E)
=
W_{\mathrm{act}}^{(\mathrm{dis})}(E;L)\,
\mathcal T_{\mathrm{ret}}^\dagger(z;L)\,
\mathcal T_{\mathrm{ret}}(z;L).
$$
Its eigenvectors define survival-weighted representatives of the weak subspace and determine the disappearance contribution to coherent and dissipative geometry.

In practice, this distinction was crucial: the clean weak path became stable only after the disappearance branch was re-derived from a return-conditioned active-band kernel rather than from a generic dephasing proxy.

#### 5.1.X.5a Strict cycle-return closure

The previous construction is already operational, but the strictest theorem-level closure replaces the operational return selector by a full cycle-transfer object derived from the linearized microscopic generator itself.

Let the phase-space generator built from the quadratic kernel be
$$
\mathcal G(L,E)=
\begin{pmatrix}
0 & \mathbf 1 & 0 & 0\\
-M_E^{-1}K_{EE} & -M_E^{-1}(\Gamma_E+B_E) & -M_E^{-1}K_{EQ} & 0\\
0 & 0 & 0 & \mathbf 1\\
-M_Q^{-1}K_{QE} & 0 & -M_Q^{-1}K_{QQ} & -M_Q^{-1}(\Gamma_Q+B_Q)
\end{pmatrix}.
$$
Define the microscopic cycle time by the atmospheric-scale transport clock
$$
T_{\mathrm{cyc}}(L,E)=\frac{2\pi}{\Phi_{31}(L,E)}.
$$
The exact one-cycle transfer is then
$$
\mathcal U_{\mathrm{cyc}}(L,E)=\exp\!\bigl(\mathcal G(L,E)\,T_{\mathrm{cyc}}(L,E)\bigr).
$$
Restricting to the edge block gives the edge cycle operator
$$
U_{\mathrm{cyc},E}(L,E)=P_E\,\mathcal U_{\mathrm{cyc}}(L,E)\,P_E.
$$
The strict same-branch return selector is
$$
\Pi_{\mathrm{ret}}^{\mathrm{strict}}(L,E)
=
\sum_{a\in E}
\Pi_a\,U_{\mathrm{cyc},E}(L,E)\,\Pi_a.
$$
Accordingly, the strict disappearance return kernel is
$$
\mathcal T_{\mathrm{ret}}^{\mathrm{strict}}(z;L,E)
=
P_{\mathrm w}\,
\mathcal R_E(z;L)\,
\Pi_{\mathrm{ret}}^{\mathrm{strict}}(L,E)\,
\mathcal R_E(z;L)\,
P_{\mathrm w},
$$
and the corresponding strict disappearance coherence matrix is
$$
C_{\mathrm{dis}}^{\mathrm{strict}}(L,E)
=
W_{\mathrm{act}}^{(\mathrm{dis})}(E;L)\,
\bigl(\mathcal T_{\mathrm{ret}}^{\mathrm{strict}}\bigr)^\dagger
\mathcal T_{\mathrm{ret}}^{\mathrm{strict}}.
$$
This is the mathematically closed cycle-return object. In the current code path the operational selector is retained as the stable default, but the strict cycle-return form is the maximal weak mathematical closure.

#### 5.1.X.6 Reduced geometric Hamiltonian

The geometric weak Hamiltonian is the projection of the substrate geometric response into the moving weak subspace:
$$
H_{\mathrm{geo}}(L,E)
=
P_{\mathrm w}(L,E)\,\delta \widehat H_{\mathrm{sub}}(L,E)\,P_{\mathrm w}^\dagger(L,E).
$$
Equivalently, in the weak basis,
$$
\bigl(H_{\mathrm{geo}}\bigr)_{\alpha\beta}(L,E)
=
\sum_i
\langle \alpha(L,E)|\widehat G_i(L,E)|\beta(L,E)\rangle.
$$

The minimal Hermitian $3\times 3$ form is
$$
H_{\mathrm{geo}}=
\begin{pmatrix}
\varepsilon_e & \Xi_{e\mu} & \Xi_{e\tau}\\
\Xi_{e\mu}^\ast & \varepsilon_\mu & \Xi_{\mu\tau}\\
\Xi_{e\tau}^\ast & \Xi_{\mu\tau}^\ast & \varepsilon_\tau
\end{pmatrix},
$$
with trace removed. In SU(3) language,
$$
H_{\mathrm{geo}}=\sum_{a=1}^{8}h_a\,\lambda_a,
$$
where:

- $h_1,h_4,h_6$ encode CP-even coherent mixing,
- $h_2,h_5,h_7$ encode oriented CP-odd holonomy content,
- $h_3,h_8$ encode diagonal geometric splitting.

The clean completion removes ad hoc coefficient functions by deriving the weak response matrices from projected self-energy variations of the exact edge reduction.

#### 5.1.X.7 Dissipation: minimal GKSL core

Exact reduction yields a memory kernel, but the current clean implementation keeps the short-memory limit. The reduced weak equation is
$$
\frac{d\rho_{\mathrm w}}{dL}
=
-\frac{i}{c}
\bigl[
H_{\mathrm{vac}}
+
H_{\mathrm{mat}}
+
H_{\mathrm{geo}}
-\mathcal A,
\rho_{\mathrm w}
\bigr]
+
\frac{1}{c}
\left(
\gamma_3\,\mathcal D[\lambda_3]
+
\gamma_8\,\mathcal D[\lambda_8]
\right)\rho_{\mathrm w}.
$$
The clean closure rule is:

- means of the reduced timing/lock observables feed $H_{\mathrm{geo}}$,
- unresolved active-band covariance feeds $\gamma_3,\gamma_8$,
- CP-odd holonomy enters coherent off-diagonal imaginary parts,
- TT2/gate phases enter coherent phase structure, not direct noise.

The earlier single-energy disappearance shortcut has now been replaced by active-band covariance averaging, so the disappearance decoherence root is mathematically closer to the derived form.

#### 5.1.X.7a Exact non-Markovian reduced equation

The GKSL equation above is the clean short-memory implementation. The theorem-level weak closure is the exact non-Markovian reduced equation
$$
\frac{d\rho_{\mathrm w}}{dL}
=
-\frac{i}{c}
\bigl[
H_{\mathrm{vac}}
+
H_{\mathrm{mat}}
+
H_{\mathrm{geo}}
-\mathcal A,
\rho_{\mathrm w}
\bigr]
+
\int_0^L
\mathcal K(L-L';E)\,
\rho_{\mathrm w}(L',E)\,
dL',
$$
with memory kernel
$$
\mathcal K(\Delta L;E)
=
\mathrm{Tr}_{\mathrm{env}}
\Bigl[
\mathcal L_{wQ}\,
e^{\Delta L\,\mathcal L_{QQ}}\,
\mathcal L_{Qw}\,(\cdot)
\Bigr]_{\mathrm{c}}.
$$
Here $\mathcal L_{wQ}$ and $\mathcal L_{Qw}$ are the weak-environment couplings induced by the microscopic block decomposition, and the subscript ${\mathrm c}$ denotes the connected part after subtraction of reducible pieces. The short-memory limit of this exact kernel yields the implemented $\gamma_3,\gamma_8$ GKSL form.

Thus the clean weak branch now has two mathematically explicit levels:

- the exact non-Markovian theorem-level closure,
- the short-memory GKSL reduction used in the current forward runner.

#### 5.1.X.8 Event-rate map and benchmark definition

The flavor probabilities are
$$
P_{\alpha\to\beta}(L,E)
=
\mathrm{Tr}\!\left[\Pi_\beta\,\rho_{\mathrm w}(L,E)\right].
$$
These are then passed to the experiment response layer to form binned predictions. The current paper-facing weak scorer is
$$
\mathrm{TOTAL\ SCORE}
=
d\chi^2_{\mathrm{NOvA}}
+
d\chi^2_{\mathrm{MINOS}}
-
\mathrm{T2K\ penalty}.
$$
Therefore:

- MINOS cannot be dropped without changing the benchmark,
- a NOvA-only or NOvA+T2K test is auxiliary rather than benchmark-equivalent.

#### 5.1.X.9 Current strict-cycle benchmark status

Once the weaker return-selection fallbacks are removed and the clean runner is forced onto the strict cycle-return path, the benchmark becomes materially harder. A first strict-cycle implementation over-produced same-branch survival coherence in disappearance channels, but this was then repaired by rebuilding the disappearance return selector from the raw cycle-return probability weighted by route occupancy and relock support.

The current medium-resolution strict-cycle run, using

- official NOvA release pack,
- explicit MINOS pack,
- real T2K frequentist penalty profiles,
- `--steps 12 --true_energy_substeps 3`,

The current medium-resolution strict-cycle run, after that disappearance-side repair, gives

- `dchi2_NOvA = +0.006`
- `dchi2_MINOS = +0.011`
- `T2K penalty = 0.392623`
- `TOTAL = -0.375623`

So the strict-cycle-only implementation is still **not yet benchmark-positive** at the current parameter point, but the remaining miss is no longer driven by NOvA/MINOS disappearance collapse. The earlier small positive weak scores belonged to a less strict clean transport realization and should not be read as evidence that the full strict-cycle path is already closed.

To remove the possibility that the remaining miss is caused only by carrying a historical external T2K point, the strict-cycle weak model was also checked directly on T2K-like geometry against the corresponding SM propagation at the same underlying oscillation point. The observed T2K geometry-induced deviations are only

- `T2K_app_FHC`: `ΔP = -1.18e-06`
- `T2K_app_RHC`: `ΔP = +9.52e-07`
- `T2K_dis_FHC`: `ΔP = -3.56e-07`
- `T2K_dis_RHC`: `ΔP = -2.95e-07`

So the current strict-cycle weak model is effectively **SM-flat** at T2K. In that limit, the honest internal effective T2K point is simply the current underlying weak point itself, and the same real T2K penalty `0.392623` remains. Therefore the remaining T2K miss is not a T2K-specific geometric transport failure; it is a benchmark-level parameter-point tension.

#### 5.1.X.10 What is closed and what is still open

The weak clean path now closes the following previously open mathematical steps:

1. exact edge reduction via a Schur-complement resolvent,
2. operational weak projector $P_{\mathrm w}$ from the dominant coherence modes,
3. operational moving-basis connection $\mathcal A$ with gauge fixing,
4. exact mode-resolved weak observables $\Delta,\Omega,\Lambda,\phi_{\mathrm{gate}}$,
5. projected geometric response $H_{\mathrm{geo}}$,
6. active-band disappearance kernel for survival-sensitive transport,
7. active-band covariance root for $\gamma_3,\gamma_8$,
8. strict cycle-return projector as the theorem-level return object,
9. exact non-Markovian reduced weak equation above the GKSL limit.

Accordingly, the weak-sector note now contains the strongest mathematical closure we can write in the current framework:

- exact microscopic quadratic generator,
- exact edge Schur-complement reduction,
- exact weak-mode projector,
- exact moving-basis connection,
- exact mode-resolved observables,
- exact strict cycle-return object,
- exact non-Markovian reduced equation,
- and the implemented GKSL limit used in the clean runner.

What remains open is therefore no longer the **form** of the weak closure mathematics. The remaining open loops are now:

- numerical stabilization of the strict cycle-return path,
- numerical closure of the exact non-Markovian kernel beyond the GKSL limit,
- recovery of benchmark-positive behavior on the strict-cycle path itself,
- T2K-compatible closure of the current weak parameter point,
- `MINOS experiment-native rate/background semantics`,

especially for the added multi-channel MINOS pack, where no single official machine-readable source with fully separated
$$
N_{\mathrm{obs}},\quad
N_{\mathrm{sig}}^{\mathrm{SM}},\quad
N_{\mathrm{bkg}}^{\mathrm{SM}},\quad
N_{\mathrm{noosc}}
$$
has yet been identified.

Accordingly, the present weak-sector statement should be read as follows:

- the **clean dynamic weak mathematics is now written in maximal form**,
- the implemented clean runner now uses the strict-cycle-return path as its only transport mode,
- the strict-cycle benchmark is still negative at the current parameter point, but NOvA/MINOS disappearance is no longer the dominant failure mode,
- and the remaining end-to-end ambiguity is now dominated by benchmark-level parameter-point tension plus the external MINOS rate-data closure rather than by the reduced weak equation form itself.

#### 5.1.X.11 Shared bubble-plane auxiliary extension candidate

The next mathematically honest extension should not be a weak-only bridge tweak. If additional coherent phase leverage is needed, the correct candidate is a **shared substrate auxiliary manifold**
$$
Q_{\mathrm{aux}}=(b,\phi,\tau,\kappa),
$$
combining bubble breathing, plane/gate phase, lock/order reference, and junction stiffness in a single hybrid dispersive block. The corresponding common self-energy is
$$
\Sigma_{\mathrm{aux}}(\omega;L)
=
K_{EQ}(L)\,D_{\mathrm{aux}}^{-1}(\omega;L)\,K_{QE}(L).
$$
The weak sector would then see only its projected part,
$$
\Sigma_{\mathrm w}^{(\mathrm{aux})}(L,E)
=
P_{\mathrm w}(L,E)\,\Sigma_{\mathrm{aux}}(\omega(E);L)\,P_{\mathrm w}(L,E),
$$
so the extension remains fully compatible with the clean weak reduction rather than replacing it by a sector-specific knob.

This candidate is written in full mathematical form in

- [SHARED_BUBBLE_PLANE_AUXILIARY_EXTENSION_v1.md](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/SHARED_BUBBLE_PLANE_AUXILIARY_EXTENSION_v1.md)

and should be read as a common structural extension for both weak and strong, not as a weak rescue patch.

#### 5.1.X.12 Current weak-only implementation status of the shared auxiliary candidate

The first weak-side code realization of this shared auxiliary idea was too weak to change the strict-cycle conclusion materially. However, a second dispersive realization, in which the auxiliary manifold is enlarged to
$$
Q_{\mathrm{aux}}^{(v2)}
=
(b_{\mathrm{loc}},\phi_{\mathrm{loc}},\tau_{\mathrm{loc}},\kappa_{\mathrm{loc}},
b\phi_{\mathrm{sheet}},\tau_{\mathrm{mem}}),
$$
produced a qualitatively different benchmark outcome while preserving the existing foundational validation checks.

At the current weak benchmark point, the direct strict-cycle components become:

- medium-resolution:
  - `dchi2_NOvA = +2.905`
  - `dchi2_MINOS = +0.034`
  - `T2K penalty = 0.392623`
  - reconstructed `TOTAL = +2.546377`
- higher-resolution:
  - `dchi2_NOvA = +2.849`
  - `dchi2_MINOS = +0.036`
  - `T2K penalty = 0.392623`
  - reconstructed `TOTAL = +2.492377`

The gain is dominated by `NOvA_app_FHC`, while the remaining channels stay small. This means the shared auxiliary direction is no longer only a mathematically plausible extension; in the present weak-only implementation it also supplies substantial benchmark leverage.

The honest limit is unchanged: this remains a **weak-only code realization of a shared structural candidate**. It has not yet been transported to the strong code path, so it cannot yet be claimed as a fully established common-substrate extension across sectors.
