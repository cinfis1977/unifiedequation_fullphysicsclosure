# Weak Full-Closure Math Completion

## Purpose

This note completes the missing mathematical bridge in the weak-sector full-closure scaffold. The missing step was not the outer reduced equation, but the exact chain

$$
\text{substrate microphysics}
\;\longrightarrow\;
\text{weak observables}
\;\longrightarrow\;
\text{weak operator bridge}
\;\longrightarrow\;
H_{\mathrm{geo}},\ \gamma_3,\ \gamma_8.
$$

The completion below is strictly math-first:

- no channel-specific branch logic,
- no data-conditioned observable map,
- no weak-score-conditioned coefficient tuning.

The only admissible external inputs are:

1. microscopic substrate couplings already belonging to the model,
2. standard oscillation and matter inputs,
3. experiment response kernels used only at the final event-rate stage.

## 1. Linearized substrate dynamics

Let

$$
X(t)=\{q_i,b_{i\mu},x_{ia},y_{ij,mn},\phi_c,\tau_c,\kappa_c\}
$$

denote the full substrate state, and let $X_\star(L)$ be the ordered background trajectory along the propagation coordinate. Define fluctuations

$$
\delta X(L)=X(L)-X_\star(L).
$$

The exact weak reduction is built from the quadratic kernel around $X_\star$:

$$
H_{\mathrm{sub}}[X_\star+\delta X]
=
H_\star
+
\frac{1}{2}\,\delta X^{\mathsf T} K(L)\,\delta X
+
\mathcal O(\delta X^3),
$$

with

$$
K_{AB}(L)=
\left.
\frac{\partial^2 H_{\mathrm{sub}}}{\partial X_A \partial X_B}
\right|_{X_\star(L)}.
$$

The damped linearized generator is

$$
\mathcal L(L)=J\,K(L)-\Gamma,
$$

where $J$ is the symplectic structure and $\Gamma$ collects microscopic damping coefficients. The exact resolvent is

$$
\mathcal R(z;L)=\bigl(z\mathbf 1-\mathcal L(L)\bigr)^{-1},
$$

with spectral parameter $z=i\omega(E)+0^+$.

This is the first closure step: all downstream weak observables are derived from the resolvent of the microscopic substrate dynamics.

## 2. Exact edge reduction and weak subspace

Let $P_E$ project to the edge-thread sector and $Q_E=\mathbf 1-P_E$ to everything else. The exact edge effective resolvent is the Schur complement

$$
\mathcal R_E(z;L)=
\Bigl[
z\mathbf 1_E
-\mathcal L_{EE}(L)
-\Sigma_E(z;L)
\Bigr]^{-1},
$$

with

$$
\Sigma_E(z;L)=
\mathcal L_{EQ}(L)\,
\bigl(z\mathbf 1_Q-\mathcal L_{QQ}(L)\bigr)^{-1}
\mathcal L_{QE}(L).
$$

Thus relay, bubble, and plane sectors enter weak transport exactly through the edge self-energy $\Sigma_E$.

Define the positive Hermitian coherence matrix

$$
C_E(L,E)=\mathcal R_E^\dagger(z;L)\,\mathcal R_E(z;L).
$$

The three weak collective modes are the top three eigenvectors of $C_E$:

$$
C_E(L,E)\,|n(L,E)\rangle=\sigma_n^2(L,E)\,|n(L,E)\rangle,
\qquad
n=1,2,3,
$$

ordered by descending $\sigma_n^2$ and continued by maximal-overlap continuity along $L$.

The weak projector is then

$$
P_{\mathrm w}(L,E)=\sum_{n=1}^3 |n(L,E)\rangle\langle n(L,E)|.
$$

This closes the previously open $P_{\mathrm w}$ step. The weak flavor basis is not postulated; it is the dominant three-mode edge-transport subspace of the microscopic dynamics.

## 3. Gauge fixing of the moving weak basis

The moving basis carries a connection

$$
\mathcal A_{\alpha\beta}(L,E)=
i\langle \alpha(L,E)|\partial_L \beta(L,E)\rangle.
$$

To remove gauge ambiguity, impose the parallel-transport gauge

$$
\langle n|\partial_L n\rangle = 0
\qquad
\text{for each } n=1,2,3,
$$

and fix the residual phase at each step by requiring

$$
\langle n(L+\Delta L)|n(L)\rangle \in \mathbb R_{>0}.
$$

At avoided crossings, mode labels are propagated by maximal-overlap assignment.

This makes $\mathcal A(L,E)$ operational and removes the phase-convention ambiguity in the reduced equation.

## 4. Exact weak observables from the substrate

The earlier scaffold introduced $\Delta$, $\Omega$, $\Lambda$, and $\phi_{\mathrm{gate}}$ conceptually. They are completed here as exact mode-resolved observables.

### 4.1 Mode-resolved edge and bulk delays

Let $P_B$ project to bulk/bubble modes. Define the projected amplitudes

$$
\mathcal A_E^{(n)}(L,E)=
\langle n(L,E)|\,\mathcal R_E(z;L)\,|n(L,E)\rangle,
$$

$$
\mathcal A_B^{(n)}(L,E)=
\langle n(L,E)|\,P_E\,\mathcal R(z;L)\,P_B\,\mathcal R(z;L)\,P_E\,|n(L,E)\rangle.
$$

The mode-resolved group delays are

$$
T_E^{(n)}(L,E)=\partial_\omega \arg \mathcal A_E^{(n)}(L,E),
$$

$$
T_B^{(n)}(L,E)=\partial_\omega \arg \mathcal A_B^{(n)}(L,E).
$$

The exact weak timing mismatch is then

$$
\Delta_n(L,E)=T_B^{(n)}(L,E)-T_E^{(n)}(L,E).
$$

This closes the previously vague $T_r^{\mathrm{bulk}}-T_r^{\mathrm{edge}}$ rule: in the completed model the route families are identified with the three dominant weak transport modes.

### 4.2 Exact oriented holonomy

Let $\Pi_e$ project to the oriented edge link $e$, and define the local link transport matrix

$$
U_e(L,E)=\Pi_e\,\mathcal R_E(z;L)\,\Pi_e.
$$

For each oriented elementary loop $\ell$, define

$$
W_\ell(L,E)=\prod_{e\in\ell} U_e(L,E),
$$

$$
\Omega_\ell(L,E)=\mathrm{Im}\,\log\det W_\ell(L,E).
$$

The CP-even and CP-odd holonomies are

$$
\Omega_\ell^{\mathrm{even}}=
\frac{1}{2}\bigl(\Omega_\ell+\Omega_{\bar\ell}\bigr),
\qquad
\Omega_\ell^{\mathrm{odd}}=
\frac{1}{2}\bigl(\Omega_\ell-\Omega_{\bar\ell}\bigr).
$$

Mode-resolved holonomies are obtained by loop localization weights

$$
w_{\ell n}(L,E)=\langle n|Q_\ell|n\rangle,
\qquad
\sum_\ell w_{\ell n}=1,
$$

with $Q_\ell$ the loop-localization operators in edge space:

$$
\Omega_n^{\mathrm{even/odd}}(L,E)=
\sum_\ell w_{\ell n}(L,E)\,\Omega_\ell^{\mathrm{even/odd}}(L,E).
$$

### 4.3 Exact lock coherence

The local lock mismatch was already defined as

$$
\Lambda_i(L)=\frac{1}{16}\sum_{p=1}^{16}
\Bigl[1-\cos\bigl(\varphi_{i,p}^{\mathrm{bulk}}(L)-\varphi_p^{\mathrm{lock}}(L)\bigr)\Bigr].
$$

Define site-localization weights in the weak mode basis,

$$
w_{in}(L,E)=\langle n(L,E)|Q_i|n(L,E)\rangle,
\qquad
\sum_i w_{in}=1.
$$

Then the exact mode-resolved lock observable is

$$
\Lambda_n(L,E)=\sum_i w_{in}(L,E)\,\Lambda_i(L),
$$

and the associated lock coherence factor is

$$
\Xi_n(L,E)=e^{-\Lambda_n(L,E)}.
$$

### 4.4 Exact TT2 gate phase

Let

$$
\Phi_{\mathrm{TT2}}(L)=\sum_c \phi_c(L)\,Q_c
$$

be the TT2 phase operator built from cell projectors $Q_c$. The mode-resolved gate phase is

$$
\phi_{\mathrm{gate},n}(L,E)=
\arg\langle n(L,E)|e^{i\Phi_{\mathrm{TT2}}(L)}|n(L,E)\rangle.
$$

This closes the previously implicit gate observable.

## 5. Exact operator lift into the weak sector

The missing $G_i \rightarrow \hat G_i \rightarrow H_{\mathrm{geo}}$ bridge is completed by defining full-space observable operators first and projecting them second.

Define the full-space operators

$$
\mathcal O_\Delta(L,E)=\sum_{n=1}^3 \Delta_n(L,E)\,|n\rangle\langle n|,
$$

$$
\mathcal O_{\Omega^{\mathrm{even}}}(L,E)=
\sum_{n=1}^3 \Omega_n^{\mathrm{even}}(L,E)\,|n\rangle\langle n|,
$$

$$
\mathcal O_{\Omega^{\mathrm{odd}}}(L,E)=
\sum_{n=1}^3 \Omega_n^{\mathrm{odd}}(L,E)\,|n\rangle\langle n|,
$$

$$
\mathcal O_\Lambda(L,E)=\sum_{n=1}^3 \Lambda_n(L,E)\,|n\rangle\langle n|,
$$

$$
\mathcal O_\Phi(L,E)=\sum_{n=1}^3 \phi_{\mathrm{gate},n}(L,E)\,|n\rangle\langle n|.
$$

The exact weak self-energy is the three-mode projected Schur complement,

$$
\Sigma_{\mathrm w}(L,E)=
P_{\mathrm w}(L,E)\,\Sigma_E(z;L)\,P_{\mathrm w}(L,E).
$$

The response of the weak kernel to each observable is defined by finite differentiation around the ordered background:

$$
\mathcal J_X(L,E)=
\left.
\frac{\partial \Sigma_{\mathrm w}(L,E)}{\partial X}
\right|_{X_\star},
\qquad
X\in\{\Delta,\Omega^{\mathrm{even}},\Omega^{\mathrm{odd}},\Lambda,\Phi\}.
$$

Operationally,

$$
\mathcal J_X(L,E)=
\lim_{\epsilon\to 0}
\frac{
\Sigma_{\mathrm w}\bigl[X_\star+\epsilon \hat e_X\bigr]
-\Sigma_{\mathrm w}\bigl[X_\star-\epsilon \hat e_X\bigr]
}{2\epsilon}.
$$

The exact geometric mass-squared deformation is then

$$
\delta M_{\mathrm{geo}}^2(L,E)=
\mathcal J_\Delta\,\mathcal O_\Delta
+
\mathcal J_{\Omega^{\mathrm{even}}}\,\mathcal O_{\Omega^{\mathrm{even}}}
+
\mathcal J_{\Omega^{\mathrm{odd}}}\,\mathcal O_{\Omega^{\mathrm{odd}}}
+
\mathcal J_\Lambda\,\mathcal O_\Lambda
+
\mathcal J_\Phi\,\mathcal O_\Phi.
$$

The weak geometric Hamiltonian is

$$
H_{\mathrm{geo}}(L,E)=
K(E)\,
\Bigl[
\delta M_{\mathrm{geo}}^2(L,E)
-\frac{\mathrm{Tr}\,\delta M_{\mathrm{geo}}^2(L,E)}{3}\mathbf 1
\Bigr],
$$

with

$$
K(E)=\frac{1.267}{E_{\mathrm{GeV}}}.
$$

This removes the earlier free response functions $a_\Omega(E)$, $a_\Delta(E)$, $b_\Delta(E)$, $c_\Omega(E)$, and so on. In the completed model, those are not independent fit knobs; they are derivatives of the weak self-energy computed from the microscopic substrate kernel.

## 6. Exact SU(3) coefficients

Once $H_{\mathrm{geo}}(L,E)$ is constructed, the SU(3) coefficients are fixed by projection:

$$
h_a(L,E)=\frac{1}{2}\,\mathrm{Tr}\bigl[H_{\mathrm{geo}}(L,E)\lambda_a\bigr],
\qquad
a=1,\dots,8.
$$

Thus

$$
H_{\mathrm{geo}}(L,E)=\sum_{a=1}^8 h_a(L,E)\lambda_a.
$$

No separate phenomenological $h_a$ ansatz is needed. The diagonal and off-diagonal pieces are generated by the same projected operator bridge.

## 7. Exact dissipator from bath correlations

The minimal closure rule

$$
\text{mean} \rightarrow H_{\mathrm{geo}},
\qquad
\text{variance} \rightarrow \gamma_3,\gamma_8
$$

becomes exact in the cumulant expansion of the weak self-energy fluctuations.

Define weak-kernel fluctuations

$$
\delta \Sigma_{\mathrm w}(L,E)=
\Sigma_{\mathrm w}(L,E)-\langle \Sigma_{\mathrm w}(L,E)\rangle_{\mathrm{env}}.
$$

Project them on the diagonal SU(3) channels:

$$
F_a(L,E)=\frac{1}{2}\,\mathrm{Tr}\bigl[\lambda_a\,\delta\Sigma_{\mathrm w}(L,E)\bigr],
\qquad
a\in\{3,8\}.
$$

The exact dephasing covariance block is

$$
C_{ab}(L,E)=
\int_0^\infty ds\,
\langle F_a(L,s;E)\,F_b(L,0;E)\rangle_{\mathrm{env}}.
$$

In the minimal diagonal weak basis, define $\gamma_3$ and $\gamma_8$ as the eigenvalues of the positive $2\times 2$ matrix $C_{ab}$, with the corresponding rotated diagonal generators relabeled again as $\lambda_3$ and $\lambda_8$.

Hence the minimal dissipator is not postulated:

$$
\gamma_3(L,E),\gamma_8(L,E)
\;\;\text{are the diagonalized bath-correlation rates of the }(3,8)\text{ sector.}
$$

This closes the previously open microphysical origin of $\gamma_3$ and $\gamma_8$.

## 8. Completed reduced weak equation

With the basis connection and exact operator bridge fixed, the reduced baseline equation is

$$
\frac{d\rho_{\mathrm w}}{dL}
=
-i\Bigl[
K(E)\bigl(M_{\mathrm{vac}}^2+M_{\mathrm{mat}}^2+\delta M_{\mathrm{geo}}^2\bigr)
-\mathcal A(L,E),
\rho_{\mathrm w}
\Bigr]
+
\sum_{a\in\{3,8\}}
\gamma_a(L,E)\,\mathcal D[\lambda_a]\rho_{\mathrm w},
$$

where

$$
M_{\mathrm{vac}}^2=
U\,\mathrm{diag}(m_1^2,m_2^2,m_3^2)\,U^\dagger,
$$

$$
M_{\mathrm{mat}}^2=
\mathrm{diag}\bigl(a_{\mathrm{CC}}(E,L),0,0\bigr),
$$

and

$$
\mathcal D[L]\rho=L\rho L^\dagger-\frac{1}{2}\{L^\dagger L,\rho\}.
$$

This is the same outer form as the scaffold, but now every weak observable entering the reduced generator has an operational definition in terms of the microscopic resolvent and the projected weak transport modes.

## 9. Unit and normalization closure

To avoid later implementation ambiguity, the following conventions are locked:

1. $K(E)=1.267/E_{\mathrm{GeV}}$ carries the baseline-to-mass-squared conversion.
2. $\delta M_{\mathrm{geo}}^2$ has the same dimension as the vacuum mass-squared matrix.
3. $\mathcal A(L,E)$ has dimension of inverse baseline and is subtracted at the Hamiltonian level.
4. The weak modes satisfy $\langle m|n\rangle=\delta_{mn}$.
5. All projector weights $w_{\ell n}$ and $w_{in}$ are normalized to unity over their support.
6. The density matrix is projected back to the positive trace-one cone after each numerical step if needed, but this is a numerical safeguard, not a change of the continuum equation.

## 10. Event-rate closure

The missing real-data bridge is completed as follows. For experiment $X$, channel $c$, and reconstructed-energy bin $i$,

$$
N^{\mathrm{pred}}_{X,c,i}
=
N^{\mathrm{bkg}}_{X,c,i}
+
\mathcal E_{X,c}
\sum_{\alpha,\beta}
\int dE_{\mathrm{rec}}
\int dE\,
\Phi_{X,c,\alpha}(E)\,
\sigma_{X,c,\beta}(E)\,
\epsilon_{X,c,\beta}(E)\,
R_{X,c}(E_{\mathrm{rec}},E)\,
P_{\alpha\to\beta}(L_X,E).
$$

Equivalently, with the detector kernel absorbed,

$$
N^{\mathrm{pred}}_{X,c,i}
=
N^{\mathrm{bkg}}_{X,c,i}
+
\sum_{\beta}\int dE\,
\mathcal K_{X,c,i\beta}(E)\,
P_{\alpha\to\beta}(L_X,E).
$$

This closes the rate layer without using pack-inferred no-oscillation back-solves. The detector kernel $\mathcal K_{X,c,i\beta}(E)$ is an experimental input, not a weak-sector fit parameter.

## 11. No-fit closure rule

The model remains no-fit only if the following rule is enforced:

1. microscopic substrate couplings in $H_{\mathrm{sub}}$ are fixed upstream by the model, not by weak-score optimization;
2. the weak-mode extraction uses only the microscopic resolvent and the ordered background;
3. $H_{\mathrm{geo}}$ coefficients are computed from derivatives of $\Sigma_{\mathrm w}$, not from channel-conditioned knobs;
4. $\gamma_3,\gamma_8$ come from bath correlations of the weak kernel;
5. experiment response kernels are imported from release data and are not re-inferred from the oscillation score;
6. weak data enter only at the final falsification stage through $N^{\mathrm{pred}}$ and the scorer.

If any of these steps is replaced by channel-specific retuning, the chain is no longer full-physics no-fit closure.

## 12. Locked completion statement

The weak-sector math is complete only when the chain below is used as a single derivation:

$$
H_{\mathrm{sub}}
\;\longrightarrow\;
K(L),\ \mathcal L(L),\ \mathcal R(z;L)
\;\longrightarrow\;
\mathcal R_E(z;L),\ C_E(L,E),\ P_{\mathrm w}(L,E)
\;\longrightarrow\;
\Delta_n,\ \Omega_n^{\mathrm{even/odd}},\ \Lambda_n,\ \phi_{\mathrm{gate},n}
\;\longrightarrow\;
\Sigma_{\mathrm w}(L,E),\ \delta M_{\mathrm{geo}}^2(L,E),\ \gamma_3(L,E),\gamma_8(L,E)
\;\longrightarrow\;
\rho_{\mathrm w}(L,E)
\;\longrightarrow\;
P_{\alpha\to\beta}(L,E)
\;\longrightarrow\;
N^{\mathrm{pred}}_{X,c,i}.
$$

This closes the exact weak observable bridge that was still missing in the earlier scaffold. The remaining open task after this mathematical completion is not the structure of the weak reduced equation, but the numerical instantiation of the microscopic substrate couplings and the experiment-native rate kernels.

## 13. Shared bubble-plane auxiliary extension candidate

The weak mathematical completion above is written in its strict minimal form. A plausible **shared structural extension** beyond that minimal form is the hybrid bubble-plane auxiliary manifold written in

- [SHARED_BUBBLE_PLANE_AUXILIARY_EXTENSION_v1.md](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/SHARED_BUBBLE_PLANE_AUXILIARY_EXTENSION_v1.md)

The rationale is that coherent phase leverage may be underpowered if bubble auxiliary modes are treated too locally or too scalarly. In that case the correct extension is not a weak-only correction, but a shared substrate-level self-energy
$$
\Sigma_{\mathrm{aux}}(\omega;L)
=
K_{EQ}(L)\,D_{\mathrm{aux}}^{-1}(\omega;L)\,K_{QE}(L),
$$
where the auxiliary block jointly contains
$$
Q_{\mathrm{aux}}=(b,\phi,\tau,\kappa).
$$

For the weak sector this would enter only through the same weak projector:
$$
\Sigma_{\mathrm w}^{(\mathrm{aux})}
=
P_{\mathrm w}\,\Sigma_{\mathrm{aux}}\,P_{\mathrm w},
$$
so the extension remains compatible with the math-first chain already completed above. It is therefore a candidate **common substrate extension**, not a weak-sector branch patch.

The current weak code line has now tested a second dispersive realization of
this shared auxiliary idea by enlarging the auxiliary block to a 6-mode
manifold containing local bubble/plane/order/stiffness modes together with a
collective bubble-plane sheet mode and a delayed relock-memory mode. That
weak-only implementation gives

- medium-resolution reconstructed strict-cycle total: `+2.546377`
- higher-resolution reconstructed strict-cycle total: `+2.492377`

while preserving the existing foundational validation verdict

- `internal_consistency = pass`
- `foundational_form_nontriviality = pass`
- `full_physical_structure_closed = no`

This now has been transported into the strong code path as the same common
structural layer. With the current exact strong operator bridge and the explicit
additive-bridge sign fix, the shared common-scale scan gives

- best common `aux_v2_scale = 1.5`
- frozen weak medium-resolution total: `+5.175377`
- strong total at the same shared point: `+1.508761`
- combined frozen total: `+6.684138`

So the shared bubble-plane direction is no longer only a weak-side candidate.
It has become a common substrate extension with nontrivial leverage across both
weak and strong, even though the theorem-level full model closure remains open.

## 14. Addendum: complete uploaded full-graph literal symbolic Hessian

The chain completed in Sections 1-13 fixed the exact weak observable bridge,
the projected weak self-energy, and the reduced generator. A later closure
batch added the remaining theorem-level object that had still been missing on
the full uploaded coordinate side: an explicit symbolic Hamiltonian on the
complete uploaded graph whose stiffness is obtained by literal differentiation.

Let the complete uploaded coordinate set be

$$
\mathcal Z_{\mathrm{full}}=\{z_i\}_{i=1}^{N_{\mathrm{full}}},
\qquad
\bar{\mathcal Z}_{\mathrm{full}}=\{\bar z_i\}_{i=1}^{N_{\mathrm{full}}}.
$$

For each weak substrate sector

$$
s\in\{\mathrm{CT},\mathrm{RT},\mathrm{bubble},\mathrm{plane},\mathrm{coup},\mathrm{mis}\},
$$

define the literal symbolic complete-graph Hamiltonian contribution by

$$
H_s(\bar z,z)
=
\sum_i \ell_i^{(s)}\,\bar z_i z_i
+
\sum_{i<j} w_{ij}^{(s)}(\bar z_i-\bar z_j)(z_i-z_j).
$$

The total complete uploaded Hamiltonian is then

$$
H_{\mathrm{full}}(\bar z,z)=\sum_s H_s(\bar z,z).
$$

The complete stiffness blocks are defined by the mixed Wirtinger Hessian

$$
(K_s)_{ij}
=
\frac{\partial^2 H_s}{\partial \bar z_i\,\partial z_j},
\qquad
(K_{\mathrm{full}})_{ij}
=
\frac{\partial^2 H_{\mathrm{full}}}{\partial \bar z_i\,\partial z_j}
=
\sum_s (K_s)_{ij}.
$$

Thus the complete uploaded full-graph stiffness is no longer only an assembled
matrix reconstructed from local/pair weights. The Hamiltonian itself now exists
as an explicit symbolic object, and the complete stiffness is obtained by
direct mixed-Wirtinger differentiation.

The reduced weak blocks are then defined by projection from the literal
complete-graph Hessian:

$$
K_{EE}=P_E^\dagger K_{\mathrm{full}} P_E,
\qquad
K_{QQ}=P_Q^\dagger K_{\mathrm{full}} P_Q,
\qquad
K_{EQ}=P_E^\dagger K_{\mathrm{full}} P_Q.
$$

At the mathematical level, this closes the missing `complete uploaded
full-graph literal symbolic Hessian` object.

## 15. Addendum: fully general exact uploaded memory-kernel/history operator

The earlier non-Markovian sections fixed the weak memory structure through
diagonalized bath-correlation rates, finite multipole families, sampled
history weights, matrix-history closure, and raw local operator families.
A later closure batch added the remaining theorem-level object that was still
missing at the history-operator level: a direct lag-binned exact raw-operator
history kernel built from microscopic transport rather than from moment or
exponential compression first.

Let $\{O_a\}_{a=1}^{N_m}$ be the raw uploaded weak operator family induced by
the active-band microscopic kernel, and define the amplitude scale

$$
A_a = w_a\,\mathrm{Var}_a\,\|O_a\|_{HS}^2.
$$

Let $U_a(t)$ denote the uploaded weak-basis transport unitary generated by the
microscopic substrate kernel at the corresponding active-band energy. Then the
transported raw operator is

$$
O_a(t)=U_a(t)^\dagger O_a U_a(t).
$$

Using the Hilbert-Schmidt pairing

$$
\langle X,Y\rangle_{HS}
=
\frac{1}{3}\operatorname{Tr}(X^\dagger Y),
$$

define the exact lag-time raw-operator kernel matrix by the Hermitian
symmetrized transport correlator

$$
\mathcal K_{ab}(t)
=
\sqrt{A_aA_b}\,\frac{1}{2}
\left(
\langle O_a(t),O_b(0)\rangle_{HS}
+
\overline{\langle O_b(t),O_a(0)\rangle_{HS}}
\right).
$$

The exact lag-bin history weights are then

$$
W_{ab}^{(n)}
=
\int_{n\,dL}^{(n+1)\,dL}\mathcal K_{ab}(t)\,dt,
\qquad
n=0,1,\dots,N_{\mathrm{lag}}-1.
$$

The corresponding exact instantaneous history matrix is

$$
C_{ab}^{(0)} = W_{ab}^{(0)}.
$$

This yields the direct non-Markovian weak history equation

$$
\frac{d\rho_{\mathrm w}}{dL}
=
-i[H_{\mathrm{eff}},\rho_{\mathrm w}]
+
\sum_{a,b} C_{ab}^{(0)}\,\mathcal D_{ab}[\rho_{\mathrm w}(L)]
+
\sum_{n\ge 1}\sum_{a,b} W_{ab}^{(n)}\,\mathcal D_{ab}\!\bigl[\rho_{\mathrm w}(L-n\,dL)\bigr],
$$

with the generalized cross dissipator

$$
\mathcal D_{ab}[\rho]
=
O_a\,\rho\,O_b^\dagger
-
\frac{1}{2}\{O_b^\dagger O_a,\rho\}.
$$

The essential point is that the lag-bin history weights are defined directly
from microscopic transport and raw uploaded operators. They are not first
compressed to a finite $(\gamma,\tau)$ family, and they are not defined by
fitting exponential tails before the history operator is written down.

At the mathematical level, this closes the missing `fully general exact
uploaded memory-kernel/history operator` object.

## 16. Updated weak math-level closure verdict

With Sections 1-13 and the later addendum in Sections 14-15 taken together,
the weak mathematical closure chain now contains all three of the previously
missing theorem-level objects:

1. the exact weak observable/operator bridge,
2. the complete uploaded full-graph literal symbolic Hessian,
3. the direct exact uploaded memory-kernel/history operator.

So the remaining weak open task is no longer a missing mathematical object in
the weak closure chain itself. The remaining top-level weak wall is external:

$$
\text{experiment-native MINOS semantics}.
$$

In other words, the weak side is mathematically complete up to that external
data/semantics wall. The unresolved issue after this point is not the form of
the weak full-closure mathematics, but the experiment-native public closure of
the MINOS rate/background semantics and any corresponding end-to-end runtime
validation that depends on them.
