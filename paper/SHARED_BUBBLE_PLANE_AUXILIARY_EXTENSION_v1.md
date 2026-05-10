# Shared Bubble-Plane Auxiliary Extension v1

## Purpose

This note defines a **shared substrate-level auxiliary extension** intended to increase coherent phase leverage without falling back to sector-specific bridge engineering.

The motivation is the following:

- a single common stiffness renormalization has only weak leverage,
- bubble-only auxiliary structure is too local and too scalar to generate strong coherent phase build-up,
- plane/order variables alone carry orientation and locking information but do not by themselves provide enough delayed dispersive response,
- the physically plausible high-leverage object is therefore a **hybrid bubble-plane auxiliary manifold**.

The intended use is common across sectors:

$$
\text{shared substrate auxiliary manifold}
\;\longrightarrow\;
\Sigma_{\mathrm{aux}}(\omega)
\;\longrightarrow\;
\begin{cases}
\text{weak reduced generator},\\[2mm]
\text{strong effective amplitude / operator}.
\end{cases}
$$

This is not a sector-specific patch. It is a candidate extension of the common microscopic substrate.

## 1. Auxiliary manifold

Let the substrate state be split as
$$
X=(X_E,Q_{\mathrm{aux}},X_{\mathrm{rest}}),
$$
where

- $X_E$ is the edge/internal transport carrier seen by the sector reduction,
- $Q_{\mathrm{aux}}$ is the shared bubble-plane auxiliary manifold,
- $X_{\mathrm{rest}}$ is the remaining environment.

Define
$$
Q_{\mathrm{aux}}
=
\bigl(
b_a,\,
\phi_\alpha,\,
\tau_\alpha,\,
\kappa_\alpha
\bigr),
$$
where

- $b_a$ are bubble/breathing auxiliary coordinates,
- $\phi_\alpha$ are plane/gate phase fields,
- $\tau_\alpha$ are lock/order reference fields,
- $\kappa_\alpha$ are junction/order stiffness fields.

The essential claim is that **phase leverage** is carried not by $b$ alone and not by $\phi,\tau,\kappa$ alone, but by their hybridized normal modes.

## 2. Linearized auxiliary block

Around the ordered background trajectory $X_\star(L)$, the quadratic substrate kernel is partitioned as
$$
K(L)=
\begin{pmatrix}
K_{EE}(L) & K_{EQ}(L) & K_{ER}(L)\\
K_{QE}(L) & K_{QQ}(L) & K_{QR}(L)\\
K_{RE}(L) & K_{RQ}(L) & K_{RR}(L)
\end{pmatrix},
$$
with $Q\equiv Q_{\mathrm{aux}}$.

The corresponding damped auxiliary dynamical block is
$$
D_{\mathrm{aux}}(\omega;L)
=
K_{QQ}(L)-\omega^2 M_Q(L)+i\omega\,\Gamma_Q(L),
$$
and we resolve it internally as
$$
D_{\mathrm{aux}}(\omega;L)
=
\begin{pmatrix}
D_{bb} & C_{b\phi} & C_{b\tau} & C_{b\kappa}\\
C_{\phi b} & D_{\phi\phi} & C_{\phi\tau} & C_{\phi\kappa}\\
C_{\tau b} & C_{\tau\phi} & D_{\tau\tau} & C_{\tau\kappa}\\
C_{\kappa b} & C_{\kappa\phi} & C_{\kappa\tau} & D_{\kappa\kappa}
\end{pmatrix}.
$$

The off-diagonal couplings
$$
C_{b\phi},\ C_{b\tau},\ C_{b\kappa}
$$
are the essential new structural ingredient. They allow bubble motion to hybridize with plane phase, lock order, and junction stiffness.

## 3. Hybrid poles and phase leverage

The auxiliary poles are defined by
$$
\det D_{\mathrm{aux}}(\omega;L)=0.
$$
Let the resulting hybrid frequencies be
$$
\omega=\Omega_r(L)-\frac{i}{2}\Gamma_r(L),
\qquad r=1,\dots,N_{\mathrm{aux}}.
$$

The key physical point is:

- bubble-only modes mainly supply local delay and breathing response,
- plane/order modes mainly supply orientation, gate, and lock memory,
- **hybrid poles** supply the large dispersive phase response through avoided crossings and mode mixing.

Thus the relevant phase-leverage object is not a scalar bubble stiffness but the full frequency-dependent auxiliary susceptibility
$$
\chi_{\mathrm{aux}}(\omega;L)
=
D_{\mathrm{aux}}^{-1}(\omega;L).
$$

Large coherent leverage comes from the real part
$$
\Re \chi_{\mathrm{aux}}(\omega;L),
$$
while unresolved damping enters through
$$
\Im \chi_{\mathrm{aux}}(\omega;L).
$$

## 4. Shared auxiliary self-energy

The common substrate self-energy seen by transport is
$$
\Sigma_{\mathrm{aux}}(\omega;L)
=
K_{EQ}(L)\,
\chi_{\mathrm{aux}}(\omega;L)\,
K_{QE}(L).
$$

This replaces a bubble-only or plane-only correction by a single hybrid auxiliary contribution.

It is useful to split
$$
\Sigma_{\mathrm{aux}}
=
\Sigma_{\mathrm{aux}}^{(H)}
+
\Sigma_{\mathrm{aux}}^{(A)},
$$
where
$$
\Sigma_{\mathrm{aux}}^{(H)}
=
\frac12\left(\Sigma_{\mathrm{aux}}+\Sigma_{\mathrm{aux}}^\dagger\right),
\qquad
\Sigma_{\mathrm{aux}}^{(A)}
=
\frac12\left(\Sigma_{\mathrm{aux}}-\Sigma_{\mathrm{aux}}^\dagger\right).
$$

Interpretation:

- $\Sigma_{\mathrm{aux}}^{(H)}$: coherent dispersive phase leverage,
- $\Sigma_{\mathrm{aux}}^{(A)}$: damping / memory-loss / unresolved leakage.

## 5. Weak-sector projection

Let $P_{\mathrm w}(L,E)$ be the weak projector extracted from the edge transport reduction. The shared auxiliary extension enters weak transport through
$$
\Sigma_{\mathrm w}^{(\mathrm{aux})}(L,E)
=
P_{\mathrm w}(L,E)\,
\Sigma_{\mathrm{aux}}(\omega(E);L)\,
P_{\mathrm w}(L,E).
$$

The coherent weak contribution is then
$$
H_{\mathrm{geo}}^{(\mathrm{aux},w)}(L,E)
=
\Re \Sigma_{\mathrm w}^{(\mathrm{aux})}(L,E)
-
\frac{\mathrm{Tr}\,\Re \Sigma_{\mathrm w}^{(\mathrm{aux})}}{3}\,\mathbf 1,
$$
and the dissipative contribution follows from auxiliary correlations,
$$
\gamma_{ab}^{(\mathrm{aux},w)}(L,E)
\sim
\int_0^\infty ds\,
\Big\langle
\delta\Sigma_{\mathrm w,a}^{(\mathrm{aux})}(L)\,
\delta\Sigma_{\mathrm w,b}^{(\mathrm{aux})}(L-s)
\Big\rangle.
$$

The intended qualitative effect is:

- stronger active-band phase leverage through hybrid bubble-plane poles,
- without replacing the weak reduction by sector-specific channel logic.

## 6. Strong-sector projection

Let $P_{\mathrm s}(s,b;k)$ denote the strong transport projector / ordered split-path carrier. Then the same auxiliary extension enters the strong branch through
$$
\Sigma_{\mathrm s}^{(\mathrm{aux})}(s,b;k)
=
P_{\mathrm s}\,
\Sigma_{\mathrm{aux}}(\omega_{\mathrm{str}};k)\,
P_{\mathrm s}.
$$

The effective strong phase then becomes
$$
\Phi_{\mathrm{str}}(s,b;k)
=
\Phi_{\mathrm{split}}(s,b;k)
+
\arg\det\!\Bigl[\mathbf 1+\Sigma_{\mathrm s}^{(\mathrm{aux})}(s,b;k)\Bigr],
$$
or, at linear order,
$$
\Phi_{\mathrm{str}}(s,b;k)
\approx
\Phi_{\mathrm{split}}(s,b;k)
+
\Im\mathrm{Tr}\,\Sigma_{\mathrm s}^{(\mathrm{aux})}(s,b;k).
$$

So the same auxiliary manifold that enhances weak geometric phase leverage can enhance the strong complex amplitude phase through a different projector, without changing the underlying substrate extension.

## 7. Shared structural parameters

To keep this extension common and honest, only genuinely shared structural parameters are admissible. Candidate examples are:

1. bubble-plane hybrid couplings
   $$
   g_{b\phi},\ g_{b\tau},\ g_{b\kappa},
   $$
2. plane-plane and bubble-bubble dispersive scales
   $$
   \Omega_b,\ \Omega_\phi,\ \Omega_\tau,\ \Omega_\kappa,
   $$
3. common auxiliary damping scales
   $$
   \gamma_b,\ \gamma_\phi,\ \gamma_\tau,\ \gamma_\kappa,
   $$
4. common edge-to-auxiliary coupling normalization
   $$
   g_{EQ}^{\mathrm{aux}}.
   $$

These may be globally calibrated once, but they must not be retuned separately for weak and strong if the extension is to remain a common substrate layer.

## 8. What this extension is meant to solve

This extension is specifically aimed at the phase-leverage problem:

- weak strict-cycle paths can remain too close to SM because coherent auxiliary phase leverage is too weak,
- strong split-dynamics amplitudes can remain under-responsive if the auxiliary phase source is too local or too scalar,
- a bubble-only or plane-only correction is too poor to address both simultaneously,
- a hybrid bubble-plane auxiliary manifold can, in principle, generate higher leverage in both sectors from the same structural source.

## 9. Claim boundary

This note does **not** claim that the shared bubble-plane auxiliary manifold is already validated or implemented.

It claims only that:

1. it is a mathematically coherent substrate-level extension,
2. it is structurally shared rather than sector-specific,
3. it is a plausible high-leverage candidate for coherent phase accumulation in both weak and strong,
4. it is therefore the correct kind of object to test before introducing sector-specific rescue terms.
