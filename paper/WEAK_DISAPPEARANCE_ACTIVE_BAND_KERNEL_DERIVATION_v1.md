# Weak Disappearance Active-Band Kernel Derivation

## Purpose

This note derives the weak-sector **disappearance active-band transport kernel** at the math level, without channel-specific branch logic and without score-conditioned tuning.

The point is to close the remaining disappearance-side gap in the clean weak chain by re-deriving the transport kernel from the substrate reduction itself, rather than by adding local ad hoc dephasing rules.

The target chain is

$$
H_{\mathrm{sub}}
\;\longrightarrow\;
\mathcal L
\;\longrightarrow\;
\mathcal R_E
\;\longrightarrow\;
\mathcal K_{\mathrm{dis}}^{\mathrm{act}}
\;\longrightarrow\;
H_{\mathrm{geo}}^{(\mathrm{dis})},\ \gamma_3^{(\mathrm{dis})},\ \gamma_8^{(\mathrm{dis})}.
$$

This note is an extension of [WEAK_FULL_CLOSURE_MATH_COMPLETION_v1.md](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/WEAK_FULL_CLOSURE_MATH_COMPLETION_v1.md), not a replacement for it.

## 1. Starting point: exact edge reduction

From the full-closure completion, the edge-resolved microscopic resolvent is

$$
\mathcal R_E(z;L)=
\Bigl[
z\mathbf 1_E
-\mathcal L_{EE}(L)
-\Sigma_E(z;L)
\Bigr]^{-1},
$$

with edge self-energy

$$
\Sigma_E(z;L)=
\mathcal L_{EQ}(L)\,
\bigl(z\mathbf 1_Q-\mathcal L_{QQ}(L)\bigr)^{-1}
\mathcal L_{QE}(L).
$$

The top-three weak transport modes are extracted from

$$
C_E(L,E)=\mathcal R_E^\dagger(z;L)\,\mathcal R_E(z;L),
$$

through

$$
C_E(L,E)\,|n(L,E)\rangle=\sigma_n^2(L,E)\,|n(L,E)\rangle,
\qquad n=1,2,3.
$$

The weak projector is

$$
P_{\mathrm w}(L,E)=\sum_{n=1}^3 |n(L,E)\rangle\langle n(L,E)|.
$$

This remains unchanged. The new ingredient is how the **disappearance-sensitive transport kernel** is extracted from the same edge reduction.

## 2. Why disappearance needs a distinct active-band kernel

Appearance and disappearance are not sensitive to the same transport structure.

- Appearance is controlled mainly by **conversion overlap**, i.e. coherent transfer into a distinct weak mode.
- Disappearance is controlled mainly by **survival return structure**, i.e. how much edge transport leaves a mode and coherently returns to the same mode after interaction with relay/bulk sectors.

Therefore, while the weak subspace may be the same, the reduced transport object used to build the geometric response need not be identical.

The disappearance kernel should emphasize:

1. same-mode return amplitude,
2. phase dispersion across route families in the survival-active band,
3. loss of return coherence due to unresolved route spread.

This is a different reduction target from appearance conversion.

## 3. Active-band projector for disappearance

Let

$$
\Phi_{31}(L,E)=\frac{1.267\,\Delta m_{31}^2\,L}{E}
$$

denote the atmospheric propagation phase. For a disappearance channel, the leading SM survival sensitivity is controlled by

$$
P_{\mu\mu}^{\mathrm{SM}}
\sim
1-\sin^2(2\theta_{23})\sin^2\!\Bigl(\frac{\Phi_{31}}{2}\Bigr),
$$

so the active band is centered where

$$
\Phi_{31}(L,E)\approx (2k+1)\pi,
\qquad k\in\mathbb Z_{\ge 0}.
$$

For the minimal kernel we keep the first band:

$$
E_{\mathrm{act}}^{(\mathrm{dis})}(L)
=
\frac{2\times 1.267\,\Delta m_{31}^2\,L}{\pi}.
$$

Define the disappearance active-band envelope

$$
W_{\mathrm{act}}^{(\mathrm{dis})}(E;L)
=
\exp\!\left[
-\frac{(E-E_{\mathrm{act}}^{(\mathrm{dis})}(L))^2}
{2\,\sigma_{\mathrm{act,dis}}^2(L)}
\right],
$$

with width

$$
\sigma_{\mathrm{act,dis}}(L)
=
\zeta_{\mathrm{dis}}\,
E_{\mathrm{act}}^{(\mathrm{dis})}(L)\,
\sigma_{\mathrm{res}}(L),
$$

where:

- $\zeta_{\mathrm{dis}}$ is a fixed model-side band-width coefficient,
- $\sigma_{\mathrm{res}}(L)$ encodes experiment response broadening and may be imported only at the final event-rate stage.

The key point is that the **center** of the band is fixed by the phase condition, not by the empirical pack mean.

## 4. Survival return operator

Let the route-family basis inside the weak subspace be represented by the three collective modes $|n\rangle$. Define the return-sensitive edge operator

$$
\mathcal T_{\mathrm{ret}}(z;L)
=
P_{\mathrm w}\,
\mathcal R_E(z;L)\,
\Pi_{\mathrm{ret}}(L)\,
\mathcal R_E(z;L)\,
P_{\mathrm w},
$$

where $\Pi_{\mathrm{ret}}(L)$ is the microscopic return selector. Operationally, it weights those edge/relay excursions that begin and end in the same weak transport branch after one effective substrate cycle.

The minimal exact definition is

$$
\Pi_{\mathrm{ret}}(L)
=
\sum_{a\in E}
\Pi_a\,\mathcal U_{\mathrm{cyc}}(L)\,\Pi_a,
$$

with $\Pi_a$ the oriented edge-link projector and $\mathcal U_{\mathrm{cyc}}(L)$ the one-cycle substrate transfer induced by the linearized generator.

Thus $\mathcal T_{\mathrm{ret}}$ is not a generic coherence matrix; it is a **same-branch return kernel**.

## 5. Disappearance coherence matrix

Define the disappearance coherence matrix

$$
C_{\mathrm{dis}}(L,E)
=
W_{\mathrm{act}}^{(\mathrm{dis})}(E;L)\,
\mathcal T_{\mathrm{ret}}^\dagger(z;L)\,
\mathcal T_{\mathrm{ret}}(z;L).
$$

Its eigenproblem is

$$
C_{\mathrm{dis}}(L,E)\,|u_n^{(\mathrm{dis})}(L,E)\rangle
=
\rho_n^2(L,E)\,|u_n^{(\mathrm{dis})}(L,E)\rangle,
\qquad n=1,2,3.
$$

These eigenmodes are not new flavor states; they are the **survival-weighted representatives** of the already-selected weak subspace.

The associated disappearance projector is

$$
P_{\mathrm{dis}}(L,E)
=
\sum_{n=1}^3 |u_n^{(\mathrm{dis})}\rangle\langle u_n^{(\mathrm{dis})}|.
$$

In the adiabatic limit,

$$
P_{\mathrm{dis}}(L,E)\to P_{\mathrm w}(L,E),
$$

but away from that limit the survival-sensitive weighting is not identical to the generic appearance weighting.

## 6. Exact disappearance timing dispersion

For each disappearance mode define the return amplitude

$$
\mathcal A_{\mathrm{ret}}^{(n)}(L,E)
=
\langle u_n^{(\mathrm{dis})}(L,E)|
\mathcal T_{\mathrm{ret}}(z;L)
|u_n^{(\mathrm{dis})}(L,E)\rangle.
$$

The return group delay is

$$
T_{\mathrm{ret}}^{(n)}(L,E)
=
\partial_\omega
\arg \mathcal A_{\mathrm{ret}}^{(n)}(L,E).
$$

The bulk-conditioned return delay is

$$
T_{\mathrm{ret},B}^{(n)}(L,E)
=
\partial_\omega
\arg
\langle u_n^{(\mathrm{dis})}|
P_{\mathrm w}\mathcal R_E\,\Sigma_E\,\mathcal R_E P_{\mathrm w}
|u_n^{(\mathrm{dis})}\rangle.
$$

Then the disappearance timing mismatch is

$$
\Delta_n^{(\mathrm{dis})}(L,E)
=
T_{\mathrm{ret},B}^{(n)}(L,E)-T_{\mathrm{ret}}^{(n)}(L,E).
$$

This differs from appearance timing mismatch. Here the relevant object is **return-conditioned delay spread**, not conversion-conditioned edge/bulk lag.

## 7. Route-family survival dispersion tensor

To separate coherent survival slippage from incoherent washout, define the route-family dispersion tensor

$$
\mathbb D_{mn}^{(\mathrm{dis})}(L,E)
=
\Bigl\langle
\bigl(\Delta_m^{(\mathrm{dis})}-\bar\Delta^{(\mathrm{dis})}\bigr)
\bigl(\Delta_n^{(\mathrm{dis})}-\bar\Delta^{(\mathrm{dis})}\bigr)
\Bigr\rangle_{\mathrm{act}},
$$

with active-band average

$$
\bar\Delta^{(\mathrm{dis})}
=
\frac{\int dE\,W_{\mathrm{act}}^{(\mathrm{dis})}(E;L)\,
\sum_n \rho_n^2\,\Delta_n^{(\mathrm{dis})}}
\int dE\,W_{\mathrm{act}}^{(\mathrm{dis})}(E;L)\,
\sum_n \rho_n^2 }.
$$

The diagonal part of $\mathbb D^{(\mathrm{dis})}$ measures pure route spread; the off-diagonal part measures correlated survival slippage across weak modes.

This is the correct disappearance-side analogue of the crude `delta_var` object used in earlier numerical tests.

## 8. Survival holonomy and return locking

The same-mode return kernel also carries oriented phase structure. Define

$$
\Omega_n^{(\mathrm{ret})}(L,E)
=
\mathrm{Im}\,
\log
\langle u_n^{(\mathrm{dis})}|
\mathcal T_{\mathrm{ret}}(z;L)
|u_n^{(\mathrm{dis})}\rangle.
$$

This is the **survival holonomy**, not the appearance conversion holonomy.

Likewise define the return locking observable

$$
\Lambda_n^{(\mathrm{ret})}(L,E)
=
1-
\mathrm{Re}\,
\langle u_n^{(\mathrm{dis})}|
\Pi_{\mathrm{lock}}(L)
|u_n^{(\mathrm{dis})}\rangle,
$$

where $\Pi_{\mathrm{lock}}(L)$ is the microscopic lock-plane projector. The key role of $\Lambda^{(\mathrm{ret})}$ is to suppress coherent survival return when the route family fails to relock after one substrate cycle.

## 9. Disappearance self-energy response operator

The disappearance geometric response is obtained by differentiating the projected self-energy with respect to the disappearance observables:

$$
\delta\hat H_{\mathrm{sub}}^{(\mathrm{dis})}(L,E)
=
\sum_X
\frac{\partial \Sigma_E(z;L)}{\partial X}
\Big|_{X_\star}
\delta X^{(\mathrm{dis})}(L,E),
$$

with

$$
X\in
\left\{
\bar\Delta^{(\mathrm{dis})},
\Omega^{(\mathrm{ret}),\mathrm{even}},
\Lambda^{(\mathrm{ret})},
\phi_{\mathrm{gate}}^{(\mathrm{ret})}
\right\}.
$$

Projecting to the disappearance subspace gives

$$
H_{\mathrm{geo}}^{(\mathrm{dis})}(L,E)
=
P_{\mathrm{dis}}(L,E)\,
\delta\hat H_{\mathrm{sub}}^{(\mathrm{dis})}(L,E)\,
P_{\mathrm{dis}}^\dagger(L,E).
$$

In SU(3) form,

$$
H_{\mathrm{geo}}^{(\mathrm{dis})}
=
\sum_{a=1}^8 h_a^{(\mathrm{dis})}\lambda_a,
$$

with coefficients

$$
h_a^{(\mathrm{dis})}(L,E)
=
\frac12\,
\mathrm{Tr}
\Bigl[
\lambda_a\,
H_{\mathrm{geo}}^{(\mathrm{dis})}(L,E)
\Bigr].
$$

For the disappearance kernel, the dominant coherent pieces are expected to be:

- diagonal survival slippage: $(h_3,h_8)$,
- small CP-even near-diagonal mixing: $(h_1,h_4,h_6)$,
- strongly suppressed CP-odd off-diagonal sector in the active survival band.

That last statement is not a fit choice; it follows from the fact that same-mode return is less sensitive to oriented conversion asymmetry than appearance overlap.

## 10. Dissipative disappearance kernel

The unresolved route spread contributes to decoherence through the active-band covariance of the return kernel.

Define the disappearance bath operator

$$
\mathcal B_{\mathrm{dis}}(L,E)
=
\mathcal T_{\mathrm{ret}}(z;L)-\langle \mathcal T_{\mathrm{ret}}(z;L)\rangle_{\mathrm{act}}.
$$

The exact active-band memory kernel is

$$
\mathcal K_{\mathrm{dis}}(L-s;E)
=
\mathrm{Tr}_{\mathrm{env}}
\Bigl[
\mathcal B_{\mathrm{dis}}(L)\,
\mathcal B_{\mathrm{dis}}(s)\,
\rho_{\mathrm{env}}
\Bigr].
$$

In the short-memory limit this reduces to the diagonal GKSL rates

$$
\gamma_3^{(\mathrm{dis})}(L,E)
=
\int_0^\infty ds\,
\mathrm{Tr}
\Bigl[
\lambda_3\,\mathcal K_{\mathrm{dis}}(s;E)\,\lambda_3
\Bigr],
$$

$$
\gamma_8^{(\mathrm{dis})}(L,E)
=
\int_0^\infty ds\,
\mathrm{Tr}
\Bigl[
\lambda_8\,\mathcal K_{\mathrm{dis}}(s;E)\,\lambda_8
\Bigr].
$$

This is the correct disappearance-side replacement for an empirical `delta_var -> gamma` rule.

## 11. Reduced disappearance generator

The disappearance moving-basis connection is

$$
\mathcal A^{(\mathrm{dis})}_{\alpha\beta}(L,E)
=
i\langle \alpha_{\mathrm{dis}}|\partial_L \beta_{\mathrm{dis}}\rangle,
$$

in the same parallel-transport gauge as before.

The reduced disappearance equation is then

$$
\frac{d\rho_{\mathrm w}}{dL}
=
-\frac{i}{c}
\Bigl[
H_{\mathrm{vac}}
+
H_{\mathrm{mat}}
+
H_{\mathrm{geo}}^{(\mathrm{dis})}
-\mathcal A^{(\mathrm{dis})},
\rho_{\mathrm w}
\Bigr]
+
\frac{1}{c}
\left(
\gamma_3^{(\mathrm{dis})}\mathcal D[\lambda_3]
+
\gamma_8^{(\mathrm{dis})}\mathcal D[\lambda_8]
\right)\rho_{\mathrm w}.
$$

This is not a new outer equation. It is the same clean weak reduced form, but with a properly derived **disappearance transport kernel** supplying the observables and rates.

## 12. Minimal closure rule for disappearance

The disappearance kernel obeys a stricter mean/variance separation:

$$
\mathrm{mean}_{\mathrm{act}}
\bigl(\Delta^{(\mathrm{dis})},\Omega^{(\mathrm{ret}),\mathrm{even}},\Lambda^{(\mathrm{ret})}\bigr)
\longrightarrow
H_{\mathrm{geo}}^{(\mathrm{dis})},
$$

$$
\mathrm{cov}_{\mathrm{act}}
\bigl(\Delta^{(\mathrm{dis})}\bigr)
\longrightarrow
\gamma_3^{(\mathrm{dis})},\gamma_8^{(\mathrm{dis})}.
$$

The crucial difference from appearance is:

- disappearance coherent structure comes mainly from **same-mode return slippage**
- disappearance decoherence comes mainly from **active-band route-family spread**

This is why a disappearance-specific transport kernel is mathematically necessary.

## 13. Relation to the current clean numerical residual

The current clean residual is small and concentrated in the disappearance active band. In the math above that means:

1. the weak outer reduced equation is not the main problem,
2. the weak subspace extraction is not the main problem,
3. the remaining error most likely sits in the present numerical proxy used for
   $\mathcal T_{\mathrm{ret}}$, $\Pi_{\mathrm{ret}}$, or the active-band covariance of return delays.

Therefore the correct next clean step is not another channel patch. It is to replace the current numerical disappearance damping proxy by this derived return-kernel construction.

## 14. Minimal locked statement

The disappearance active-band transport kernel is defined by:

1. the same exact edge reduction $\mathcal R_E$ used in the weak full closure,
2. an active-band envelope centered at the atmospheric survival-sensitive phase,
3. a same-branch return operator $\mathcal T_{\mathrm{ret}}$,
4. disappearance-weighted collective modes $|u_n^{(\mathrm{dis})}\rangle$,
5. return-delay observables $\Delta_n^{(\mathrm{dis})}$,
6. return holonomy and relocking observables,
7. projected self-energy response giving $H_{\mathrm{geo}}^{(\mathrm{dis})}$,
8. active-band covariance of return transport giving $\gamma_3^{(\mathrm{dis})},\gamma_8^{(\mathrm{dis})}$.

This is the clean mathematical object needed to continue the weak full-physics closure without falling back to branch engineering.
