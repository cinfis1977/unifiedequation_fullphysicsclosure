# Weak Model-Faithful Master Note 2026-03-16

## Scope

This file is the current weak-sector continuation note for future chats.

Its job is to record, in one place:

- the intended full-physics mathematical chain,
- what has been completed mathematically,
- what has been validated foundationally,
- what has been implemented in hook/microphysics form,
- which open circles were actually closed,
- which circles remain open,
- and the current honesty boundary on model-faithfulness.

This note is not trying to present weak as "finished". It is trying to make the
state of weak precise enough that future work starts from the correct truth.

## Canonical weak chain

The intended weak chain is

$$
X(L)
\rightarrow
\{\Delta,\Omega,\Lambda,\phi_{\mathrm{gate}}\}
\rightarrow
H_{\mathrm{geo}},\ \gamma_3,\ \gamma_8,\ \mathcal A
\rightarrow
\rho_{\mathrm w}(L,E)
\rightarrow
P_{\alpha\to\beta}(L,E).
$$

In the clean closure language, the key reduced weak equation is

$$
\frac{d\rho_{\mathrm w}}{dL}
=
-i\,[H_{\mathrm{vac}}+H_{\mathrm{mat}}+H_{\mathrm{geo}}-\mathcal A,\rho_{\mathrm w}]
+
\gamma_3\,\mathcal D[\lambda_3]\rho_{\mathrm w}
+
\gamma_8\,\mathcal D[\lambda_8]\rho_{\mathrm w}.
$$

The theorem-level exact form is the non-Markovian kernel equation

$$
\frac{d\rho_{\mathrm w}}{dL}
=
-i\,[H_{\mathrm{vac}}+H_{\mathrm{mat}}+H_{\mathrm{geo}}-\mathcal A,\rho_{\mathrm w}]
+
\int_0^L \mathcal K(L-L';E)\,\rho_{\mathrm w}(L',E)\,dL'.
$$

Current running numerics still use the GKSL/short-memory limit, not the full
non-Markovian propagator.

## Math completion already done

The weak mathematical completion reached the following level.

### Linearized substrate generator

Around a background substrate state,

$$
H_{\mathrm{sub}}[X_\star+\delta X]
=
H_{\mathrm{sub}}[X_\star]
+
\frac12\,\delta X^{\mathsf T}K(L)\,\delta X
+
\mathcal O(\delta X^3),
$$

with linearized generator

$$
\mathcal L(L)=J\,K(L)-\Gamma.
$$

The exact resolvent is

$$
\mathcal R(z;L)=\bigl(z\mathbf 1-\mathcal L(L)\bigr)^{-1}.
$$

### Exact edge reduction and weak subspace

The exact edge-resolved Schur complement is

$$
\mathcal R_E(z;L)
=
\Bigl[
z\mathbf 1_E-\mathcal L_{EE}(L)
-\mathcal L_{EQ}(L)\,
\bigl(z\mathbf 1_Q-\mathcal L_{QQ}(L)\bigr)^{-1}
\mathcal L_{QE}(L)
\Bigr]^{-1}.
$$

The weak coherence matrix is

$$
C_E(L,E)=\mathcal R_E^\dagger(z;L)\,\mathcal R_E(z;L),
$$

and the weak projector is taken from its dominant three modes:

$$
P_{\mathrm w}(L,E)=\sum_{n=1}^3 |n(L,E)\rangle\langle n(L,E)|.
$$

### Moving-basis connection

The weak moving-basis connection is

$$
\mathcal A_{\alpha\beta}(L,E)
=
i\langle \alpha(L,E)|\partial_L\beta(L,E)\rangle,
$$

with gauge fixing chosen so that

$$
\langle n(L+\Delta L)|n(L)\rangle\in \mathbb R_{>0}.
$$

### Exact reduced weak observables

The current exact reduced observable family is:

- timing mismatch `\Delta_n`,
- even/odd holonomy `\Omega_n^{\mathrm{even/odd}}`,
- lock observable `\Lambda_n`,
- gate observable `\phi_{\mathrm{gate},n}`.

Representative definitions:

$$
T_E^{(n)}=\partial_\omega \arg \mathcal A_E^{(n)},
\qquad
T_B^{(n)}=\partial_\omega \arg \mathcal A_B^{(n)},
\qquad
\Delta_n=T_B^{(n)}-T_E^{(n)}.
$$

For oriented weak holonomy,

$$
U_e(L,E)=\Pi_e\,\mathcal R_E(z;L)\,\Pi_e,
\qquad
\Omega_\ell(L,E)=\mathrm{Im}\,\log\det W_\ell(L,E),
$$

then projected to mode space as

$$
\Omega_n^{\mathrm{even/odd}}(L,E).
$$

The gate observable is

$$
\phi_{\mathrm{gate},n}(L,E)
=
\langle n(L,E)|\widehat\Phi_{\mathrm{gate}}(L)|n(L,E)\rangle.
$$

### Geometric Hamiltonian and dephasing

The reduced geometric weak Hamiltonian is

$$
H_{\mathrm{geo}}(L,E)
=
P_{\mathrm w}(L,E)\,\delta \widehat H_{\mathrm{sub}}(L,E)\,P_{\mathrm w}^\dagger(L,E),
$$

and may be written in SU(3) form

$$
H_{\mathrm{geo}}=\sum_{a=1}^{8}h_a\,\lambda_a.
$$

The clean closure rule is:

- reduced means feed `H_{\mathrm{geo}}`,
- reduced variances feed `\gamma_3,\gamma_8`,
- CP-odd holonomy remains coherent,
- gate phase remains coherent.

### Appearance/disappearance active-band structure

Appearance and disappearance transport are not treated as the same reduced
kernel.

The disappearance active band is anchored by

$$
E_{\mathrm{act}}^{(\mathrm{dis})}(L),
\qquad
W_{\mathrm{act}}^{(\mathrm{dis})}(E;L)
=
\exp\!\left(
-\frac{(E-E_{\mathrm{act}}^{(\mathrm{dis})}(L))^2}
{2\,\sigma_{\mathrm{act,dis}}^2(L)}
\right).
$$

The return-conditioned transport object is

$$
\mathcal T_{\mathrm{ret}}(z;L)
=
P_{\mathrm w}\,
\mathcal R_E(z;L)\,
\Pi_{\mathrm{ret}}(L)\,
\mathcal R_E(z;L)\,
P_{\mathrm w},
$$

and the strict theorem-level cycle-return version is

$$
\mathcal U_{\mathrm{cyc}}(L,E)=\exp\!\bigl(\mathcal G(L,E)\,T_{\mathrm{cyc}}(L,E)\bigr),
$$

with corresponding strict return selector

$$
\Pi_{\mathrm{ret}}^{\mathrm{strict}}(L,E).
$$

## Foundational form validation

Weak foundational validation has already been run and should be treated as part
of the current weak state, not as an optional extra.

### What passed

- internal consistency: `pass`
- foundational nontriviality: `pass`

Meaning:

- `H_{\mathrm{geo}}` is Hermitian,
- `H_{\mathrm{geo}}` is traceless after the physical trace removal,
- connection `\mathcal A` is well-behaved,
- dephasing rates are nonnegative,
- the weak projector is no longer vacuous.

### What changed to make that possible

Earlier, the weak basis was effectively too small and the `top-3` projector was
close to a tautology. That was fixed by enlarging the candidate edge transport
basis and then selecting the weak sector spectrally from that larger space.

So:

- the old "embedded 3D weak space" issue is closed,
- the current weak reduction is nontrivial.

### What still does not pass

`full_physical_structure_closed = no`

That is still the right answer, because:

- the topology/route family is still a model-choice layer,
- the structured quadratic kernel is not a literal symbolic Hessian of the full
  uploaded `H_sub`,
- the exact non-Markovian kernel is not yet the default numerical propagator.

## Hook + microphysics implementation status

Current weak code objects exist in:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)
- [weak_clean_observable_engine_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_observable_engine_v1.py)
- [weak_full_closure_core_v1_DROPIN.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_full_closure_core_v1_DROPIN.py)
- [weak_clean_pack_runner_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_pack_runner_v1.py)

The explicit running weak objects are:

- structured microscopic quadratic kernel,
- edge Schur-complement reduction,
- weak basis and projector `P_w`,
- mode observables,
- reduced `H_{\mathrm{geo}}`,
- reduced `\gamma_3,\gamma_8`,
- moving-basis connection,
- strict-cycle transport mode,
- appearance/disappearance split.

What is still approximate:

- exact substrate Hessian is represented by a structured kernel builder,
- response derivatives are finite-difference rather than closed symbolic,
- exact non-Markovian memory is written mathematically but not used numerically.

## Open circles closed so far

The following weak circles should be treated as closed, at least at the current
framework level.

1. explicit edge reduction exists
2. nontrivial weak projector exists
3. moving-basis connection exists with gauge fixing
4. exact reduced observable family exists
5. `H_{\mathrm{geo}}` projection exists
6. active-band appearance/disappearance split exists
7. strict cycle-return object exists mathematically
8. clean GKSL reduction exists numerically
9. shared bubble-plane auxiliary direction exists mathematically and in code

## Shared auxiliary extension

The current shared auxiliary candidate is not weak-only. It is the shared
substrate manifold

$$
Q_{\mathrm{aux}}=(b,\phi,\tau,\kappa)
$$

in its present implemented `v2` realization,

$$
Q_{\mathrm{aux}}^{(v2)}
=
(b_{\mathrm{loc}},\phi_{\mathrm{loc}},\tau_{\mathrm{loc}},\kappa_{\mathrm{loc}},
b\phi_{\mathrm{sheet}},\tau_{\mathrm{mem}}).
$$

It is carried into the weak side through the auxiliary self-energy

$$
\Sigma_{\mathrm{aux}}(\omega;L)
=
K_{EQ}(L)\,D_{\mathrm{aux}}^{-1}(\omega;L)\,K_{QE}(L),
$$

and then projected as

$$
\Sigma_{\mathrm w}^{(\mathrm{aux})}(L,E)
=
P_{\mathrm w}(L,E)\,\Sigma_{\mathrm{aux}}(\omega(E);L)\,P_{\mathrm w}(L,E).
$$

This direction now has real weak-side leverage; it is not an inert extension.

## Current weak benchmark state

There are two benchmark readings that must not be conflated.

### Strict-cycle weak by itself

The strict-cycle path is no longer the old negative-collapse story, but it is
also not the same thing as the earlier less strict clean path.

Earlier exact strict-cycle readings showed:

- NOvA/MINOS collapse was fixed on the disappearance side,
- T2K geometry itself is effectively SM-flat,
- remaining T2K tension is benchmark-level parameter-point tension, not a
  T2K-specific transport failure.

### Shared structural calibration current state

At the current shared point

- `aux_v2_scale = 1.5`

weak gives:

- `dchi2_NOvA = +5.533`
- `dchi2_MINOS = +0.035`
- `T2K penalty = 0.392623`
- weak medium total `= +5.175377`

So current weak is clearly positive under the one-shot shared structural
calibration.

That is not no-fit. It is a shared structural calibration result.

## Current faithfulness verdict

The stable honest verdict for weak is:

- mathematically: `strongly completed`
- foundationally: `nontrivial and internally consistent`
- code realization: `materially faithful but not theorem-level literal`
- benchmark status: `positive under shared structural calibration`

Weak is closer to the uploaded full-physics math than strong.

But weak is still not fully literal because:

- the exact Hessian is not literally derived from the full uploaded `H_sub`,
- response derivatives are not symbolic exact,
- the exact non-Markovian kernel is not yet the running propagator.

## What remains open

These are the real remaining weak open circles.

1. literal symbolic Hessian from the uploaded substrate Hamiltonian
2. literal symbolic self-energy derivatives instead of finite-difference
3. exact non-Markovian numerical propagator
4. final theorem-level closure of the strict cycle-return numerics
5. experiment-native MINOS rate/background semantics

The last item is external-data closure, not reduced weak math.

## Continuation boundary for future chats

If future work continues from this file, the stable weak truth is:

- weak math completion is real,
- foundational validation is real,
- weak hook/microphysics chain is real,
- shared auxiliary leverage is real,
- weak benchmark positivity currently exists at the shared point,
- but weak is still not a 100% theorem-level literal implementation of the
  uploaded math.

That is the right starting truth.
