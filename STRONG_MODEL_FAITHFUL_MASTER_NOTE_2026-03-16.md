# Strong Model-Faithful Master Note 2026-03-16

## Scope

This file is the current strong-sector continuation note for future chats.

Its purpose is to freeze, in one place:

- the intended full-physics strong chain,
- the current theorem-level mathematical form,
- the actual hook/microphysics implementation state,
- the exact transport engine state,
- what has been made explicit,
- what remains compressed,
- and the current honesty boundary on strong model-faithfulness.

This note is not a claim that strong is fully finished. It is a precise record
of how far strong has actually been pushed.

## Canonical strong chain

The intended strong chain is

$$
\mathcal X_{ij}
\rightarrow
(v^{\mathrm{edge}},v^{\mathrm{bulk}})
\rightarrow
\Delta t_{ij}
\rightarrow
(\Psi_{\mathrm{lock},ij},J_{ij})
\rightarrow
\mathcal R_{ij}
\rightarrow
\psi^{\mathrm{recv}}_{ij}
\rightarrow
\mathcal P_N
\rightarrow
(c_1,\delta_{\mathrm{geo}},\mathcal N)
\rightarrow
\mathcal A_{\mathrm{str}}
\rightarrow
(H_{\mathrm{str}},L_{\mathrm{str}},\mathcal D_{\mathrm{str}})
\rightarrow
\chi(b,s)
\rightarrow
F(s,t)
\rightarrow
(\sigma_{\mathrm{tot}},\rho).
$$

The strong observables are

$$
\sigma_{\mathrm{tot}}^{\mathrm{model}}(s)=\mathcal C_\sigma\,\Im F(s,0),
\qquad
\rho^{\mathrm{model}}(s)=\frac{\Re F(s,0)}{\Im F(s,0)}.
$$

## Full mathematical form currently in paper logic

### Local substrate state

For each local junction,

$$
\mathcal X_{ij}(k)
=
\Big(
\psi_i^{\mathrm{face}}(k),\,
\psi_j^{\mathrm{face}}(k),\,
U_{ij}(k),\,
\ell_{ij}(k),\,
T^{\mathrm{edge}}_{ij}(k),\,
T^{\mathrm{bulk}}_{ij}(k),\,
\mu^{\mathrm{edge}}_{ij}(k),\,
\mu^{\mathrm{bulk}}_{ij}(k),\,
\zeta_{ij}(k),\,
\phi_{ij}(k),\,
\varphi^{\mathrm{lock}}_{ij}(k)
\Big).
$$

### Split constitutive transport

$$
v^{\mathrm{edge}}_{ij}(k)
=
\sqrt{\frac{T^{\mathrm{edge}}_{ij}(k)}{\mu^{\mathrm{edge}}_{ij}(k)}},
\qquad
v^{\mathrm{bulk}}_{ij}(k)
=
\sqrt{\frac{T^{\mathrm{bulk}}_{ij}(k)}{\mu^{\mathrm{bulk}}_{ij}(k)}}\,e^{-\zeta_{ij}(k)}.
$$

The timing mismatch is

$$
\Delta t_{ij}(k)
=
\ell_{ij}(k)\left(
\frac{1}{v^{\mathrm{bulk}}_{ij}(k)}
-
\frac{1}{v^{\mathrm{edge}}_{ij}(k)}
\right).
$$

### Locking and junction filtering

The lock score is

$$
\Psi_{\mathrm{lock},ij}(k)
=
\exp\!\left(-\frac{\Lambda_{ij}(k)}{\lambda_{\mathrm{lock}}}\right),
$$

and the junction filter is

$$
J_{ij}(k)=\exp\!\big(-\kappa_{\mathrm{junc}}\,m_{ij}(k)\big).
$$

### Split response

The local attenuation and phase-slip are

$$
\Gamma_{ij}(k)=n_{ij}^{\mathrm{bulk}}(k)\,\sigma_{ij}^{\mathrm{bulk}}(k)\,v_{ij}^{\mathrm{bulk}}(k),
$$

$$
\Omega_{ij}(k)
=
\Omega_0
+
\Omega_\phi \sin\phi_{ij}(k)
+
\Omega_T
\left(
\frac{T^{\mathrm{edge}}_{ij}(k)-T^{\mathrm{bulk}}_{ij}(k)}
{T^{\mathrm{edge}}_{ij}(k)+T^{\mathrm{bulk}}_{ij}(k)}
\right).
$$

Then

$$
\mathcal R_{ij}(k)
=
\exp\!\big(-\Gamma_{ij}(k)\,\Delta t_{ij}(k)\big)\,
\exp\!\big(i\,\Omega_{ij}(k)\,\Delta t_{ij}(k)\big).
$$

The received state is

$$
\psi^{\mathrm{recv}}_{ij}(k)
=
J_{ij}(k)\,
\Big[
\psi^{\mathrm{edge}}_{ij}(k)
+
\mathcal R_{ij}(k)\,e^{i\phi_{ij}(k)}\,
\psi^{\mathrm{bulk}}_{ij}(k)
\Big].
$$

### Ordered lattice evolution

The ordered schedule is

$$
\mathcal P_N
=
\mathcal J_{e_N}\circ \cdots \circ \mathcal J_{e_1},
$$

with density evolution

$$
\rho_{k+1}
=
\mathcal J_{e_k}\,\rho_k\,\mathcal J_{e_k}^\dagger
+
\Xi_{e_k}[\rho_k].
$$

### Strong bridge objects

The transport harmonic is

$$
c_1(k)=\frac{1}{N}\sum_{n=1}^N u(s_n;k)\,e^{-i2\pi s_n},
\qquad
\delta_{\mathrm{geo}}(k)=\arg c_1(k).
$$

The energy-axis clock is

$$
\mathcal N(s)=\frac{\ln(s/s_M)}{\ln(s_{\mathrm{ref}}/s_M)}.
$$

The effective strong amplitude is

$$
\mathcal A_{\mathrm{str}}(s,b;k)
=
A_0\,
\mathcal N(s)\,
|c_1(k)|\,
e^{-\Gamma_{\mathrm{eff}}(s,b;k)\,\Delta t_{\mathrm{eff}}(s,b;k)}
e^{i\Phi_{\mathrm{str}}(s,b;k)},
$$

with

$$
\Phi_{\mathrm{str}}(s,b;k)
=
\Omega_{\mathrm{eff}}(s,b;k)\,\Delta t_{\mathrm{eff}}(s,b;k)
+
\delta_{\mathrm{geo}}(k)
+
\phi_{\mathrm{int}}.
$$

### Strong operator and dissipator

$$
O_{\mathrm{str}}(k)
=
\sum_{(i,j)\in E}
w_{ij}(k)\,
U_{ij}(k)^\dagger
\big(P_{\mathrm{edge}}-P_{\mathrm{bulk}}\big)
U_{ij}(k),
$$

$$
L_{\mathrm{str}}(k)
=
\sum_{(i,j)\in E}
\sqrt{\Gamma_{ij}(k)\,\Delta t_{ij}(k)}\;
U_{ij}(k)^\dagger P_{\mathrm{bulk}}U_{ij}(k),
$$

$$
H_{\mathrm{str}}(k)
=
\frac12\Big(
\mathcal A_{\mathrm{str}}(k)\,O_{\mathrm{str}}(k)
+
\mathcal A_{\mathrm{str}}(k)^*\,O_{\mathrm{str}}(k)^\dagger
\Big).
$$

### Eikonal closure

$$
\chi_{\mathrm{geo}}(b,s)=\mathcal W(b,s)\,\mathcal A_{\mathrm{str}}(s,b),
\qquad
\chi(b,s)=\chi_{\mathrm{SM}}(b,s)+\chi_{\mathrm{geo}}(b,s).
$$

The forward amplitude is

$$
F(s,t)
=
i\int_0^\infty b\,db\,
J_0\!\big(b\sqrt{-t}\big)\,
\Big[
1-e^{\,i\chi(b,s)}
\Big].
$$

## What is actually explicit in code now

Current strong files to treat as canonical:

- [integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py)
- [integration_artifacts/mastereq/strong_exact_transport_engine_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/integration_artifacts/mastereq/strong_exact_transport_engine_v1.py)
- [strong_amplitude_pack_hepdata_c4.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/strong_amplitude_pack_hepdata_c4.py)
- [run_strong_c5a_paper_run.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/run_strong_c5a_paper_run.py)

### Explicit transport objects now present

The following theorem-level strong-side objects now exist as code objects:

- `X_ij(k)` as `StrongLocalSubstrateState`
- `J_ij` as `StrongLocalStep`
- ordered schedule `P_N`
- density history `rho_history`
- strong projector candidate `P_s`
- explicit episode-level bridge reconstruction

So strong is no longer only a compressed amplitude core.

### Explicit bridge objects now present

Strong now also carries explicit:

- `c1_complex`
- `c1_abs`
- `delta_geo`
- `N_s`
- `A_str`
- `chi_geo`

in the running strong paper-run path.

### Current default bridge mode

The current strong paper-run default is

- `bridge_mode = "exact_transport_v1_operator"`

not the older `exact_full_closure_v2_operator`.

## Strong-side bugs already found and fixed

Two important strong-side issues were already isolated and fixed.

### SM branch geo leak

Earlier, the nominal SM branch was not geometrically neutral because
`geo_phase` effects were leaking even when `geo_A = 0`.

That leak is closed.

### Exact additive sign mismatch

The additive exact bridge originally inherited the wrong sign convention from
the older compressed source-modulation hook. That internal sign mismatch is
closed in the exact bridge modes.

## Exact transport engine status

The strong exact transport engine went through three real stages.

### Stage 1: explicit engine exists but too weak

At first:

- explicit objects existed,
- but leverage was too small.

### Stage 2: retained-schedule renormalization + explicit transport-response `c1`

After:

- renormalizing retained schedule weights,
- rebuilding `c1` from explicit local transport response,

the exact transport path became benchmark-positive.

### Stage 3: impact-map recheck

The next open loop was

$$
\text{episode} \to \chi_{\mathrm{geo}}(b,s) \to F(s,t).
$$

Three variants were tested:

1. old normalized dominant-mode profile  
   This was less literal.

2. fully local complex impact map  
   More literal, but it broke `rho`. Rejected.

3. current hybrid explicit-support impact map  
   Kept.

## Current hybrid explicit-support impact map

The current running strong impact map is:

- local impact support is built from explicit local transport nodes,
- local support is weighted by explicit local operator content,
- local support is spread over `b` through explicit local envelopes,
- the final complex coherent factor remains global as
  `A_str * operator_factor`.

So this is:

- more literal than the old normalized dominant-mode profile,
- less literal than the rejected fully local complex impact map.

That is the current honest strong state.

## Shared auxiliary structural layer

Strong is now connected to the same shared auxiliary substrate extension as weak:

$$
Q_{\mathrm{aux}}=(b,\phi,\tau,\kappa)
$$

in the current implemented `v2` realization.

This is not a strong-only patch. It is the same shared structural layer used on
the weak side.

## Current strong benchmark state

### Current strong default with hybrid exact transport impact map

At current default:

- `aux_v2_scale = 0.0`
  - `sigma_tot delta = +2.6781522047531325`
  - `rho delta = -1.0419173354966915`
  - strong total `= +1.6362348692564405`
- `aux_v2_scale = 0.5`
  - `sigma_tot delta = +2.8655062194739003`
  - `rho delta = -1.0723847902024772`
  - strong total `= +1.793121429271423`
- `aux_v2_scale = 1.0`
  - `sigma_tot delta = +3.0495076726947445`
  - `rho delta = -1.1034532191233666`
  - strong total `= +1.9460544535713779`
- `aux_v2_scale = 1.5`
  - `sigma_tot delta = +3.2261730366153643`
  - `rho delta = -1.1405003546569787`
  - strong total `= +2.0856726819583856`

So strong is benchmark-positive at the current exact transport default.

### Shared calibration current state

At the current frozen shared point

- `aux_v2_scale = 1.5`

the combined current reading is:

- weak medium total `= +5.175377`
- strong total `= +2.0856726819583856`
- combined total `= +7.261049681958386`

This is a one-shot shared structural calibration result, not a no-fit result.

## Current faithfulness verdict

The strong verdict should now be stated this way:

- mathematically: `full chain written`
- hook/microphysics: `explicit transport objects present`
- benchmark: `positive`
- faithfulness: `partially faithful / materially improved / still not theorem-level literal`

Strong has moved far beyond "compressed amplitude core only".

But strong is still not fully literal because:

1. the final impact-space map is still hybrid, not fully local complex,
2. `O_str/L_str/D_str` are explicit only at the reduced proxy level,
3. the final `episode -> chi_geo -> F` projection is still partially compressed.

## Open circles closed so far

The following strong circles should be treated as closed at the current level.

1. explicit strong bridge objects exist
2. explicit strong transport objects exist
3. SM geo leak bug is closed
4. exact additive sign mismatch is closed
5. exact transport path is benchmark-positive
6. current default is now more faithful exact transport, not the older operator proxy only
7. current impact map is more literal than the earlier normalized-profile path

## What still remains open

These are the real remaining strong open circles.

1. fully local complex impact map that does not break `rho`
2. theorem-level literal `episode -> chi_geo(b,s) -> F(s,t)` transport-to-impact closure
3. less compressed final `O_str/L_str/D_str` embedding
4. final sector-faithful closure beyond the current hybrid impact compromise

This is the correct place to continue from in future chats.

## Continuation boundary for future chats

If future work resumes from this file, the correct strong truth is:

- strong is no longer just patched compressed code,
- strong now has explicit transport objects and explicit bridge objects,
- strong is benchmark-positive at the current exact transport default,
- the last real honesty boundary is the final impact map,
- and the current default is a hybrid explicit-support impact map because the
  fully local complex impact attempt was tried and failed on `rho`.

That is the right starting truth.

## Update after theorem-localcomplex integration

The continuation boundary above is now outdated.

The fully local-complex impact path has since been integrated into the running
repo as

- `exact_transport_v3_theorem_localcomplex`

and benchmarked directly.

Reference point:

- `A = -0.003`
- `aux_v2_scale = 1.5`

Current direct strong result:

- `sigma_tot delta = +16.263922037673183`
- `rho delta = +23.062832905261985`
- strong total `= +39.32675494293517`

Additional grid audit:

- `A = 0` gives exactly zero delta
- `A -> -A` gives approximately odd sign response
- scaling with `|A|` is smooth
- positivity for negative `A` persists across `aux_v2_scale in {0.0, 0.5, 1.0, 1.5}`

So the current strong truth is no longer
`hybrid impact map because fully local complex failed`.

The current strong truth is:

- fully local-complex impact mode exists in running code,
- it is benchmark-positive,
- it passed the immediate false-positive/leakage audit,
- and local `rho_field / O_field / L_field / H_field / D_field` objects now exist.

The remaining caveat is now mainly upstream rather than in the final impact map:

- the base strong background evolution still comes from the compressed
  `EikonalC1State.advance_to(...)` motor,
- and local transport states are still lifted from that evolving state rather
  than generated from a deeper raw substrate transport engine.

## Experimental upstream-background closure attempt

An additional experimental mode was added:

- `exact_transport_v4_background_localcomplex`

This mode advances the strong background state with explicit
transport-episode-derived background fields rather than the older direct
`advance_to(...)` source motor.

At the current reference point

- `A = -0.003`
- `aux_v2_scale = 1.5`

its first result was

- `sigma_tot delta = +6.066929097054526`
- `rho delta = -3.3086917851887847`
- strong total `= +2.758237311865741`

After an anchored background update, the same mode now gives:

- `sigma_tot delta = +18.569326820928836`
- `rho delta = +0.5563613429358463`
- strong total `= +19.125688163864684`

Audit checks on the updated `v4` mode:

- `A = 0 -> total = 0.0`
- `A = -0.001 -> total = +6.413327923643344`
- `A = +0.003 -> total = -19.467091429009198`

So the upstream-closure direction is now benchmark-positive and more literal
than the previous `v3` default. The remaining strong full-closure gap is
therefore even narrower:

- local transport is still lifted from the evolving macro strong state,
- not yet generated from a deeper standalone raw substrate transport engine.
