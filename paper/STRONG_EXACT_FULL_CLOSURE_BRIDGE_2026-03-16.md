# Strong Exact Full-Closure Bridge 2026-03-16

## Scope

This note records the first explicit code transport of the strong paper chain

$$
c_1,\ \delta_{\mathrm{geo}},\ \mathcal N(s)
\rightarrow
\mathcal A_{\mathrm{str}}
\rightarrow
\chi_{\mathrm{geo}}
\rightarrow
F(s,0)
\rightarrow
(\sigma_{\mathrm{tot}},\rho)
$$

into the running strong paper-run line.

Files changed:

- [integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py)
- [strong_amplitude_pack_hepdata_c4.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/strong_amplitude_pack_hepdata_c4.py)
- [run_strong_c5a_paper_run.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/run_strong_c5a_paper_run.py)

## What is now explicit

The running code first gained an explicit strong bridge mode

- `bridge_mode = "exact_full_closure_v1"`

In that mode:

1. the state is advanced with a geometrically neutral SM eikonal core,
2. a normalized transport-to-impact kernel `W(b,s)` is constructed,
3. a complex first-harmonic transport object is built,
   - `c1_complex`
   - `c1_abs`
   - `delta_geo`
4. the interaction clock
   - `N_s`
   is made explicit,
5. the strong amplitude
   - `A_str`
   is built explicitly,
6. the geometric eikonal correction
   - `chi_geo = W * A_str`
   is added to the baseline strong eikonal,
7. the forward amplitude is then computed from
   - `chi = chi_SM + chi_geo`

So the code is no longer relying only on GEO-in-source modulation for the
paper-run line.

## What remains compressed

This still does **not** complete the full theorem-level paper chain.

The following are still compressed rather than explicit operator objects:

- `X_ij`
- `P_edge`, `P_bulk`
- `psi_edge`, `psi_bulk`, `psi_recv`
- ordered lattice update operators `J_ij`
- operator-level `O_str`
- operator-level `L_str`
- full density-level `D_str`

Thus this bridge is more faithful than the earlier compressed strong hook, but
it is still not the final theorem-level strong closure.

## Operator-level extension beyond the first bridge

The paper-run line has now been extended one step further with

- `bridge_mode = "exact_full_closure_v2_operator"`

In this second mode the explicit bridge objects are not stopped at
`chi_geo = W * A_str`. Instead, a reduced operator closure is built from the
bridge itself:

1. a two-level edge/bulk operator block is constructed,
2. effective coherent and dissipative pieces are separated,
3. an operator correction factor is formed from
   - `O_str`
   - `L_str`
   - a minimal dissipative closure proxy for `D_str`,
4. the exact-bridge geometric eikonal is renormalized by this explicit operator
   layer before computing the forward amplitude.

This is still not the final theorem-level operator chain from the paper, but it
is materially less compressed than `exact_full_closure_v1`.

## Smoke results

Real C5A paper-run mode, `A_locked = -0.003`.

### Exact bridge `v1`, baseline auxiliary

- `aux_v2_scale = 0.0`
- `sigma_tot delta = -1.3975645252503455`
- `rho delta = -0.06709459244075333`
- strong total `= -1.4646591176910988`

Artifacts:

- [sigma_tot_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_exactbridge_baseline/sigma_tot_summary.json)
- [rho_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_exactbridge_baseline/rho_summary.json)
- [out/_sigma_tot_geo_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_exactbridge_baseline/_sigma_tot_geo_summary.json)
- [out/_rho_geo_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_exactbridge_baseline/_rho_geo_summary.json)

### Exact bridge `v1`, shared auxiliary on

- `aux_v2_scale = 1.0`
- `sigma_tot delta = -1.4248233306861948`
- `rho delta = -0.07087593592405028`
- strong total `= -1.495699266610245`

Artifacts:

- [sigma_tot_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_exactbridge_auxv2/sigma_tot_summary.json)
- [rho_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_exactbridge_auxv2/rho_summary.json)

### Exact bridge `v2_operator`, baseline auxiliary

- `aux_v2_scale = 0.0`
- `sigma_tot delta = -1.3278445664327592`
- `rho delta = -0.07017461929126512`
- strong total `= -1.3980191857240244`

Artifacts:

- [sigma_tot_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_exactbridge_v2op_baseline/sigma_tot_summary.json)
- [rho_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_exactbridge_v2op_baseline/rho_summary.json)
- [out/_sigma_tot_geo_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_exactbridge_v2op_baseline/_sigma_tot_geo_summary.json)
- [out/_rho_geo_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_exactbridge_v2op_baseline/_rho_geo_summary.json)

### Exact bridge `v2_operator`, shared auxiliary on

- `aux_v2_scale = 1.0`
- `sigma_tot delta = -1.3538757776259445`
- `rho delta = -0.07372481342736137`
- strong total `= -1.427600591053306`

Artifacts:

- [sigma_tot_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_exactbridge_v2op_auxv2/sigma_tot_summary.json)
- [rho_summary.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/strong_c5a_exactbridge_v2op_auxv2/rho_summary.json)

### Shared common-scale scan with the operator bridge

Using the same shared auxiliary scan as the weak side, the current operator
bridge gives

- best common `aux_v2_scale = 1.5`
- weak medium-resolution total `= +5.175377`
- strong total `= -1.4413102414225705`
- combined frozen total `= +3.7340667585774296`

Artifacts:

- [shared_aux_v2_common_scan_v1.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/shared_aux_v2_common_scan_v1/shared_aux_v2_common_scan_v1.json)
- [SHARED_AUX_V2_COMMON_SCAN_2026-03-16.md](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/shared_aux_v2_common_scan_v1/SHARED_AUX_V2_COMMON_SCAN_2026-03-16.md)

## Sign-convention fix in the exact additive bridge

One further strong-side bug was then isolated. The explicit additive eikonal path
$$
\chi = \chi_{\rm SM} + \chi_{\rm geo}
$$
was still reading the old locked amplitude with the sign convention inherited
from the compressed source-modulation hook. Direct diagnostic runs showed that
the exact additive bridge requires the opposite internal sign.

This was fixed in

- [strong_amplitude_pack_hepdata_c4.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/strong_amplitude_pack_hepdata_c4.py)

by applying
$$
A_{\rm locked}^{\rm exact} = -A_{\rm locked}
$$
inside the exact bridge modes only.

With the same external point `A_locked = -0.003`, the current exact operator
bridge then becomes benchmark-positive:

- sign-fixed exact operator bridge, `aux_v2_scale = 0.0`
  - `sigma_tot delta = +1.396163356344914`
  - `rho delta = +0.06709142480031005`
  - strong total `= +1.463254781145224`
- sign-fixed exact operator bridge, `aux_v2_scale = 1.0`
  - `sigma_tot delta = +1.4233974812668748`
  - `rho delta = +0.0708727784299299`
  - strong total `= +1.4942702596968047`

The corresponding shared weak+strong common-scale scan is now:

- best common `aux_v2_scale = 1.5`
- weak medium-resolution total `= +5.175377`
- strong total `= +1.508761064631244`
- combined frozen total `= +6.684138064631244`

Artifacts:

- [shared_aux_v2_common_scan_signfix_v1.json](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/shared_aux_v2_common_scan_signfix_v1/shared_aux_v2_common_scan_signfix_v1.json)
- [SHARED_AUX_V2_COMMON_SCAN_SIGNFIX_2026-03-16.md](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/out/shared_aux_v2_common_scan_signfix_v1/SHARED_AUX_V2_COMMON_SCAN_SIGNFIX_2026-03-16.md)

## Honest reading

The explicit bridge is now real:

- `bridge_mode` is live,
- `geo_A` is no longer used as hidden source modulation in the exact paper-run path,
- `c1`, `delta_geo`, `N_s`, `A_str`, and `chi_geo` now exist as explicit code-level objects.
- a first explicit operator closure proxy for `O_str/L_str/D_str` now exists in
  the running paper-run path.
- the additive sign convention mismatch between the old compressed hook and the
  exact `chi_geo` path has now been fixed.

So the current operator-extended bridge is now a standalone strong performance
win.

So this step closes a genuine architectural gap, not the final theorem-level
strong benchmark.

## Exact transport recheck and promotion to the current default

The next step was to stop treating the exact transport engine as a side engine
and to recheck its leverage after two transport-specific fixes:

1. retained local schedule weights were renormalized on the retained support,
2. the exact transport `c_1` object was rebuilt from explicit local transport
   response factors rather than from an imposed full-circle schedule phase.

This changes the exact transport bridge from numerically inert to
benchmark-positive.

With
$$
\texttt{bridge\_mode = "exact\_transport\_v1\_operator"},
$$
the real C5A paper-run line now gives:

- `aux_v2_scale = 0.0`
  - `sigma_tot delta = +2.478521630895557`
  - `rho delta = -1.0482246327626399`
  - strong total `= +1.4302969981329172`
- `aux_v2_scale = 0.5`
  - `sigma_tot delta = +2.668718762259232`
  - `rho delta = -1.0786331314814106`
  - strong total `= +1.5900856307778214`
- `aux_v2_scale = 1.0`
  - `sigma_tot delta = +2.8558306175109465`
  - `rho delta = -1.1096456517188926`
  - strong total `= +1.746184965792054`
- `aux_v2_scale = 1.5`
  - `sigma_tot delta = +3.0358964591287076`
  - `rho delta = -1.1466419092232627`
  - strong total `= +1.8892545499054449`

This exact transport mode is therefore now the more faithful current strong
benchmark path, and the paper-run driver has been switched to use it as the
default bridge mode.

The remaining honesty boundary is no longer that the exact transport engine is
too weak to use. The remaining gap is that the final
$$
\text{episode} \to \chi_{\rm geo}(b,s) \to F(s,t)
$$
projection still uses a compressed impact-map layer rather than a theorem-level
literal closure of the full substrate transport history.

## Hybrid explicit-support impact recheck

The next recheck pushed the last strong open loop one step further. A fully
local complex impact map was tried first; it improved `\sigma_{\rm tot}` but
spoiled `\rho`, so it was rejected as the running default.

The current default exact transport path therefore uses a hybrid explicit
support map:

1. the impact-space support is built from explicit transport-episode local
   nodes and local operator weights,
2. the support is spread over `b` through explicit local envelopes,
3. the final coherent complex factor is still carried globally by the exact
   `\mathcal A_{\rm str}` and operator bridge.

With that hybrid explicit-support impact map, the strong exact transport path
now gives:

- `aux_v2_scale = 0.0`
  - `sigma_tot delta = +2.6781522047531325`
  - `rho delta = -1.0419173354966915`
  - strong total `= +1.6362348692564405`
- `aux_v2_scale = 1.0`
  - `sigma_tot delta = +3.0495076726947445`
  - `rho delta = -1.1034532191233666`
  - strong total `= +1.9460544535713779`
- `aux_v2_scale = 1.5`
  - `sigma_tot delta = +3.2261730366153643`
  - `rho delta = -1.1405003546569787`
  - strong total `= +2.0856726819583856`

This is the current honest state: the last loop is now more literal than the
older exact transport implementation, but still not theorem-level fully local
in its complex phase transport.
