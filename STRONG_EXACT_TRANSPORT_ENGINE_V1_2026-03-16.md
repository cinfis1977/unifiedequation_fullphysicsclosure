# Strong Exact Transport Engine v1 2026-03-16

## Scope

This note records the first explicit strong-side transport engine that carries
the paper objects

$$
\mathcal X_{ij}(k),\quad
\mathcal J_{ij},\quad
\mathcal P_N,\quad
\rho_{k+1},\quad
P_s
$$

as explicit code-level objects rather than as compressed summaries inside the
eikonal hook.

Main files:

- [strong_exact_transport_engine_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/integration_artifacts/mastereq/strong_exact_transport_engine_v1.py)
- [strong_exact_transport_engine_smoke_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/strong_exact_transport_engine_smoke_v1.py)

## What now exists explicitly

The new engine contains:

- local strong substrate state `X_ij(k)` as
  - `StrongLocalSubstrateState`
- literal local update object `J_ij`
  - `local_step_from_state(...)`
- ordered schedule
  - `run_transport_episode(...)`
- density history
  - `rho_history`
- explicit strong projector candidate
  - `P_s`
- explicit episode-level bridge reconstruction
  - `bridge_snapshot_from_episode(...)`

So the strong side now has a real starting point for the theorem-level chain
instead of relying only on the compressed eikonal motor.

## Smoke

Reproducible command:

```powershell
python strong_exact_transport_engine_smoke_v1.py
```

Current output after the retained-schedule renormalization and explicit
transport-response `c1` rebuild:

- `n_local_states = 16`
- `n_local_steps = 16`
- `trace_rho_final = 1.0`
- `P_s_trace = 1.0`
- `schedule_norm_max = 0.3310625116706881`
- `c1_abs = 0.6275083092224181`
- `delta_geo = 1.3107546553829228`
- `bridge_A_abs = 0.0005742999022155466`

These numbers now show both:

- the explicit `X_ij -> J_ij -> P_N -> rho -> P_s` chain is numerically alive,
- the chain carries nontrivial strong-side leverage.

## Honest boundary

This is still an initial engine.

It is **not yet**:

- the default strong paper-run path,
- the full 16-thread exact substrate realization,
- a locked exact replacement for the current strong exact-operator bridge.

With the same geometrically neutral SM core and explicit additive bridge, the
current exact transport path is now benchmark-positive on the real C5A line:

- `aux_v2_scale = 0.0`
  - `sigma_tot delta = +2.478521630895557`
  - `rho delta = -1.0482246327626399`
  - strong total `= +1.4302969981329172`
- `aux_v2_scale = 1.0`
  - `sigma_tot delta = +2.8558306175109465`
  - `rho delta = -1.1096456517188926`
  - strong total `= +1.746184965792054`
- `aux_v2_scale = 1.5`
  - `sigma_tot delta = +3.0358964591287076`
  - `rho delta = -1.1466419092232627`
  - strong total `= +1.8892545499054449`

So the exact transport engine is now both architecturally real and
benchmark-competitive enough to serve as the current strong paper-run default.

The main remaining work is now narrower. The engine already sits inside the
paper-run line, but the remaining exactness gap is to make

$$
\mathcal X_{ij}
\rightarrow
\mathcal J_{ij}
\rightarrow
\mathcal P_N
\rightarrow
\rho
\rightarrow
P_s
\rightarrow
O_{\rm str},L_{\rm str},D_{\rm str}
\rightarrow
\chi_{\rm geo}
\rightarrow
F(s,t)
$$

less compressed in the final `episode -> chi_geo -> F(s,t)` impact map.

## Hybrid explicit-support impact map

The next step attempted to make the final impact map fully local and fully
complex by distributing the local transport/operator phases directly over the
impact-parameter profile. That literal attempt improved `sigma_tot` but broke
`rho` badly, so it could not be kept as the running benchmark path.

The current running compromise is therefore:

- local explicit support in impact space is built from the exact transport
  episode itself,
- the support is distributed through local normalized envelopes centered on the
  retained transport nodes,
- but the final coherent complex factor is still carried globally by the exact
  `A_str * operator_factor` combination.

This is more literal than the older normalized dominant-mode profile, but less
literal than the failed fully local complex-impact attempt.

Current benchmark results with this hybrid explicit-support impact map:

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

So the current exact transport path remains benchmark-positive, is now more
literal in the impact projection than before, but still has one compressed
residue: the final complex coherent factor is not yet fully localized.
