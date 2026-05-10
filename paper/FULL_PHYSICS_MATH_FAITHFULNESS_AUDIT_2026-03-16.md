# Full-Physics Math Faithfulness Audit 2026-03-16

## Scope

This note audits whether the current code paths actually implement the uploaded
full-physics math objects, rather than merely using code that is "in the same
spirit".

The audit was done in the requested order:

1. strong first pass
2. weak first pass
3. strong second pass after weak findings
4. weak second pass after strong findings

The source notes used as the mathematical reference are:

- [paper/strong_sector_full_dynamic_closure_DROPIN.md](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/paper/strong_sector_full_dynamic_closure_DROPIN.md)
- [WEAK_FULL_CLOSURE_MATH_COMPLETION_v1.md](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/WEAK_FULL_CLOSURE_MATH_COMPLETION_v1.md)

The main code paths checked are:

- [integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py)
- [strong_amplitude_pack_hepdata_c4.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/strong_amplitude_pack_hepdata_c4.py)
- [run_strong_c5a_paper_run.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/run_strong_c5a_paper_run.py)
- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)
- [weak_clean_observable_engine_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_observable_engine_v1.py)
- [weak_clean_pack_runner_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_pack_runner_v1.py)
- [weak_full_closure_core_v1_DROPIN.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_full_closure_core_v1_DROPIN.py)

## Verdict in one line

Neither sector is currently a fully faithful object-by-object implementation of
the uploaded full-physics math.

The stable conclusion after all four passes is:

- weak: `partially faithful / materially closer`
- strong: `partially faithful / still heavily compressed`

## Strong: first-pass audit

### Objects that are present in code

- split-path primitives:
  - `ell`
  - `v_edge`
  - `v_bulk`
  - `delta_t_eff`
  - `gamma_eff`
  - `omega_eff`
  - `psi_lock`
  - `j_filter`
- an internal state `chi_R(b,t), chi_I(b,t)`
- explicit paper-run bridge objects:
  - `c1_complex`
  - `c1_abs`
  - `delta_geo`
  - `N_s`
  - `A_str`
  - `chi_geo`
- forward amplitude proxy `F`
- observables `sigma_tot, rho`

These live mainly in
[strong_c1_eikonal_amplitude.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py).

### Objects that are only approximate or compressed

- `X_ij(k)`:
  - not represented as an explicit substrate-state object
  - replaced by low-dimensional parametric summaries inside `_split_microphysics`
- `P_edge`, `P_bulk`, `psi_edge`, `psi_bulk`, `psi_recv`:
  - not explicit code objects
  - replaced by scalar/effective response factors
- ordered lattice evolution `P_N` and local update operators `J_ij`:
  - not explicit
  - replaced by evolution in energy-like time `t = ln(s/s0)`
- `O_str`, `L_str`, `D_str`:
  - not explicit operator objects in the running code
  - only a compressed dissipative/coherent evolution exists

### Objects that are missing in theorem-level form

- explicit strong projector `P_s`
- exact transport-to-impact kernel `W(b,s)`
- exact operator-level unified-equation embedding

### Update after exact-bridge implementation

An explicit paper-run bridge has now been added in
[strong_c1_eikonal_amplitude.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/integration_artifacts/mastereq/strong_c1_eikonal_amplitude.py)
and
[strong_amplitude_pack_hepdata_c4.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/strong_amplitude_pack_hepdata_c4.py).

So the strong verdict becomes:

- explicit `c1 -> A_str -> chi_geo`: `present in the paper-run path`
- operator-level `O_str/L_str/D_str`: `first reduced proxy now present in the operator bridge path`
- theorem-level full strong closure: `still not complete`

### First-pass strong conclusion

Strong code is not a faithful implementation of the full paper object chain.
It is a compressed realization that borrows some of the same microphysical
ingredients.

## Weak: first-pass audit

### Objects that are present in code

- quadratic microscopic block structure:
  - `MicroscopicQuadraticKernel`
- edge Schur-complement reduction:
  - `Sigma_E`, `R_E`
- coherence matrix and weak basis:
  - `C_E`
  - `_weak_basis`
- strict-cycle transport path:
  - `transport_mode = "strict_cycle"`
- appearance/disappearance distinction:
  - `_edge_quantities`
  - `_disappearance_transport`
- mode observables:
  - `delta_modes`
  - `lambda_modes`
  - `omega_even_modes`
  - `omega_odd_modes`
  - `phi_gate_modes`
- projected geometric Hamiltonian:
  - `h_geo`
- projected dephasing rates:
  - `decoherence_rates`
- moving-basis connection:
  - `connection`
- exact-bridge integration into the runner:
  - [weak_full_closure_core_v1_DROPIN.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_full_closure_core_v1_DROPIN.py)
  - [weak_clean_pack_runner_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_pack_runner_v1.py)

### Objects that are only approximate or compressed

- exact `K(L)` from the full uploaded `H_sub`:
  - not derived from a literal symbolic Hessian of the uploaded substrate Hamiltonian
  - replaced by a structured `MicroscopicQuadraticKernel` builder
- route families / edge graph:
  - still come from
    [weak_clean_physical_topology_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_physical_topology_v1.py)
  - this is a model-choice topology layer, not a unique theorem-level consequence
- response derivatives `J_X`:
  - computed by finite differences in `_response_matrix`
  - not by an exact symbolic derivative of a closed `Sigma_w(X)` formula
- exact non-Markovian kernel:
  - written in the math notes
  - not numerically implemented in the runner
- theorem-level environment cumulant closure:
  - replaced by the implemented GKSL/active-band covariance reduction

### Objects that are missing in theorem-level form

- explicit numerical non-Markovian memory-kernel evolution
- exact symbolic substrate Hessian from the uploaded full Hamiltonian
- unique theorem-level derivation of the topology/route family itself

### First-pass weak conclusion

Weak is materially closer to the uploaded full-physics math than strong.
But it is still not a full object-by-object realization of the theorem-level
math note.

## Strong: second-pass audit after weak findings

After seeing what "closer to full math" looks like on the weak side, the strong
gap becomes sharper:

- weak has an explicit bridge object
- strong does not
- weak has explicit projected `H_geo`, `gamma_3`, `gamma_8`, `A`
- strong still jumps from split microphysics to a compressed eikonal motor
- weak exposes projector/reduction objects
- strong does not expose the corresponding `P_s`, `A_str`, `chi_geo`, `O_str`, `L_str`

One real bug was also found and fixed during this audit:

- the strong split hook had been leaking a live `geo_phase` into the nominal SM
  branch when `geo_A = 0`

That bug fix improved strong benchmarking, but it did **not** change the
underlying structural conclusion: strong remains compressed relative to the
uploaded math.

A second real bug has now been isolated inside the exact bridge line itself:

- the explicit additive bridge
  `chi = chi_SM + chi_geo`
  was using the old sign convention inherited from the compressed
  source-modulation hook

After flipping that internal sign in the exact bridge modes, the current strong
exact/operator path becomes benchmark-positive. This improves the strong verdict
numerically, but it still does **not** remove the structural audit verdict that
the theorem-level paper chain remains only partially realized.

## Weak: second-pass audit after strong findings

Running the same harsh standard back onto weak gives this stable picture:

- weak is not fake or merely "paper-shaped"
- but weak still contains replacement layers between the uploaded theorem-level
  math and the running numerics

The most important weak replacement layers are:

- structured quadratic kernel instead of literal full-Hessian derivation
- topology/route-family construction instead of unique substrate-derived graph
- GKSL implementation instead of exact non-Markovian propagation
- finite-difference response matrices instead of closed symbolic self-energy derivatives

So weak is **more faithful than strong**, but still not fully faithful in the
strict sense the user is asking for.

## Stable final answer after four passes

The answer did not change after repeating the audit order.

### Strong

- `exact`: no
- `approximate/compressed`: yes
- `main problem`: the full paper object chain is still collapsed into a stable
  eikonal amplitude core, even after the new explicit bridge and operator proxy

### Weak

- `exact`: no
- `approximate but materially faithful`: yes
- `main problem`: the bridge is explicit, but still not theorem-level literal in
  the sense of exact Hessian, exact symbolic response derivatives, and exact
  non-Markovian numerical realization

## Why this matters

This means the correct statement is not

- "the uploaded full-physics math has been implemented"

but rather

- "parts of the uploaded full-physics math have been implemented with unequal
  faithfulness across sectors"

with

- weak closer,
- strong farther.

That is the stable answer this audit converged to.

## Strong recheck after the explicit transport promotion

After the original audit, the strong side was pushed one level further:

- explicit `X_ij`, `J_ij`, `\mathcal P_N`, `\rho_k`, and `P_s` objects now live
  in
  [strong_exact_transport_engine_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/integration_artifacts/mastereq/strong_exact_transport_engine_v1.py),
- that engine is now wired into the real paper-run line through
  `bridge_mode = "exact_transport_v1_operator"`,
- and the current paper-run default has been switched to that exact transport
  mode.

This improves the strong audit verdict materially:

- strong is still **not** theorem-level literal,
- but it is no longer fair to describe it only as a compressed amplitude core,
- because the explicit transport objects now exist and are used in the running
  benchmark path.

The stable updated strong verdict is therefore:

- `strong: partially faithful / explicit transport objects now present / still
  compressed in the final episode-to-impact projection`

The remaining non-literal step is mainly the final
`episode -> chi_geo(b,s) -> F(s,t)` impact map, not the absence of explicit
transport objects themselves.

After that recheck, the strong side is slightly stronger than this first update
already stated: the impact map is no longer only the old globally normalized
dominant-mode profile. The current exact transport default now builds impact
support from explicit local transport nodes plus local operator weights, then
spreads that support over `b` with explicit local envelopes.

But the audit verdict does not fully change, because a fully local complex
impact map still fails numerically on `rho`. So the current running strong path
remains:

- `more literal than before`,
- `benchmark-positive`,
- but `not yet theorem-level fully local in the final complex impact phase`.
