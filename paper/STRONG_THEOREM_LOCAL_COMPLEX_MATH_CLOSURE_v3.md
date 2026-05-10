# Strong theorem-level local-complex math closure (v3)

This note records what is now closed on the **math side** for the strong-sector open loop

\[
\text{episode} \to \chi_{\mathrm{geo}}(b,s) \to F(s,t).
\]

## What was still compressed before

From the current strong note and current engine, the remaining strong math-side compressions were:

1. the final impact map was still hybrid rather than fully local complex,
2. the final `O_str/L_str/D_str` embedding was still reduced-proxy level,
3. the final `episode -> chi_geo -> F` map was still partially compressed.

Concretely, the current running `chi_geo_profile_from_episode(...)` in `strong_exact_transport_engine_v1.py`:

- builds explicit local support,
- spreads it with a chosen local envelope,
- replaces local complex content by `abs(operator_weight) * abs(step.response_factor)`,
- and then multiplies the final profile by a global coherent factor `A_str * operator_factor`.

So the current running path is indeed a **hybrid explicit-support impact map**, not theorem-level fully local complex.

## What the new v3 drop-in changes mathematically

The new file `strong_exact_transport_engine_v3_theorem_localcomplex_mathcomplete_DROPIN.py` adds a separate math-facing path that closes those three compressions on the current discrete grid.

### 1. Local impact propagator on the actual retained b-grid

The chosen Gaussian envelope is removed for the theorem path.

Instead, each retained transport node uses the **nodal hat basis** induced by the current `b` grid itself.
This means the impact propagator is the canonical piecewise-linear basis on the actual discrete grid, not an extra Gaussian smoothing choice.

### 2. Fully local complex transport coefficient

For each retained node `k`, the theorem path keeps the local complex transport coefficient

\[
A_k(s)
=
A_0\,\mathcal N(s)\,\eta_k\,\mathcal R_k\,e^{i(\phi_k+\phi_{\mathrm{int}})},
\]

where:

- `\eta_k = weight_k * projector_weight_k`,
- `\mathcal R_k = step.response_factor`,
- `\mathcal N(s)` is the usual energy-axis clock.

This is **not** collapsed to `abs(...)`, and there is **no final global coherent complex multiplier**.

### 3. Local operator and dissipator fields

For each retained node `k`, the theorem path now embeds

\[
O_k = U_k^\dagger (P_{\mathrm{edge}}-P_{\mathrm{bulk}}) U_k,
\]

\[
L_k = \sqrt{\Gamma_k\,\Delta t_k}\;U_k^\dagger P_{\mathrm{bulk}} U_k,
\]

on the same `b` grid as explicit local matrix fields.

So `O_str` and `L_str` are no longer only final reduced proxies in the theorem path.

### 4. Theorem-facing local-complex chi field

The final theorem-path eikonal contribution is

\[
\chi_{\mathrm{geo}}(b,s)
=
\sum_k A_k(s)\,\mathrm{Tr}(P_s O_k \rho_k)\,\varphi_k(b),
\]

where `\varphi_k(b)` is the normalized hat basis profile on the current discrete grid.

So the final `chi_geo(b,s)` now carries **each local transport step's own complex contribution** separately in `b` space.

## Honest boundary

This closes the **math side** of the remaining strong impact-map loop much more literally than the current running hybrid path.

What it does **not** claim:

- it does not claim that the running default should be replaced,
- it does not claim that `rho` remains benchmark-good,
- it does not claim final sector-faithful validation.

So the correct label is:

- **math-side theorem local-complex closure:** yes,
- **performance / rho-preserved default closure:** not yet,
- **final strong sector-faithful closure:** not yet.
