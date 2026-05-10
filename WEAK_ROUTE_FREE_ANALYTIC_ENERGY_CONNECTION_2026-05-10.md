# Weak Route-Free Analytic Energy-Frame Connection

Date: 2026-05-10

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: analytic energy-frame connection diagnostic exists.

Full physics closure: no.

Targeted open circle: interval-enclosed combined `K_i^cert` for numerical
step-control certification.

Benchmark relevance: none.

## Probe

Script:

```text
tmp_route_free_analytic_energy_connection_probe.py
```

Artifacts:

```text
out/weak_batch17_eval_20260401/route_free_analytic_energy_connection_129_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_analytic_energy_connection_257_py314_fastpc.json
```

Active path change:

```text
none
```

## Mathematical Point

The active energy-frame connection is:

```text
G_E(L) = d(E_Q(L)^{1/2})/dL * E_Q(L)^{-1/2}
```

The current active implementation approximates `d(E_Q^{1/2})/dL` with grid
finite differences. For the active route-free weak kernel, the Q energy metric
is diagonal:

```text
E_Q = diag(K_QQ, M_Q)
K_QQ = mu_w * (I + J_eta^T J_eta)
J_eta = diag(1, 1, cos(phi_lock), cos(chi_eb), 1)
M_Q = I
```

Therefore:

```text
E_Q = diag(
  2 mu_w,
  2 mu_w,
  mu_w(1 + cos(phi_lock)^2),
  mu_w(1 + cos(chi_eb)^2),
  2 mu_w,
  1, 1, 1, 1, 1
)
```

and `d(E_Q^{1/2})/dL` is analytic:

```text
d/dL sqrt(E_i) = 0.5 * E_i^{-1/2} * dE_i/dL
d/dL [mu_w(1 + cos(theta)^2)] = -mu_w sin(2 theta) theta'
```

with `theta'` supplied by the intrinsic substrate law.

This removes a finite-difference object from the theorem path and gives the
right object for interval enclosure.

## Results

129-point diagnostic:

```text
max_energy_gauge_op_delta_finite_vs_analytic = 2.9553009039291322e-05
max_damping_nuclear_delta_finite_vs_analytic = 6.934729887450803e-05
min_analytic_damping_eig = -0.0
max_analytic_over_finite_total_bound_ratio = 1.00532565460595
max_analytic_total_bound = 0.3603003677870857
max_finite_total_bound = 0.3583920851694601
```

257-point diagnostic:

```text
max_energy_gauge_op_delta_finite_vs_analytic = 7.450238246986367e-06
max_damping_nuclear_delta_finite_vs_analytic = 1.7901048017341693e-05
min_analytic_damping_eig = -0.0
max_analytic_over_finite_total_bound_ratio = 1.001361823755266
max_analytic_total_bound = 0.18032448291277206
max_finite_total_bound = 0.1800792964921839
```

## Interpretation

The analytic connection:

```text
preserves passivity;
matches the finite-difference connection under refinement;
keeps the combined step-bound scale essentially unchanged;
removes a grid-stencil dependency from the theorem object.
```

This is not yet an active runtime change. It is a diagnostic theorem candidate.

## Next Closure Step

The correct next step is to promote the analytic connection into a separate
active-candidate module and rerun the theorem gate/validation diagnostics
without changing benchmark-facing parameters.

Only after that should interval enclosures be built around:

```text
2||dH_aux/dL||_op
2||dH_int/dL||_op
2||dC/dL||_*
```

because those derivatives should be taken with respect to the analytic
energy-frame connection, not a finite-difference stencil.

No benchmark tuning, synthetic suppressor, fitted scale, or legacy weak bridge
dependency was introduced.

## Verdict

Current label: analytic energy-frame connection is ready as an active-candidate
replacement for the finite-difference connection.

Full physics closure: no.

What was actually done: derived and tested the analytic `d(E_Q^{1/2})/dL`
connection for the active diagonal Q energy metric and compared it against the
finite-difference connection on physical-baseline representative channels.

Legacy/heuristic residue: none added to the active solution path.

Does this directly serve closure: yes. It removes a numerical stencil from the
theorem object and makes interval enclosure of `K_i` mathematically meaningful.

Benchmark relevance: none.
