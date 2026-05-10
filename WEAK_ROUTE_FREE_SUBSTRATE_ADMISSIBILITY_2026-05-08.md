# Weak Route-Free Substrate Admissibility - 2026-05-08

## Current Label

Route-free substrate admissible-path condition.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the monotone feature-contraction condition:

```text
dK_QQ/dL <= 0
```

is a theorem of the existing weak substrate dynamics, or must remain an
explicit admissible-path condition.

## Existing Weak Substrate Lock RHS

The existing weak substrate lock equations in
`weak_full_closure_core_v1_DROPIN.py` are:

```text
dphi_lock/dL = omega_lock + c_q q + c_p p
dchi_eb/dL  = delta_k_eb + c_phi sin(phi_lock) + c_chi q
```

The energy-frame passivity condition is:

```text
sin(2 phi_lock) dphi_lock/dL >= 0
sin(2 chi_eb) dchi_eb/dL >= 0
```

Therefore, for the existing RHS, admissibility is exactly:

```text
sin(2 phi_lock) (omega_lock + c_q q + c_p p) >= 0
sin(2 chi_eb) (delta_k_eb + c_phi sin(phi_lock) + c_chi q) >= 0
```

These inequalities are not identities. They depend on the current substrate
state and coefficients.

## Diagnostic

Files:

- `weak_route_free_substrate_admissibility_v1.py`
- `tmp_route_free_substrate_admissibility_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_substrate_admissibility_probe.json`

This is a theorem-boundary diagnostic, not a benchmark and not an active-path
suppressor.

## Probe Results

Using the existing default coefficients:

```text
omega_lock = 0.02
delta_k_eb = 0.01
c_q = 0.2
c_p = 0.05
c_phi = 0.2
c_chi = 0.1
```

On an unrestricted local domain:

```text
q,p in [-0.2, 0.2]
phi_lock,chi_eb in [-0.8, 0.8]
```

the result is:

```text
point count = 23409
all points admissible = false
admissible fraction = 0.29257977700884275
phi marker min = -0.06997015221290537
chi marker min = -0.17339725058008626
```

Example counterexample:

```text
q = -0.2
p = -0.2
phi_lock = -0.8
chi_eb = 0.1
dphi/dL = -0.03
dchi/dL = -0.15347121817990456
phi marker = 0.029987208091245162
chi marker = -0.030490024212104463
```

On a positive lock-domain:

```text
q,p in [0, 0.2]
phi_lock,chi_eb in [0, 0.8]
```

the result is:

```text
all points admissible = true
admissible fraction = 1.0
```

## Interpretation

The existing weak substrate RHS does not prove monotone feature contraction on
the unrestricted local state space.

Therefore the current active theorem cannot honestly say:

```text
all substrate paths are CP-admissible
```

The correct current statement is:

```text
The energy-frame CP theorem holds on admissible substrate paths satisfying
dK_QQ/dL <= 0.
```

If the project wants unconditional weak closure, the substrate dynamics must be
rewritten or further constrained so that monotone feature contraction follows
from the model rather than from an external admissibility condition.

An intrinsic monotone lock dynamics candidate has now been added:

```text
theta' = mu_w (1 + q^2 + p^2 + (xi_ord - 1)^2) sin(2 theta)
```

This makes `dK_QQ/dL <= 0` structural for the lock variables. It is documented
in:

- `WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_DYNAMICS_2026-05-08.md`

## Closure Separation

Core math closure:

- Advanced, not complete.
- The substrate admissibility condition is now explicit.
- The existing weak substrate RHS is not globally admissible.

Operational observable closure:

- Candidate remains the energy-frame reduced-density projector runtime on
  admissible paths.
- No production runner was changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. The active theorem candidate accepts the intrinsic variational substrate law;
   see `WEAK_ROUTE_FREE_INTRINSIC_SUBSTRATE_ACCEPTANCE_2026-05-08.md`.
2. Use this legacy-RHS admissibility audit only as evidence that the old
   substrate RHS is not globally sufficient for theorem closure.
3. Do not add clipping, sign gates, projection, or post-hoc velocity correction
   to force admissibility; that would be a synthetic suppressor.
4. Only after theorem boundary is accepted, use benchmarks as validation or
   falsification.

## Verdict

Current label: route-free substrate admissible-path condition.

Full physics closure: no.

Targeted open circle: audit whether monotone feature contraction is automatic
for the legacy substrate RHS or only an admissible-path condition.

What was actually done: expressed the existing weak substrate RHS in the
energy-frame passivity inequalities and showed it is not globally admissible on
an unrestricted local state domain.

Legacy/heuristic residue: none in the active theorem path. The grid diagnostic
is not a solution and does not alter runtime dynamics.

Does this directly serve closure: yes, because it prevents the conditional CP
theorem from being overstated as unconditional full closure.

Benchmark relevance: none.
