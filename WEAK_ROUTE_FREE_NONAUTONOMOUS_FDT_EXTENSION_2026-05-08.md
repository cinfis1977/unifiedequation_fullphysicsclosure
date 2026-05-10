# Weak Route-Free Non-Autonomous FDT Extension - 2026-05-08

## Current Label

Route-free non-autonomous FDT correction identity candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is extending the local frozen-kernel FDT port identity
to a path where:

```text
A_Q = A_Q(L)
S_Q = S_Q(L)
C_V = C_V(L)
B_V = B_V(L)
```

The local identity:

```text
R(t) = -dN(t)/dt
```

is not sufficient for a changing substrate path. The non-autonomous path has
additional terms from changing physical covariance and changing force-output
port.

## Structural Identity

Files added:

- `weak_route_free_nonautonomous_fdt_v1.py`
- `tmp_route_free_nonautonomous_fdt_probe.py`

Let `U(L,s)` be the Q-sector propagator:

```text
partial_L U(L,s) = A_Q(L) U(L,s)
U(s,s) = I
```

Define final-output correlation and retarded response:

```text
N(L,s) = C_V(L) U(L,s) S_Q(s) C_V(s)^dagger
R(L,s) = C_V(L) U(L,s) B_V(s)
```

The local port identities at source time `s` are:

```text
B_V(s) = -J_Q(s) C_V(s)^dagger
A_Q(s) S_Q(s) C_V(s)^dagger = J_Q(s) C_V(s)^dagger
```

Therefore:

```text
partial_s N(L,s) = R(L,s) + Q_corr(L,s)
```

with:

```text
Q_corr(L,s) =
  C_V(L) U(L,s) [ S_Q'(s) C_V(s)^dagger
                + S_Q(s) partial_s C_V(s)^dagger ]
```

Equivalently, for a source interval `[a,b]`:

```text
integral_a^b R(L,s) ds =
  N(L,b) - N(L,a) - integral_a^b Q_corr(L,s) ds
```

This is the non-autonomous correction form. No benchmark or fitting constant is
involved.

## Probe

Output:

- `out/weak_batch17_eval_20260401/route_free_nonautonomous_fdt_probe.json`

The diagnostic uses the existing route-free substrate path from `L=0` to `L=2`
and checks grid refinement.

### Appearance

```text
dL = 0.125000
relative residual = 0.056334663892531965
correction / response = 7.1422571404563175

dL = 0.062500
relative residual = 0.019771093347389714
correction / response = 7.148425877856687

dL = 0.031250
relative residual = 0.006956610157320567
correction / response = 7.150086239711083

dL = 0.015625
relative residual = 0.0024529207685173604
correction / response = 7.150516062219481
```

### Disappearance

```text
dL = 0.125000
relative residual = 0.06984886148203527
correction / response = 9.121669114929917

dL = 0.062500
relative residual = 0.024505824102272852
correction / response = 9.12935328116908

dL = 0.031250
relative residual = 0.008622406640442365
correction / response = 9.131416376751064

dL = 0.015625
relative residual = 0.0030403747518336537
correction / response = 9.131949848278326
```

The local algebraic residuals remain machine-level:

```text
max port-adjoint residual = 0.0
max covariance-generator residual ~ 5e-19
```

## Interpretation

The non-autonomous correction identity is supported by grid refinement:

- absolute interval residual decreases under refinement
- relative residual decreases under refinement
- local port identities remain exact at each path point

The correction term is not small. In this diagnostic path:

- appearance correction is about `7.15x` the response norm
- disappearance correction is about `9.13x` the response norm

Therefore a theorem-level non-autonomous weak runtime cannot simply reuse the
frozen identity and ignore `S_Q'` and `C_V'`. That would be a structural error,
not a harmless approximation.

The direct reduced correction-patch option was tested separately in:

- `WEAK_ROUTE_FREE_CORRECTION_CP_OBSTRUCTION_2026-05-08.md`

That diagnostic shows the correction coefficient is non-Hermitian and not
block-positive, so it must not be inserted directly into the local CP
dissipator.

The active theorem direction therefore moves to the enlarged auxiliary CP
boundary documented in:

- `WEAK_ROUTE_FREE_ENLARGED_CP_DYNAMICS_2026-05-08.md`

## Closure Separation

Core math closure:

- Advanced, not complete.
- The local FDT identity now has a non-autonomous correction form.
- The correction form identifies exactly which terms are missing from a naive
  frozen-kernel runtime.

Operational observable closure:

- Not complete.
- The current split runtime is still a local-bin CP candidate, not a full
  non-autonomous exact-history closure.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Build system-plus-Q dynamics whose
   trace-out reproduces the non-autonomous response/noise relation.
2. Determine whether a finite auxiliary state is sufficient or a Gaussian/thermal
   auxiliary dilation is required for physical covariance scale.
3. Only after that theorem path is complete, integrate into the
   production weak bridge and use benchmarks as validation or falsification.

## Verdict

Current label: route-free non-autonomous FDT correction identity candidate.

Full physics closure: no.

Targeted open circle: extend the local response/noise identity to changing
substrate paths.

What was actually done: added a non-autonomous path identity with explicit
`S_Q'` and `C_V'` correction terms, and verified the interval identity under
grid refinement.

Legacy/heuristic residue: no benchmark constants, scalar gates, clipping,
synthetic suppressors, route tables, or fitted covariance scales were
introduced. Numerical finite differences and trapezoid quadrature are
diagnostic-only.

Does this directly serve closure: yes, because it prevents the local frozen FDT
identity from being incorrectly promoted to a full non-autonomous theorem.

Benchmark relevance: none.
