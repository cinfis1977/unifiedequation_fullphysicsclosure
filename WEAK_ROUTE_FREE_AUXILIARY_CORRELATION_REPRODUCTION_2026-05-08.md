# Weak Route-Free Auxiliary Correlation Reproduction - 2026-05-08

## Current Label

Route-free local auxiliary force-noise reproduction candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the finite enlarged auxiliary CP boundary
actually reproduces the physical Q-energy force-noise kernel after tracing the
auxiliary sector.

The previous enlarged CP boundary was CP/TP as a joint GKSL system, but that did
not prove it reproduced the route-free physical force-noise kernel.

## Structural Result

Files added:

- `weak_route_free_auxiliary_correlation_reproduction_v1.py`
- `tmp_route_free_auxiliary_correlation_reproduction_probe.py`

The physical Q covariance in contractive coordinates is:

```text
S_tilde = P^{1/2} S_Q P^{1/2}
```

The finite auxiliary density is normalized:

```text
rho_aux = S_tilde / Tr(S_tilde)
```

Therefore the force-output bath ports must carry the model-derived amplitude:

```text
g_cov = sqrt(Tr(S_tilde))
```

This is not a fitted scale. It is the covariance intensity moved from an
unnormalized covariance operator into the finite normalized auxiliary
representation.

With bath operators:

```text
B_i = g_cov |0><C_i|
```

quantum regression gives:

```text
Tr[ B_i exp(L_aux t)(rho_aux B_j^dagger) ]
  = C_i exp(A_tilde t) S_tilde C_j^dagger
```

which is the physical force-noise kernel.

## Probe

Output:

- `out/weak_batch17_eval_20260401/route_free_auxiliary_correlation_reproduction_probe.json`

### Appearance

```text
covariance trace = 209990.22323572857
covariance min eig = 18734.896886634528
target history norm = 0.0018680888887865111
direct unscaled relative residual = 0.9999952378735324
direct scaled relative residual = 2.693742396506499e-15
regression unscaled relative residual = 0.9999952378735324
regression scaled relative residual = 3.342880479606981e-15
direct/regression scaled relative residual = 1.8787181457247248e-15
```

### Disappearance

```text
covariance trace = 209990.22323572857
covariance min eig = 18734.896886634528
target history norm = 0.0020150999950436115
direct unscaled relative residual = 0.9999952378735324
direct scaled relative residual = 3.4246552334985216e-15
regression unscaled relative residual = 0.9999952378735324
regression scaled relative residual = 3.9354499775202486e-15
direct/regression scaled relative residual = 1.903103975480888e-15
```

## Interpretation

The unscaled finite auxiliary fails for the expected reason: normalizing
`S_tilde` removes the covariance trace. The residual is essentially one.

The model-derived scale:

```text
sqrt(Tr(S_tilde)) = 458.2469020470608
```

restores the physical force-noise intensity. With this scale, both direct
amplitude propagation and quantum regression reproduce the physical force-noise
history to machine precision in the local frozen diagnostic point.

This supports the finite auxiliary boundary as an exact local force-noise
realization.

It does not yet prove full non-autonomous weak closure.

The non-autonomous path diagnostic is documented in:

- `WEAK_ROUTE_FREE_NONAUTONOMOUS_AUXILIARY_REPRODUCTION_2026-05-08.md`

That diagnostic shows that the finite normalized auxiliary needs a
covariance-trace gauge/cocycle when `Tr(S_tilde)` changes along the substrate
path.

## Closure Separation

Core math closure:

- Advanced, not complete.
- Local physical force-noise reproduction by the finite auxiliary is verified.
- The covariance scale is derived from the physical Q covariance trace, not
  fitted.

Operational observable closure:

- Not complete.
- No production weak bridge was changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Convert the covariance-trace cocycle into a local differential trace-gauge
   connection, or use an auxiliary representation carrying unnormalized
   covariance.
2. Show how the retarded response and non-autonomous correction are recovered by
   the same enlarged dynamics after tracing the auxiliary sector.
3. Prove complete positivity and trace preservation for the full path-level
   runtime.
4. Only after theorem-level runtime closure, integrate into the production weak
   bridge and benchmark as validation or falsification.

## Verdict

Current label: route-free local auxiliary force-noise reproduction candidate.

Full physics closure: no.

Targeted open circle: whether the finite enlarged auxiliary reproduces physical
force-noise.

What was actually done: verified that the scaled finite auxiliary quantum
regression reproduces the physical force-noise kernel to machine precision at
the local diagnostic point.

Legacy/heuristic residue: no benchmark constants, scalar gates, clipping,
synthetic suppressors, route tables, or fitted covariance scales were
introduced. The only scale is `sqrt(Tr(S_tilde))`, derived from the physical Q
covariance.

Does this directly serve closure: yes, because it turns the enlarged CP boundary
from a generic CP system into a local realization of the route-free physical
force-noise kernel.

Benchmark relevance: none.
