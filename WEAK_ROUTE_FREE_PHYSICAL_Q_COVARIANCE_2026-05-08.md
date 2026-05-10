# Weak Route-Free Physical Q Covariance - 2026-05-08

## Current Label

Route-free physical Q-covariance candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is the previous use of canonical contractive covariance
`S = I` in the force-noise kernel.

`S = I` is mathematically convenient in the Lyapunov-contractive coordinates,
but it is not the physical Q-sector fluctuation state. The weak route-free
runtime needs the Q covariance to be derived from the substrate quadratic energy
object, not chosen by coordinate convenience.

## Structural Candidate

Files added:

- `weak_route_free_physical_q_covariance_v1.py`
- `tmp_route_free_physical_q_covariance_probe.py`

For the route-free Q-sector lift:

```text
z = (y, y')
z' = A_Q z + B_QE u
```

with:

```text
A_Q =
[ 0          I                 ]
[ -M_Q^-1 K_QQ  -M_Q^-1(Gamma_Q + B_Q) ]
```

the physical quadratic Q energy is:

```text
E_Q(z) = y^dagger K_QQ y + y'^dagger M_Q y'
```

The covariance candidate is therefore:

```text
S_Q = diag(K_QQ^-1, M_Q^-1)
```

This introduces no temperature, fit scale, benchmark factor, gate, or suppressor.
It is the unit covariance associated with the model's own quadratic energy
normalization.

The corresponding Langevin balance is:

```text
Q_L = -(A_Q S_Q + S_Q A_Q^dagger)
```

For the current route-free kernel this reduces to:

```text
Q_L =
[ 0                         0 ]
[ 0   2 M_Q^-1 Gamma_Q M_Q^-1 ]
```

because `B_Q` is skew/gyroscopic and does not inject dissipation.

## Probe

Output:

- `out/weak_batch17_eval_20260401/route_free_physical_q_covariance_probe.json`

The Q-sector covariance and Langevin balance are channel-independent for the
same local runtime point.

Recorded facts:

```text
energy min eig = 0.0046208833866839575
energy max eig = 1.0
covariance min eig = 1.0
covariance max eig = 216.4088370811757
contractive covariance min eig = 18734.896886634528
contractive covariance max eig = 25171.398470846892
Langevin noise min eig = -0.0
Langevin noise max eig = 0.01
Langevin expected residual = 0.0
```

### Appearance Force Noise

Identity contractive covariance:

```text
lag0 norm = 2.9105038293292335e-08
block-Toeplitz min eig = 6.092662542869399e-12
```

Physical Q-energy covariance:

```text
lag0 norm = 0.0006252012234603684
lag8 norm = 0.0006184357088935845
lag0 min eig = 0.0001697739815435132
block-Toeplitz min eig = 1.3674353732616608e-08
physical/identity lag0 norm ratio = 21480.858989436714
```

### Disappearance Force Noise

Identity contractive covariance:

```text
lag0 norm = 3.171995055377829e-08
block-Toeplitz min eig = 7.155139528470925e-15
```

Physical Q-energy covariance:

```text
lag0 norm = 0.0006744156024159143
lag8 norm = 0.0006670810640438307
lag0 min eig = 2.3483213367828183e-07
block-Toeplitz min eig = 1.7922705050522963e-11
physical/identity lag0 norm ratio = 21261.559070607756
```

## Runtime Integration

The active route-free split runtime was updated to use the physical Q-energy
covariance for the force-noise CP channel.

The retarded response channel remains separate:

```text
response -> Hamiltonian / susceptibility
force-noise with S_Q -> CP decoherence
```

The old `S = I` force-noise object is now diagnostic comparison only.

## Local FDT Port Identity

The local frozen-kernel response/noise relation is documented separately in:

- `WEAK_ROUTE_FREE_FDT_PORT_IDENTITY_2026-05-08.md`

At the same diagnostic point, the route-free Q-sector satisfies:

```text
B_V = -J_Q C_V^dagger
A_Q S_Q C_V^dagger = J_Q C_V^dagger
integral_lo^hi R(t) dt = N(lo) - N(hi)
```

with binned relative residuals around `1e-13`. This means the physical
Q-covariance is not merely a PSD choice; it is tied to the retarded response by
the local Hamiltonian port identity.

## Closure Separation

Core math closure:

- Advanced, not complete.
- A model-derived Q fluctuation covariance now replaces the coordinate
  covariance in the active split-runtime candidate.
- The covariance satisfies the expected Q-sector Langevin balance exactly in
  the diagnostic point.

Operational observable closure:

- Not complete.
- This is still a route-free runtime candidate, not the production weak
  benchmark bridge.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Extend the local frozen-kernel FDT port identity to the non-autonomous
   substrate path, including changing `A_Q`, `S_Q`, and ports.
2. Decide whether the local-bin CP action is enough, or whether the theorem
   requires a full enlarged non-Markovian CP state with auxiliary Q degrees of
   freedom.
3. Integrate the resulting theorem-level runtime into the production weak
   bridge only after the math path is closed.
4. Only then use benchmarks as validation or falsification.

## Verdict

Current label: route-free physical Q-covariance candidate.

Full physics closure: no.

Targeted open circle: replace coordinate covariance `S = I` with model-derived
Q-sector fluctuation covariance.

What was actually done: derived `S_Q = diag(K_QQ^-1, M_Q^-1)`, verified the
Langevin balance residual is zero, verified diagnostic force-noise
block-Toeplitz positivity, and made the split runtime use this physical
covariance for CP decoherence.

Legacy/heuristic residue: no benchmark constants, scalar gates, clipping,
synthetic suppressors, route tables, or temperature-like tuning parameters were
introduced. The old identity covariance is retained only as diagnostic
comparison.

Does this directly serve closure: yes, because it replaces a coordinate
convenience with a covariance derived from the route-free Q-sector quadratic
energy.

Benchmark relevance: none.
