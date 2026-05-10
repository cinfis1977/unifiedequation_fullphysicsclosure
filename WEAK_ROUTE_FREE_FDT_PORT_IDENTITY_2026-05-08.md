# Weak Route-Free FDT Port Identity - 2026-05-08

## Current Label

Route-free local FDT port-identity candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is the relation between the retarded response kernel
and the physical Q-energy force-noise covariance.

Before this step, the split runtime had:

```text
response -> Hamiltonian / susceptibility
force-noise with S_Q -> CP decoherence
```

but the relation between these two objects was still open. The required question
was whether the split is forced by the Hamiltonian Q-sector port geometry or
whether it is only a convenient separation.

## Structural Identity

Files added:

- `weak_route_free_fdt_identity_v1.py`
- `tmp_route_free_fdt_identity_probe.py`

For the Q-sector lifted state:

```text
z = (y, y')
```

the energy matrix and physical covariance are:

```text
E_Q = diag(K_QQ, M_Q)
S_Q = E_Q^-1 = diag(K_QQ^-1, M_Q^-1)
```

The Q Poisson matrix is:

```text
J_Q =
[ 0       M_Q^-1 ]
[ -M_Q^-1  0     ]
```

The route-free force port satisfies:

```text
B_V = -J_Q C_V^dagger
```

and the physical covariance satisfies:

```text
A_Q S_Q C_V^dagger = J_Q C_V^dagger
```

Therefore, for the retarded response:

```text
R(t) = C_V exp(A_Q t) B_V
```

and the physical Q-energy correlation:

```text
N(t) = C_V exp(A_Q t) S_Q C_V^dagger
```

the local frozen-kernel identity is:

```text
R(t) = -dN(t)/dt
```

or in finite bins:

```text
integral_lo^hi R(t) dt = N(lo) - N(hi)
```

This is not a benchmark fit and does not introduce any scalar suppressor. It is
the co-located force/output identity of the Q-sector Hamiltonian port.

## Probe

Output:

- `out/weak_batch17_eval_20260401/route_free_fdt_identity_probe.json`

### Appearance

```text
port-adjoint residual norm = 0.0
covariance-generator residual norm = 0.0
response history norm = 1.168625791895613e-05
bin identity residual norm = 1.1065867875349792e-18
bin identity relative residual = 9.469128571430884e-14
correlation lag0 min eig = 0.00067913128542608
```

### Disappearance

```text
port-adjoint residual norm = 0.0
covariance-generator residual norm = 0.0
response history norm = 1.2669973369115898e-05
bin identity residual norm = 1.4365806429250604e-18
bin identity relative residual = 1.1338466159896152e-13
correlation lag0 min eig = 9.393749232428727e-07
```

## Interpretation

The diagnostic point verifies the local frozen-kernel port identity to numerical
precision:

- `B_V = -J_Q C_V^dagger`
- `A_Q S_Q C_V^dagger = J_Q C_V^dagger`
- `integral R = N(lo) - N(hi)`

This directly supports the split-runtime design:

- response is a susceptibility object
- physical Q-energy correlation is the noise object
- the two are linked by the Q-sector port identity

The result is still local/frozen-kernel. It does not by itself prove complete
positivity of the full non-autonomous reduced weak runtime.

The non-autonomous extension is documented separately in:

- `WEAK_ROUTE_FREE_NONAUTONOMOUS_FDT_EXTENSION_2026-05-08.md`

That extension shows that changing `S_Q(L)` and `C_V(L)` produce correction
terms that are not negligible in the diagnostic path.

## Closure Separation

Core math closure:

- Advanced, not complete.
- The response/noise split now has a local route-free FDT port identity.
- The identity is derived from `M_Q`, `K_QQ`, `K_EQ`, and the Q-sector Hamiltonian
  port structure.

Operational observable closure:

- Not complete.
- The production weak benchmark bridge has not been changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Decide whether the theorem-level runtime may use local-bin CP action plus
   explicit non-autonomous correction, or must
   use an enlarged auxiliary CP state.
2. Prove complete positivity for the chosen non-autonomous runtime.
3. Only after theorem-level runtime closure, integrate into the production weak
   bridge and benchmark as validation or falsification.

## Verdict

Current label: route-free local FDT port-identity candidate.

Full physics closure: no.

Targeted open circle: relation between retarded response and physical Q-energy
force-noise covariance.

What was actually done: added the Q Poisson-port identity, verified exact port
adjointness, verified the covariance-generator identity, and verified the binned
response/correlation identity to approximately `1e-13` relative residual.

Legacy/heuristic residue: no benchmark constants, scalar gates, clipping,
synthetic suppressors, route tables, or fitted covariance scales were
introduced.

Does this directly serve closure: yes, because the response/noise separation now
comes from the Q-sector Hamiltonian port structure rather than from an arbitrary
runtime split.

Benchmark relevance: none.
