# Weak Route-Free Fixed-Flavor Pullback

Current label: theorem target for route-free `H_geo` and memory extraction

Full physics closure? no

Targeted open circle:
- derive fixed-flavor physical observables from route-free edge-space transport without theorem-bundle basis leakage

## Edge-Space Positive Transport Object

The route-free kernel gives channel transport

```text
T_ch(E,L,x)
```

in the directed off-diagonal edge operator space

```text
E = span{F_ab = |b><a| : a != b}.
```

The positive channel object is

```text
C_ch = T_ch^dagger T_ch.
```

where `ch` is either appearance or disappearance.

`C_ch` is an edge-space covariance/energy-density object. It is not itself a flavor Hamiltonian.

## Canonical Edge-To-Flavor Contraction

Define the canonical Hilbert-Schmidt contraction

```text
P_f(C) = sum_{e,e'} C_ee' F_e^dagger F_e'.
```

This maps an edge-space PSD object to a fixed-flavor Hermitian operator.

If

```text
C >= 0,
```

then `P_f(C)` is positive because for any flavor vector `psi`,

```text
<psi|P_f(C)|psi>
  = sum_ee' C_ee' <F_e psi | F_e' psi>
  >= 0.
```

This is a CP contraction determined only by the off-diagonal flavor operator basis.

No moving theorem-bundle basis is introduced.

## Fixed-Flavor H_geo

The route-free fixed-flavor geometric Hamiltonian is the traceless Hermitian part of the contracted edge object:

```text
H_geo_fixed(E,L,x)
  = k(E) [ P_f(C_ch) - Tr(P_f(C_ch))/3 I ].
```

where

```text
k(E) = 1.267 / E_GeV.
```

The energy factor is the same propagation-unit conversion used by the existing fixed-flavor runtime.

This object:

- is expressed directly in fixed flavor basis
- is Hermitian and traceless
- has no internal Berry connection
- uses no route modes
- uses no basis sorting
- uses no support gate
- uses no benchmark normalization

## Fixed-Flavor Memory/Lindblad Family

Let the edge covariance have spectral decomposition

```text
C_ch = sum_n gamma_n |v_n)(v_n|.
```

Each edge eigenvector defines a fixed-flavor Lindblad operator

```text
L_n = Emb(v_n) = sum_e (v_n)_e F_e.
```

Normalize `L_n` by Hilbert-Schmidt norm only:

```text
L_n <- L_n / ||L_n||_HS.
```

The rate is adjusted by the same norm:

```text
gamma_n <- gamma_n ||L_n||_HS^2.
```

The fixed-flavor dissipator is then

```text
D[rho] =
  sum_n gamma_n (
      L_n rho L_n^dagger
    - 1/2 {L_n^dagger L_n, rho}
  ).
```

This is completely positive by construction if `C_ch >= 0`.

## Exact-History Memory Extension

For exact-history mode, use the same contraction at each lag:

```text
C_ch(tau_j) = T_ch(tau_j)^dagger T_ch(tau_j)
```

and either:

```text
Gamma_inst = spectrum(C_ch(0))
Weights_j  = spectrum(C_ch(tau_j))
```

or the non-diagonal operator matrix history:

```text
W_j,ee' = [C_ch(tau_j)]_ee'.
```

The second form is preferred because it preserves edge covariance without repeated eigenvector gauge choices.

## Appearance/Disappearance Difference

The pullback does not contain channel-specific tuning.

Channel dependence enters only through:

```text
Pi_app(alpha,beta)
Pi_dis(alpha)
Sigma_app or Sigma_dis
T_app or T_dis
C_app or C_dis.
```

The map

```text
C_ch -> H_geo_fixed
C_ch -> Lindblad/operator-history family
```

is universal.

## Closure Status

Core math closure:
- advanced but not complete
- fixed-flavor pullback is now defined without internal-frame connection
- stability/completeness proof across the full energy/support domain remains open

Operational observable closure:
- not closed
- active bridge has not yet been rewritten to use this pullback

Benchmark result:
- none
- benchmark validation must wait until route-free integration is complete

Immediate implementation target:
- add diagnostic-only pullback helpers to `weak_route_free_kernel_v1.py`
- verify Hermiticity, tracelessness, PSD-to-Lindblad positivity, and CP-form construction
