# Weak Edge-Lift Projector And Coupling Derivation

Current label: route-free projector/coupling theorem target

Full physics closure? no

Targeted open circle:
- define the source/target edge lift and substrate-edge coupling map without static route topology
- make `_route_modes` removable in principle

## Primitive Flavor Operator Space

Let

```text
H_f = C^3
```

with flavor basis

```text
|e>, |mu>, |tau>.
```

Define the directed off-diagonal edge operator

```text
F_ab = |b><a|,  a != b.
```

The edge space is the Hilbert-Schmidt off-diagonal operator space

```text
E = span{F_ab : a != b}
```

with inner product

```text
(F_ab | F_cd) = Tr(F_ab^dagger F_cd) = delta_ac delta_bd.
```

This replaces phenomenological route modes. The six edge labels are:

```text
e->mu, mu->e, e->tau, tau->e, mu->tau, tau->mu.
```

No route weights, delays, locks, gate phases, holonomy phase tables, or orientation constants are present.

## Edge Lift Of A Flavor Operator

For any flavor-space operator `A`, define the off-diagonal edge lift

```text
ell(A)_ab = Tr(F_ab^dagger A) = <b|A|a>,  a != b.
```

Equivalently,

```text
ell : End(H_f) -> E.
```

The inverse embedding of an edge vector `v in E` is

```text
Emb(v) = sum_{a != b} v_ab F_ab.
```

The edge projector onto a set of directed edges `S` is

```text
Pi_S = sum_{(a,b) in S} |F_ab)(F_ab|.
```

This construction is basis-fixed in physical flavor space, so it is compatible with the fixed-flavor runtime.

## Source And Target Projectors

For a channel `alpha -> beta`, define physical flavor projectors

```text
P_alpha = |alpha><alpha|
P_beta  = |beta><beta|.
```

### Appearance

The physical appearance edge sector is the Hermitian closure of the directed source-target edge:

```text
S_app(alpha,beta) = {(alpha,beta), (beta,alpha)}.
```

The appearance edge projector is

```text
Pi_app(alpha,beta)
  = |F_alpha beta)(F_alpha beta|
  + |F_beta alpha)(F_beta alpha|.
```

This is not a route selector. It is the minimal off-diagonal operator sector required to represent a Hermitian source-target conversion object.

The self-energy conversion block is

```text
Sigma_app =
    Pi_alpha beta Sigma_E Pi_beta alpha
  + Pi_beta alpha Sigma_E Pi_alpha beta,
```

where

```text
Pi_alpha beta = |F_alpha beta)(F_alpha beta|.
```

The route-free appearance transport object is

```text
T_app = R_E Sigma_app R_E.
```

The corresponding positive object is

```text
C_app = T_app^dagger T_app.
```

No post-inversion damping, support gate, or survival-tail filter is allowed.

### Disappearance

For disappearance of source flavor `alpha`, the physical return/excursion edge sector is all directed edges touching `alpha`:

```text
S_dis(alpha) = {(alpha,gamma), (gamma,alpha) : gamma != alpha}.
```

The disappearance edge projector is

```text
Pi_dis(alpha)
  = sum_{gamma != alpha}
      |F_alpha gamma)(F_alpha gamma|
    + |F_gamma alpha)(F_gamma alpha|.
```

The route-free disappearance self-energy block is

```text
Sigma_dis = Pi_dis Sigma_E Pi_dis.
```

The route-free disappearance transport object is

```text
T_dis = R_E Sigma_dis R_E.
```

The positive object is

```text
C_dis = T_dis^dagger T_dis.
```

## SM-Derived Physical Operator Features

Let the fixed-flavor SM Hamiltonian be

```text
H_SM(E,L) = k(E) [H_vac + H_matter(E,L)].
```

Split it into diagonal and off-diagonal parts:

```text
H_D = diag(H_SM)
H_O = H_SM - H_D.
```

Define five route-free Hermitian feature operators:

```text
G_q   = Re_off(H_SM)
G_p   = Im_off(H_SM)
G_phi = i [P_e, H_O]
G_chi = i [H_D, H_O]
G_xi  = H_D - Tr(H_D)/3 I.
```

where

```text
Re_off(H)_ab = Re(H_ab),  a != b
Im_off(H)_ab = i Im(H_ab) as a Hermitian off-diagonal operator.
```

Each nonzero feature is normalized by its Hilbert-Schmidt norm:

```text
hat G_r = G_r / ||G_r||_HS.
```

If `G_r = 0`, the corresponding column is omitted.

These feature operators are derived from SM flavor geometry and matter structure. They are not fitted route objects.

## Substrate Coordinates And Feature Map

Use the exact-history substrate state

```text
x = (q, p, phi_lock, chi_eb, xi_ord).
```

Define the bounded substrate feature map

```text
eta(x) =
(
  q,
  p,
  sin(phi_lock),
  sin(chi_eb),
  xi_ord - 1
).
```

Its Jacobian is

```text
J_eta(x) =
diag(
  1,
  1,
  cos(phi_lock),
  cos(chi_eb),
  1
).
```

The use of sine/cosine for phase variables is forced by phase periodicity, not by benchmark behavior.

## Coupling Map C_x

Define the edge-lifted physical feature columns

```text
v_r(E,L) = ell(hat G_r(E,L)).
```

Collect them into

```text
C_f(E,L) = [v_q, v_p, v_phi, v_chi, v_xi].
```

The substrate-edge coupling map is the Jacobian-pulled feature map

```text
C_x(E,L,x) = C_f(E,L) J_eta(x).
```

The route-free edge/environment coupling block is then

```text
K_EQ(E,L,x) = mu_w C_x(E,L,x).
```

This replaces the old route-dependent `K_EQ` laws.

There is no appearance/disappearance-specific coefficient in `K_EQ`. Channel dependence enters only through the physical source/target projectors used downstream to define `Sigma_app` or `Sigma_dis`.

## Substrate Quadratic Form

The minimal route-free substrate quadratic form is built from the canonical metric and the feature Jacobian:

```text
M_Q = I_5
K_QQ = mu_w (I_5 + J_eta^T J_eta)
```

This gives a positive substrate stiffness without inserting route or benchmark constants.

The exact-history dissipative metric is the positive Gram form of the substrate feature velocity:

```text
u_eta = J_eta(x) dx/dL
Gamma_Q =
  mu_w |u_eta><u_eta| / <u_eta,u_eta>,  if u_eta != 0,
  0,                                  otherwise.
```

This is a normalized direction selector, not a damping gate. Its amplitude is fixed by `mu_w`; its direction is fixed by the exact-history substrate flow.

The antisymmetric substrate transport form is

```text
B_Q = mu_w skew(eta u_eta^T - u_eta eta^T)
```

where

```text
skew(A) = (A - A^T)/2.
```

This is the canonical area form generated by the substrate feature trajectory.

## Edge Quadratic Form

Let `L_E` be the directed-edge graph Laplacian induced by the complete flavor graph incidence. With the Hilbert-Schmidt edge basis:

```text
M_E = I_6
K_EE = mu_w (I_6 + L_E)
```

The edge dissipative form is pulled from the substrate coupling:

```text
Gamma_E = C_x Gamma_Q C_x^dagger.
```

The edge antisymmetric transport form is the restriction of the SM Liouvillian to off-diagonal flavor operators:

```text
A_E(e,e') = (F_e | -i[H_SM, F_e'])
```

and

```text
B_E = skew(A_E).
```

This uses the physical SM generator, not a route holonomy table.

## Schur Complement

The route-free microscopic operator is

```text
D_E = K_EE - omega^2 M_E + i omega (Gamma_E + B_E)
D_Q = K_QQ - omega^2 M_Q + i omega (Gamma_Q + B_Q)
Sigma_E = K_EQ D_Q^{-1} K_EQ^dagger
R_E = (D_E - Sigma_E)^{-1}.
```

All quantities are now generated from:

- fixed flavor projectors
- SM Hamiltonian
- exact-history substrate state and flow
- graph incidence
- normalization
- weak scale `mu_w`

## What This Closes And Does Not Close

Core math closure:
- partially advanced
- edge-lift projectors and `C_x` are now defined without route tables
- the exact proof of completeness and stability of the route-free Schur object is still open

Operational observable closure:
- not closed
- no active runner has been rewritten to use this kernel yet

Benchmark result:
- none
- benchmark must not be used to choose any part of this construction

Immediate implementation target:
- create a diagnostic-only route-free kernel module implementing the definitions above
- do not integrate it into the benchmark path until Hermiticity, positivity, gauge/representation consistency, and selector behavior are audited
