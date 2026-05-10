# Weak representation map audit - 2026-05-07

## Status

Full physics closure: no.

This note audits the representation map between:

- the physical flavor density matrix \(\rho\);
- the theorem-bundle basis \(V(E,x)\);
- the geometric Hamiltonian \(H_{\rm geo}\);
- the moving-basis connection \(A_{\rm conn}\).

Benchmark relevance: none. This is an object-level closure audit.

## Fixed flavor representation in the core

The exact-history core stores

\[
\rho(L) \in \mathbb{C}^{3\times 3}
\]

and extracts probabilities as

\[
P_\alpha(L) = \operatorname{Re}\rho_{\alpha\alpha}(L).
\]

The initial state is created by

\[
\rho_{\alpha\beta}(0)=\delta_{\alpha f}\delta_{\beta f}.
\]

Therefore the propagated density matrix is represented in the fixed physical flavor basis unless an explicit representation map is applied.

No such explicit moving-bundle representation map is currently applied to \(\rho\) before probability extraction.

## The theorem-bundle basis

The weak bridge constructs a basis

\[
V(E,x)
\]

from the intrinsic theorem object:

- appearance: the current candidate uses the sigma-branch triple;
- disappearance: BATCH17 uses the return-sector triple.

This basis is an internal edge/theorem-bundle frame used to diagonalize the PSD object and resolve degeneracies.

It is not, by itself, the physical flavor basis.

## How \(H_{\rm geo}\) is currently projected

The bridge constructs observables and responses in the theorem basis, lifts them to the edge representation,

\[
O_{\rm edge}=VOV^\dagger,\qquad J_{\rm edge}=VJV^\dagger,
\]

forms

\[
\Delta H_{\rm edge}
=
\sum_a \operatorname{Herm}(J_{a,\rm edge}O_{a,\rm edge}),
\]

and then maps back:

\[
\Delta H_w
=
V^\dagger \Delta H_{\rm edge}V.
\]

The returned object is

\[
H_{\rm geo}
=
\frac{1.267}{E}\left(
\Delta H_w-\frac{\operatorname{tr}\Delta H_w}{3}I
\right).
\]

So \(H_{\rm geo}\) is already returned in the weak/theorem coordinates selected by \(V\), then inserted into the fixed flavor-space propagation.

This remains an open representation issue, but focused disappearance probes show \(H_{\rm geo}\) is not the active disappearance failure layer.

## How \(A_{\rm conn}\) is currently inserted

The exact-history core constructs

\[
H_{\rm total}
=
k(E)(H_{\rm vac}+H_{\rm matter})
+
H_{\rm geo}
-
A_{\rm conn}.
\]

The connection is supplied by

\[
A_{\rm conn}
=
iV^\dagger\frac{dV}{dL}
\quad \text{up to traceless Hermitian projection}.
\]

Focused layer isolation showed:

- removing \(A_{\rm conn}\) returns disappearance probabilities almost exactly to SM;
- removing \(H_{\rm geo}\) does not.

A direct raw-frame Berry construction reproduces the same failing connection, so the issue is not a derivative implementation artifact.

## Closure interpretation

There are two mathematically distinct possibilities.

### Case A: \(\rho\) lives in the moving theorem basis

If \(\rho_w = V^\dagger \rho_{\rm edge}V\), then a connection term appears in the covariant derivative:

\[
\frac{d\rho_w}{dL}
=
-i[H_w-A,\rho_w]+\cdots.
\]

But then the vacuum/matter Hamiltonian, initial density matrix, and final flavor probabilities must also be transformed consistently into and out of the same moving basis.

That is not what the current core does.

### Case B: \(\rho\) lives in fixed physical flavor basis

If \(\rho\) is represented in fixed flavor basis, then the internal theorem-bundle connection is a gauge artifact of the bridge basis selection.

In this representation, \(A_{\rm conn}\) must not be inserted as a physical Hamiltonian unless an explicit theorem-to-flavor representation map proves that this connection is a physical gauge field rather than pure frame motion.

The current code inserts \(A_{\rm conn}\) directly without that map.

## Current conclusion

The current disappearance connection term is not yet theorem-closed.

The focused evidence supports this interpretation:

\[
A_{\rm conn}
\]

is a pure internal bundle connection being treated as a physical flavor-space Hamiltonian term.

This is a representation-map failure, not a numerical connection implementation failure.

## Closure-facing implementation consequence

The clean implementation direction is not a suppressor:

- do not damp \(A_{\rm conn}\);
- do not window \(A_{\rm conn}\);
- do not tune \(A_{\rm conn}\);
- instead, represent the physical density matrix consistently.

Until a moving-basis density representation is explicitly implemented, the theorem-bundle connection should not be inserted into fixed-flavor propagation as a physical Hamiltonian.

Equivalently, for the current fixed-flavor core, the pure theorem-bundle connection must cancel from the physical Hamiltonian.

## Remaining proof obligations

1. Decide whether the final weak closure should use fixed flavor representation or moving theorem-bundle representation.

2. If fixed flavor is retained:
   - prove that the internal bundle connection cancels;
   - remove active insertion of \(A_{\rm conn}\) from the fixed-flavor Hamiltonian path;
   - keep connection only as an internal covariance diagnostic.

3. If moving theorem-bundle representation is chosen:
   - transform \(H_{\rm vac}\), \(H_{\rm matter}\), \(H_{\rm geo}\), \(\rho_0\), and final probabilities consistently;
   - keep the covariant derivative connection.

4. Do not use benchmark behavior to decide between these representations.

## Current label

Representation-map closure open.

Full physics closure: no.
