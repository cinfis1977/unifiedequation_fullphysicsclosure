# Weak disappearance connection math audit - 2026-05-07

## Status

This note records the current disappearance open circle after the BATCH17 eval source was corrected and after the appearance sigma-branch theorem candidate was introduced.

Full physics closure: no.

Benchmark relevance: validation/falsification only.

## Current source facts

The exact-history core constructs the Hamiltonian as

\[
H_{\rm total}
=
k(E)(H_{\rm vac}+H_{\rm matter})
+
H_{\rm geo}
-
A_{\rm conn}.
\]

In the exact-history core this is implemented in

`H_total = ... + h_geo_from_substrate(...) - A_conn`.

For an exact bridge, \(A_{\rm conn}\) is supplied by

\[
A_{\rm conn}(E,L,x,\dot x)
=
{\tt exact\_bridge.connection}(E,L,x,\dot x).
\]

## Focused layer isolation

For the corrected BATCH17 eval source, disappearance focused probes showed:

| energy GeV | full ratio | no-connection ratio | no-\(H_{\rm geo}\) ratio |
|---:|---:|---:|---:|
| 1.35 | 0.755786 | 0.999806 | 0.755830 |
| 1.95 | 0.375168 | 0.999527 | 0.375720 |
| 2.125 | 0.895891 | 0.999397 | 0.895167 |
| 2.75 | 0.800487 | 0.998561 | 0.800427 |

Therefore:

- the active failure is not \(H_{\rm geo}\);
- the active failure is not memory;
- the active failure is the connection term as inserted into physical flavor evolution.

## Raw-frame candidate result

A theorem-only candidate was tested:

1. construct the raw return theorem basis \(V(E,x)\) from the raw disappearance triple;
2. compute a central finite-difference frame derivative along \(\dot x\);
3. align phases to the reference basis;
4. define

\[
A_{\rm raw}(E,x,\dot x)
=
\operatorname{Herm}
\left[
iV^\dagger \frac{dV}{dL}
-
\frac{\operatorname{tr}(iV^\dagger dV/dL)}{3}I
\right].
\]

This candidate produced numerically the same propagation as the current connection:

| energy GeV | current full | raw-frame candidate |
|---:|---:|---:|
| 1.35 | 0.7557863484 | 0.7557863479 |
| 1.95 | 0.3751683762 | 0.3751683744 |
| 2.125 | 0.8958910088 | 0.8958910095 |
| 2.75 | 0.8004866960 | 0.8004866939 |

Conclusion: the derivative quotient implementation is not the first problem. It reproduces the same Berry/frame connection.

## Actual open circle

The open circle is semantic and structural:

Does the internal theorem-bundle connection \(A_{\rm conn}=iV^\dagger dV/dL\) represent a physical flavor-space Hamiltonian term, or is it a pure gauge connection that should cancel unless the density matrix is also represented in the moving theorem basis?

BATCH17 currently inserts \(A_{\rm conn}\) directly into the flavor-space Hamiltonian. The layer isolation shows this insertion dominates the disappearance deviation.

## Closure requirement

A theorem-level closure must prove one of the following:

1. \(A_{\rm conn}\) is physical:
   - then its coupling to flavor-space density evolution must be derived from the same theorem object;
   - the sign and representation map must be fixed;
   - the state representation must be shown to live in the same moving basis.

2. \(A_{\rm conn}\) is gauge:
   - then the physical evolution must be written in a covariant form where the pure basis connection cancels;
   - only gauge-invariant curvature or holonomy tied to the weak observable object may remain.

The diagnostic `no_connection` result is not a solution. It is evidence that the current physical insertion of the connection is the failing layer.

## Current label

Disappearance theorem connection semantics open.

Full physics closure: no.

Next closure-only target:

- derive the representation map between the theorem bundle basis and the physical flavor density matrix;
- decide whether the connection enters as a physical Hamiltonian term, a gauge-covariant derivative term, or cancels from physical probabilities.
