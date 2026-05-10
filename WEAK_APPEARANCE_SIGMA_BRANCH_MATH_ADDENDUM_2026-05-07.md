# Weak appearance sigma-branch theorem-object addendum - 2026-05-07

## Status

This addendum supersedes the appearance part of `WEAK_CONTINUATION_MATH_2026-04-01_BATCH17.md`.

It does not claim full physics closure. It records the current closure-facing appearance theorem candidate after the BATCH17 focused exact-history probes.

## Closed vs open

Core math closure: not yet closed.

Operational observable closure: not claimed.

Benchmark result: validation/falsification only; no benchmark target is used as a construction principle.

## Problem with the BATCH17 appearance triple

BATCH17 used

\[
T_{\rm conv}^{\rm raw}(E) = R_E(E)\,\Pi_{\rm conv}(E)\,R_E(E)
\]

as the primary appearance transport, and used the return selector as the appearance shadow companion,

\[
\Pi_{\rm sh}^{\rm app} = \Pi_{\rm ret}.
\]

Focused exact-history probes showed that this is not benchmark-preserving and not structurally stable in the appearance tail. The failure was not resolved by changing only the basis, connection, or selector ordering.

The reason is structural: \(R_E \Pi_{\rm conv} R_E\) still carries survival-pole amplification from the full edge resolvent. For appearance, the conversion signal is a cross-branch mediated object, not a survival-sector return object projected after inversion.

## Branch decomposition

Let the route-mode orientation split the edge sector into two intrinsic branch weights:

\[
w_+(i), \qquad w_-(i),
\]

with corresponding diagonal branch-support maps

\[
S_+ = \operatorname{diag}\sqrt{w_+}, \qquad
S_- = \operatorname{diag}\sqrt{w_-}.
\]

These are not fitted windows. They are derived from the route-mode branch support already present in the microscopic weak bridge.

## New appearance primary object

The cross-branch self-energy is defined by

\[
\Sigma_{\rm br}(E)
=
\operatorname{Herm}
\left(
S_+\,\Sigma_E(E)\,S_-
+
S_-\,\Sigma_E(E)\,S_+
\right).
\]

The proposed appearance primary transport is

\[
T_{\rm app}^{\rm raw}(E)
=
R_E(E)\,\Sigma_{\rm br}(E)\,R_E(E).
\]

The self-energy assisted secondary transport is

\[
T_{{\rm app},B}^{\rm raw}(E)
=
R_E(E)\,\Sigma_{\rm br}(E)\,\Sigma_E(E)\,R_E(E).
\]

These replace the BATCH17 appearance pair

\[
R_E\Pi_{\rm conv}R_E,
\qquad
R_E\Pi_{\rm conv}\Sigma_E R_E.
\]

## Carrier congruence

The current candidate still uses the BATCH17 structural envelope map, but with \(\Sigma_{\rm br}\) as the selector-like footprint input:

\[
A_{\rm app}
=
A_{\rm env}(R_E,\Sigma_{\rm br}).
\]

The dressed transports are

\[
T_{\rm app}
=
A_{\rm app}T_{\rm app}^{\rm raw}A_{\rm app},
\qquad
T_{{\rm app},B}
=
A_{\rm app}T_{{\rm app},B}^{\rm raw}A_{\rm app}.
\]

The primary PSD object is

\[
C_{\rm app}
=
T_{\rm app}^{\dagger}T_{\rm app}.
\]

The secondary PSD object is

\[
H_2^{\rm app}
=
T_{{\rm app},B}^{\dagger}T_{{\rm app},B}.
\]

## New appearance shadow companion

BATCH17 used the return-channel shadow

\[
H_3^{\rm app}
=
(R_E\Pi_{\rm ret}R_E)^\dagger(R_E\Pi_{\rm ret}R_E),
\]

which is survival-dominated. The current candidate rejects that shadow for appearance.

The new shadow companion is the trace-normalized PSD footprint of the same branch self-energy that defines the primary transport:

\[
H_3^{\rm app}
=
\rho_{\Sigma_{\rm br}}
=
\frac{\operatorname{PSD}(\Sigma_{\rm br}^{\dagger}\Sigma_{\rm br})}
{\operatorname{tr}\operatorname{PSD}(\Sigma_{\rm br}^{\dagger}\Sigma_{\rm br})}.
\]

This keeps the degeneracy resolver in the same cross-branch appearance sector as the primary object.

## Lexicographic triple

The appearance basis is selected by the triple

\[
\left(
C_{\rm app},
H_2^{\rm app},
H_3^{\rm app}
\right).
\]

The rule is:

1. diagonalize \(C_{\rm app}\);
2. inside near-degenerate clusters of \(C_{\rm app}\), diagonalize \(H_2^{\rm app}\);
3. inside remaining near-degenerate clusters, diagonalize \(H_3^{\rm app}\).

The bundle connection uses the same lexicographic derivative structure.

## Why this serves closure

The construction is not a scalar suppressor, energy window, handoff, anchor, rescaling, or benchmark-shaped fit.

It changes the theorem object:

- from post-inversion conversion projection;
- to self-energy mediated cross-branch conversion transport.

The replacement addresses the identified failure layer: survival-pole contamination in the appearance object.

## Focused validation result

Using the patched BATCH17 eval source:

`batch17_eval_20260401/weak_clean_exact_bridge_v1.py`

the focused exact-history source probe produced:

| energy GeV | ratio |
|---:|---:|
| 2.25 | 0.9660737188 |
| 4.75 | 0.9343114003 |
| 5.00 | 0.9189376392 |
| 12.928571 | 0.9561598100 |
| 14.357143 | 1.0173791342 |
| 18.357143 | 0.6920994994 |

This is validation evidence only. It is not a proof of closure.

## Remaining proof obligations

1. Prove that \(\Sigma_{\rm br}\) is the unique or canonical appearance cross-branch mediator induced by the weak Schur complement.

2. Prove that \(\rho_{\Sigma_{\rm br}}\) is the correct shadow companion for resolving residual appearance degeneracy.

3. Prove gauge covariance of the triple and its bundle connection under edge-basis changes that preserve the branch-support decomposition.

4. Prove that the carrier congruence \(A_{\rm app}\) remains intrinsic when its footprint input is \(\Sigma_{\rm br}\), rather than a selector projector.

5. Re-check disappearance in the same eval source after the raw-theorem triple connection correction.

6. Only after those object-level checks, run full exact-history channel validation as falsification.

## Current label

Focused theorem-level appearance transport/triple repair candidate.

Full physics closure: no.

Benchmark relevance: validation/falsification only.
