# Weak continuation math — 2026-04-01 batch17

## Shadow-mode theorem-object re-derivation

This batch rewrites both appearance and disappearance theorem-objects so that the intrinsic basis and the intrinsic connection are not fixed only by a primary object and a single secondary operator, but by a **lexicographic shadow bundle**.

---

## 1. Appearance shadow-mode theorem-object

Let
\[
\Pi_{\mathrm{conv}}
\]
be the intrinsic conversion selector and let the appearance shadow selector be taken as the intrinsic same-branch return selector
\[
\Pi_{\mathrm{sh}}^{\mathrm{app}} := \Pi_{\mathrm{ret}}.
\]

The appearance raw operators are
\[
T_{\mathrm{conv}}^{\mathrm{raw}} = R_E\Pi_{\mathrm{conv}}R_E,
\qquad
T_{\mathrm{conv},B}^{\mathrm{raw}} = R_E\Pi_{\mathrm{conv}}\Sigma_E R_E,
\qquad
T_{\mathrm{sh}}^{\mathrm{raw}} = R_E\Pi_{\mathrm{sh}}^{\mathrm{app}}R_E.
\]

Using the appearance carrier congruence operator \(A_{\mathrm{app}}\), define
\[
T_{\mathrm{conv}} = A_{\mathrm{app}}T_{\mathrm{conv}}^{\mathrm{raw}}A_{\mathrm{app}},
\qquad
T_{\mathrm{conv},B} = A_{\mathrm{app}}T_{\mathrm{conv},B}^{\mathrm{raw}}A_{\mathrm{app}},
\qquad
T_{\mathrm{sh}} = A_{\mathrm{app}}T_{\mathrm{sh}}^{\mathrm{raw}}A_{\mathrm{app}}.
\]

Then the primary, secondary, and shadow PSD objects are
\[
C_{\mathrm{app}} = T_{\mathrm{conv}}^{\dagger}T_{\mathrm{conv}},
\qquad
H_2^{\mathrm{app}} = T_{\mathrm{conv},B}^{\dagger}T_{\mathrm{conv},B},
\qquad
H_3^{\mathrm{app}} = C_{\mathrm{sh}}^{\mathrm{app}} := T_{\mathrm{sh}}^{\dagger}T_{\mathrm{sh}}.
\]

### Lexicographic intrinsic basis
The appearance basis is now fixed in three stages:
1. diagonalize \(C_{\mathrm{app}}\),
2. inside each near-degenerate cluster of \(C_{\mathrm{app}}\), diagonalize \(H_2^{\mathrm{app}}\),
3. inside any remaining near-degenerate cluster of \(H_2^{\mathrm{app}}\), diagonalize \(H_3^{\mathrm{app}}\).

So the appearance basis is no longer determined only by the pair \((C_{\mathrm{app}},H_2^{\mathrm{app}})\), but by the shadow-triple
\[
(C_{\mathrm{app}}, H_2^{\mathrm{app}}, H_3^{\mathrm{app}}).
\]

### Lexicographic intrinsic connection
The appearance connection is built similarly from the derivative bundle.
If indices \(i,j\) lie in different \(C_{\mathrm{app}}\)-clusters, then
\[
K_{ij}^{(1)} = rac{\langle v_i, dC_{\mathrm{app}} v_jangle}{\lambda_j - \lambda_i}.
\]
If they lie in the same \(C_{\mathrm{app}}\)-cluster but different \(H_2^{\mathrm{app}}\)-clusters, then
\[
K_{ij}^{(2)} = rac{(dH_2^{\mathrm{app}})_{ij}}{\mu_j - \mu_i}.
\]
If they remain in the same \(H_2^{\mathrm{app}}\)-cluster, then the shadow object is used:
\[
K_{ij}^{(3)} = rac{(dH_3^{\mathrm{app}})_{ij}}{
u_j - 
u_i}.
\]
The anti-Hermitian part of the assembled \(K\) is then converted into the Hermitian traceless weak connection and dressed by the carrier congruence.

---

## 2. Disappearance shadow-mode theorem-object

Let the intrinsic disappearance selector be \(\Pi_{\mathrm{ret}}\) and define the disappearance shadow selector by the intrinsic conversion selector
\[
\Pi_{\mathrm{sh}}^{\mathrm{dis}} := \Pi_{\mathrm{conv}}.
\]

The raw transport operators are
\[
T_{\mathrm{ret}}^{\mathrm{raw}} = R_E\Pi_{\mathrm{ret}}R_E,
\qquad
T_{\mathrm{ret},B}^{\mathrm{raw}} = R_E\Pi_{\mathrm{ret}}\Sigma_E R_E,
\qquad
T_{\mathrm{sh}}^{\mathrm{raw}} = R_E\Pi_{\mathrm{sh}}^{\mathrm{dis}}R_E.
\]

Using the disappearance carrier congruence operator \(A_{\mathrm{dis}}\), define
\[
T_{\mathrm{ret}} = A_{\mathrm{dis}}T_{\mathrm{ret}}^{\mathrm{raw}}A_{\mathrm{dis}},
\qquad
T_{\mathrm{ret},B} = A_{\mathrm{dis}}T_{\mathrm{ret},B}^{\mathrm{raw}}A_{\mathrm{dis}},
\qquad
T_{\mathrm{sh}} = A_{\mathrm{dis}}T_{\mathrm{sh}}^{\mathrm{raw}}A_{\mathrm{dis}}.
\]

Then define
\[
C_{\mathrm{dis}} = T_{\mathrm{ret}}^{\dagger}T_{\mathrm{ret}},
\qquad
H_2^{\mathrm{dis}} = T_{\mathrm{ret},B}^{\dagger}T_{\mathrm{ret},B},
\qquad
H_3^{\mathrm{dis}} = C_{\mathrm{sh}}^{\mathrm{dis}} := T_{\mathrm{sh}}^{\dagger}T_{\mathrm{sh}}.
\]

The intrinsic basis and connection are then fixed by the same three-level lexicographic scheme:
\[
(C_{\mathrm{dis}}, H_2^{\mathrm{dis}}, H_3^{\mathrm{dis}}).
\]

---

## 3. Why this is a genuine shadow-mode rewrite

The new batch does not add a scalar shadow penalty or a heuristic gate. Instead it adds a **shadow companion operator** that participates directly in:
- near-degenerate basis fixing,
- near-degenerate bundle connection construction,
- both appearance and disappearance active paths.

So the rewrite is operator-valued and intrinsic, not a new scalar patch.

---

## 4. Honest limit

This math file records a code/math re-derivation only.
It does **not** show that the new shadow-mode theorem-object preserves the weak benchmark. That still requires runtime+benchmark validation.
