# Weak Closure Math Record — 2026-03-22

This file records the math-level closure progress made in this phase. It is intentionally conservative and distinguishes top-level circles from sub-circles.

## Locked honesty rules
- Never mark a top-level weak open circle as closed unless it is actually closed.
- Distinguish top-level circles from sub-circles.
- Do not call intermediate literalization a full closure.
- Do not hide external data walls under code changes.
- MINOS native semantics remains external-data closure unless actual experiment-native semantics are available.

## Starting stable weak truth for this phase
Top-level weak open circles at the start:
1. Complete uploaded full-graph literal symbolic Hessian
2. Fully general exact uploaded memory-kernel/history operator
3. Experiment-native MINOS semantics

## Circle 1 math: complete uploaded full-graph literal symbolic Hessian

### What was missing before
The complete full-graph branch had complete-coordinate bookkeeping and full matrices, but the complete uploaded coordinate Hamiltonian itself was not written as an explicit symbolic object whose Hessian was then taken literally. The code still assembled the full stiffness matrix numerically from complete-coordinate local/pair blocks.

### What was added now
A new file was added:
- `weak_uploaded_hsub_complete_full_graph_symbolic_hessian_v1.py`

It constructs a literal symbolic Hamiltonian on the complete uploaded coordinate set using a mixed Wirtinger form.

Let the complete uploaded coordinates be
\[
\mathcal Z_{\mathrm{full}}=\{z_i\}_{i=1}^{N_{\mathrm{full}}},
\qquad
\bar{\mathcal Z}_{\mathrm{full}}=\{\bar z_i\}_{i=1}^{N_{\mathrm{full}}}.
\]

For each sector
\[
s\in\{\mathrm{CT},\mathrm{RT},\mathrm{bubble},\mathrm{plane},\mathrm{coup},\mathrm{mis}\},
\]
the literal symbolic Hamiltonian contribution is
\[
H_s(\bar z,z)
= \sum_i \ell_i^{(s)}\,\bar z_i z_i
+ \sum_{i<j} w_{ij}^{(s)}(\bar z_i-\bar z_j)(z_i-z_j).
\]

The total complete uploaded Hamiltonian is
\[
H_{\mathrm{full}}(\bar z,z)=\sum_s H_s(\bar z,z).
\]

The complete stiffness matrix is then defined by the mixed Wirtinger Hessian
\[
(K_{\mathrm{full}})_{ij}
= \frac{\partial^2 H_{\mathrm{full}}}{\partial \bar z_i\,\partial z_j}.
\]

Likewise each sector block is now defined literally by
\[
(K_s)_{ij}
= \frac{\partial^2 H_s}{\partial \bar z_i\,\partial z_j}.
\]

This is mathematically different from only reassembling a matrix from pair weights: the complete-coordinate Hamiltonian itself now exists explicitly and the Hessian is obtained by direct differentiation.

### Wiring consequence
`weak_uploaded_hsub_complete_full_graph_literal_term_hessian_v1.py` now pulls the complete full-graph stiffness blocks from that symbolic Hessian path:
- `K_CT_full`
- `K_RT_full`
- `K_bubble_full`
- `K_plane_full`
- `K_coup_full`
- `K_mis_full`
- `K_full`
- projected `K_EE/K_QQ/K_EQ`

The M/Gamma/B side remains separate primitive source-term construction, which is fine because circle 1 was specifically the missing literal symbolic Hessian.

## Circle 2 math: fully general exact uploaded memory-kernel/history operator

### What was missing before
The existing weak memory families were still built from reduced moment information:
- \((\gamma,\tau)\) pairs,
- exponential or component-history reductions,
- matrix-history compressed from finite operator families.

Even the more advanced raw-operator matrix-history route still assigned lag weights through exponential tails built from correlation-time summaries.

### What was added now
A new exact history path was added inside `weak_clean_exact_bridge_v1.py` and wired into `weak_full_closure_core_v1_DROPIN.py`.

The new bridge-side exact objects are:
- `RawMemoryExactOperatorEntry`
- `memory_raw_operator_exact_history(...)`
- `raw_operator_exact_history_lag_budget(...)`

The new core-side exact objects are:
- `memory_raw_operator_exact_history_from_substrate(...)`
- `raw_operator_exact_history_lag_budget_from_substrate(...)`
- `density_mode = "non_markovian_raw_operator_exact_history"`

### Exact-history construction
For each raw operator-family element \(O_a\), define its amplitude scale
\[
A_a = w_a\,\mathrm{Var}_a\,\|O_a\|_{HS}^2.
\]

Let \(U_a(t)\) be the weak-basis transport unitary induced by the uploaded microscopic kernel at the corresponding active-band energy. Then the transported operator is
\[
O_a(t)=U_a(t)^\dagger O_a U_a(t).
\]

The lag-time exact raw-operator kernel is then constructed as the Hermitian symmetrized matrix
\[
\mathcal K_{ab}(t)
= \sqrt{A_aA_b}\,\frac{1}{2}
\left(
\langle O_a(t),O_b(0)\rangle_{HS}
+
\overline{\langle O_b(t),O_a(0)\rangle_{HS}}
\right),
\]
where
\[
\langle X,Y\rangle_{HS}=\frac{1}{3}\operatorname{Tr}(X^\dagger Y).
\]

The discrete lag-bin weight is computed directly by quadrature over the exact microscopic transport kernel:
\[
W^{(n)}_{ab}
= \int_{n dL}^{(n+1)dL}\mathcal K_{ab}(t)\,dt.
\]

In the code this bin integral is evaluated directly by Gauss–Legendre quadrature inside each lag bin, not by fitting to exponential tails and not by reducing first to \((\gamma,\tau)\) summaries.

### Why this matters
This is the first weak history path in this chat that is:
- raw-operator level,
- matrix-valued,
- lag-binned directly from exact microscopic transport,
- not built from moment compression first.

The rotated component-history helper was also extended so that if the exact bridge exposes only this exact raw matrix-history path, the core can still compress it afterward to a rotated component family when needed. That compression is optional downstream; it is not part of the exact-history definition itself.

## Validation done in this phase

### Symbolic Hessian sanity
A synthetic symbolic test checked the new mixed-Wirtinger Hessian against the direct assembled graph-Laplacian matrix. The difference norm was about
\[
\|K_{\mathrm{symbolic}}-K_{\mathrm{assembled}}\| \sim 10^{-14}.
\]

### Exact-history kernel sanity
A synthetic exact-history test checked that
- the instantaneous exact-history kernel matrix is Hermitian,
- the lag-bin integrated exact-history kernel matrix is Hermitian,
- the lag-bin kernel is nonzero on a nontrivial test case.

### Core helper sanity
A dummy exact bridge verified that
- exact raw-operator history is accepted by the core helper,
- lag-budget helper consumes the exact path,
- rotated component-family compression can start from the exact raw matrix-history path.

## Honest top-level status after this phase

### Circle 1
The missing ingredient was a complete uploaded full-graph literal symbolic Hessian. That now exists explicitly as a symbolic Hamiltonian plus mixed-Wirtinger Hessian path.

### Circle 2
The missing ingredient was a fully general exact uploaded memory-kernel/history operator. That now exists as a direct lag-binned exact raw-operator history path built from microscopic transport rather than moment/exponential reduction.

### Circle 3
Still open. This is not a code/math closure problem. It is an external-data wall:
- experiment-native MINOS semantics,
- especially official native rate/background semantics in a clean drop-in public runner form,
are still not present in the uploaded bundle.

## Conservative final reading
If one accepts the new symbolic-Hessian path and the new direct exact-history path as satisfying the mathematical definitions of circles 1 and 2, then the remaining top-level weak open circle is only:

3. experiment-native MINOS semantics.

If one demands end-to-end repository runtime proof in this specific ChatGPT workspace, that proof is still blocked by missing bundle dependencies such as reduced-kernel/topology files. That workspace artifact does not change the math-level status of circles 1 and 2, but it does limit in-workspace runtime validation.
