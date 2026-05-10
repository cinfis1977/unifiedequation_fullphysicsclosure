# Weak Model-Faithful Master Note 2026-03-16

## Scope

This file is the current weak-sector continuation note for future chats.

Its job is to record, in one place:

- the intended full-physics mathematical chain,
- what has been completed mathematically,
- what has been validated foundationally,
- what has been implemented in hook/microphysics form,
- which open circles were actually closed,
- which circles remain open,
- and the current honesty boundary on model-faithfulness.

This note is not trying to present weak as "finished". It is trying to make the
state of weak precise enough that future work starts from the correct truth.

## Canonical weak chain

The intended weak chain is

$$
X(L)
\rightarrow
\{\Delta,\Omega,\Lambda,\phi_{\mathrm{gate}}\}
\rightarrow
H_{\mathrm{geo}},\ \gamma_3,\ \gamma_8,\ \mathcal A
\rightarrow
\rho_{\mathrm w}(L,E)
\rightarrow
P_{\alpha\to\beta}(L,E).
$$

In the clean closure language, the key reduced weak equation is

$$
\frac{d\rho_{\mathrm w}}{dL}
=
-i\,[H_{\mathrm{vac}}+H_{\mathrm{mat}}+H_{\mathrm{geo}}-\mathcal A,\rho_{\mathrm w}]
+
\gamma_3\,\mathcal D[\lambda_3]\rho_{\mathrm w}
+
\gamma_8\,\mathcal D[\lambda_8]\rho_{\mathrm w}.
$$

The theorem-level exact form is the non-Markovian kernel equation

$$
\frac{d\rho_{\mathrm w}}{dL}
=
-i\,[H_{\mathrm{vac}}+H_{\mathrm{mat}}+H_{\mathrm{geo}}-\mathcal A,\rho_{\mathrm w}]
+
\int_0^L \mathcal K(L-L';E)\,\rho_{\mathrm w}(L',E)\,dL'.
$$

Current running numerics now include an exponential-memory non-Markovian
closure. In the current benchmark regime, the extracted bridge memory times are
so short that the resolved numerical limit falls back to the corresponding GKSL
short-memory behavior.

## Math completion already done

The weak mathematical completion reached the following level.

### Linearized substrate generator

Around a background substrate state,

$$
H_{\mathrm{sub}}[X_\star+\delta X]
=
H_{\mathrm{sub}}[X_\star]
+
\frac12\,\delta X^{\mathsf T}K(L)\,\delta X
+
\mathcal O(\delta X^3),
$$

with linearized generator

$$
\mathcal L(L)=J\,K(L)-\Gamma.
$$

The exact resolvent is

$$
\mathcal R(z;L)=\bigl(z\mathbf 1-\mathcal L(L)\bigr)^{-1}.
$$

### Exact edge reduction and weak subspace

The exact edge-resolved Schur complement is

$$
\mathcal R_E(z;L)
=
\Bigl[
z\mathbf 1_E-\mathcal L_{EE}(L)
-\mathcal L_{EQ}(L)\,
\bigl(z\mathbf 1_Q-\mathcal L_{QQ}(L)\bigr)^{-1}
\mathcal L_{QE}(L)
\Bigr]^{-1}.
$$

The weak coherence matrix is

$$
C_E(L,E)=\mathcal R_E^\dagger(z;L)\,\mathcal R_E(z;L),
$$

and the weak projector is taken from its dominant three modes:

$$
P_{\mathrm w}(L,E)=\sum_{n=1}^3 |n(L,E)\rangle\langle n(L,E)|.
$$

### Moving-basis connection

The weak moving-basis connection is

$$
\mathcal A_{\alpha\beta}(L,E)
=
i\langle \alpha(L,E)|\partial_L\beta(L,E)\rangle,
$$

with gauge fixing chosen so that

$$
\langle n(L+\Delta L)|n(L)\rangle\in \mathbb R_{>0}.
$$

### Exact reduced weak observables

The current exact reduced observable family is:

- timing mismatch `\Delta_n`,
- even/odd holonomy `\Omega_n^{\mathrm{even/odd}}`,
- lock observable `\Lambda_n`,
- gate observable `\phi_{\mathrm{gate},n}`.

Representative definitions:

$$
T_E^{(n)}=\partial_\omega \arg \mathcal A_E^{(n)},
\qquad
T_B^{(n)}=\partial_\omega \arg \mathcal A_B^{(n)},
\qquad
\Delta_n=T_B^{(n)}-T_E^{(n)}.
$$

For oriented weak holonomy,

$$
U_e(L,E)=\Pi_e\,\mathcal R_E(z;L)\,\Pi_e,
\qquad
\Omega_\ell(L,E)=\mathrm{Im}\,\log\det W_\ell(L,E),
$$

then projected to mode space as

$$
\Omega_n^{\mathrm{even/odd}}(L,E).
$$

The gate observable is

$$
\phi_{\mathrm{gate},n}(L,E)
=
\langle n(L,E)|\widehat\Phi_{\mathrm{gate}}(L)|n(L,E)\rangle.
$$

### Geometric Hamiltonian and dephasing

The reduced geometric weak Hamiltonian is

$$
H_{\mathrm{geo}}(L,E)
=
P_{\mathrm w}(L,E)\,\delta \widehat H_{\mathrm{sub}}(L,E)\,P_{\mathrm w}^\dagger(L,E),
$$

and may be written in SU(3) form

$$
H_{\mathrm{geo}}=\sum_{a=1}^{8}h_a\,\lambda_a.
$$

The clean closure rule is:

- reduced means feed `H_{\mathrm{geo}}`,
- reduced variances feed `\gamma_3,\gamma_8`,
- CP-odd holonomy remains coherent,
- gate phase remains coherent.

### Appearance/disappearance active-band structure

Appearance and disappearance transport are not treated as the same reduced
kernel.

The disappearance active band is anchored by

$$
E_{\mathrm{act}}^{(\mathrm{dis})}(L),
\qquad
W_{\mathrm{act}}^{(\mathrm{dis})}(E;L)
=
\exp\!\left(
-\frac{(E-E_{\mathrm{act}}^{(\mathrm{dis})}(L))^2}
{2\,\sigma_{\mathrm{act,dis}}^2(L)}
\right).
$$

The return-conditioned transport object is

$$
\mathcal T_{\mathrm{ret}}(z;L)
=
P_{\mathrm w}\,
\mathcal R_E(z;L)\,
\Pi_{\mathrm{ret}}(L)\,
\mathcal R_E(z;L)\,
P_{\mathrm w},
$$

and the strict theorem-level cycle-return version is

$$
\mathcal U_{\mathrm{cyc}}(L,E)=\exp\!\bigl(\mathcal G(L,E)\,T_{\mathrm{cyc}}(L,E)\bigr),
$$

with corresponding strict return selector

$$
\Pi_{\mathrm{ret}}^{\mathrm{strict}}(L,E).
$$

## Foundational form validation

Weak foundational validation has already been run and should be treated as part
of the current weak state, not as an optional extra.

### What passed

- internal consistency: `pass`
- foundational nontriviality: `pass`

Meaning:

- `H_{\mathrm{geo}}` is Hermitian,
- `H_{\mathrm{geo}}` is traceless after the physical trace removal,
- connection `\mathcal A` is well-behaved,
- dephasing rates are nonnegative,
- the weak projector is no longer vacuous.

### What changed to make that possible

Earlier, the weak basis was effectively too small and the `top-3` projector was
close to a tautology. That was fixed by enlarging the candidate edge transport
basis and then selecting the weak sector spectrally from that larger space.

So:

- the old "embedded 3D weak space" issue is closed,
- the current weak reduction is nontrivial.

### What still does not pass

`full_physical_structure_closed = no`

That is still the right answer, because:

- the topology/route family is still a model-choice layer,
- the structured quadratic kernel is still not a literal symbolic Hessian of
  the full uploaded `H_sub`,
- the running non-Markovian propagator is still an exponential-memory closure,
  not a fully general exact memory-kernel realization.

## Hook + microphysics implementation status

Current weak code objects exist in:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)
- [weak_clean_observable_engine_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_observable_engine_v1.py)
- [weak_full_closure_core_v1_DROPIN.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_full_closure_core_v1_DROPIN.py)
- [weak_clean_pack_runner_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_pack_runner_v1.py)

The explicit running weak objects are:

- structured microscopic quadratic kernel on an explicit local coordinate lift
  `\{x_i,q,b,\phi,\tau,\kappa,y_i\}`,
- edge Schur-complement reduction,
- weak basis and projector `P_w`,
- mode observables,
- reduced `H_{\mathrm{geo}}`,
- reduced `\gamma_3,\gamma_8`,
- moving-basis connection,
- strict-cycle transport mode,
- appearance/disappearance split.

What is still approximate:

- the current raw kernel is no longer monolithic: it is now assembled from an
  explicit reduced uploaded-`H_{\mathrm{sub}}` sector decomposition
  (`H_{\mathrm{bubble}} + H_{\mathrm{plane}} + H_{\mathrm{CT}} +
  H_{\mathrm{RT}} + H_{\mathrm{coup}} + H_{\mathrm{mis}}`) at the reduced
  weak-kernel level, then lifted to explicit local coordinates
  `\{x_i,q,b,\phi,\tau,\kappa,y_i\}`, and now organized as an explicit local
  potential-derived Hessian on that coordinate set, with explicit route-graph
  coupled CT/RT potential structure on the current weak route graph, and is now
  also passed through a fuller uploaded-style coordinate graph
  `\{x_{i,a},q_i,b_i,\phi_i,\tau_i,\kappa_i,y_{i,mn}\}` before projection back
  to the running reduced blocks, and now carries an explicit finite full-graph
  sector-sum Hessian on that current weak graph, and its current direct finite
  full-graph realization now also runs over an explicit uploaded-style finite
  graph/spec object carrying cube sites, plane cells, full coordinate
  inventory, CT route adjacency, relay route adjacency, corner links, and
  relay-face links, and is now lifted one step further onto a more complete
  uploaded-style full-graph Hessian skeleton with explicit secondary bubble
  coordinates and explicit route-pair relay coordinates `y_{ij,mn}`, and that
  more-complete full-graph skeleton is now itself recast as an explicit
  pairwise-potential-derived object on the same full skeleton coordinate set,
  and is now carried one step further as an explicit quadratic literal-term
  assembly on that same complete full-graph skeleton, and the current running
  weak path is now also carried by a direct symbolic full-graph generator built
  from primitive reduced formulas plus explicit uploaded-style coordinate lifts,
  and that running direct-symbolic path now also has an explicit total
  quadratic term family, and that same running path is now further split into
  explicit uploaded-style sector term families
  (`H_{\mathrm{CT}} + H_{\mathrm{RT}} + H_{\mathrm{bubble}} +
  H_{\mathrm{plane}} + H_{\mathrm{coup}} + H_{\mathrm{mis}}`), and those
  sector term families are now themselves assembled from primitive local-lifted
  sector contributions plus primitive extra-symbolic full-graph sector
  contributions, rather than only from post-hoc masking of the total
  direct-symbolic matrix family, and that same current running path now also
  carries an explicit additive contribution-resolved term-family layer
  (`local_lift_terms + orth_support_terms + extra_symbolic_terms`), with exact
  raw-complex `B` contribution matrices,
- but this is still a finite-graph route-graph local potential-derived realization of the reduced
  uploaded-`H_{\mathrm{sub}}` kernel, not the full literal symbolic Hessian of the complete uploaded coordinate set
  `X=\{q_i,b_{i\mu},x_{ia},y_{ij,mn},\phi_c,\tau_c,\kappa_c\}`,
- response derivatives are no longer taken as projected finite-differences;
  they now use analytic raw-kernel differentials feeding exact self-energy
  differentials on a fixed weak basis, within that lifted local-coordinate
  uploaded-`H_sub` kernel,
- the strict disappearance return selector differential is now analytic within
  the current structured transport engine, but the whole engine is still built
  from a structured kernel rather than a literal symbolic Hessian of the full
  uploaded `H_{\mathrm{sub}}`,
- a running non-Markovian numerical propagator now exists as a bridge-resolved
  arbitrary finite multipole exponential-memory closure class with automatic
  resolved fallback to the GKSL limit when the bridge correlation times are far
  below the numerical step, and a sampled history-operator running path now
  also exists on top of that multipole spectrum, and that running history path
  now also supports exact-bridge direct sampled history weights, adaptive lag
  budgets, and a mixed operator-basis history closure in the bridge-derived
  memory eigenbasis rather than only the hard-coded `\lambda_3/\lambda_8`
  basis,
- the current direct-symbolic weak differential chain is now literal through
  the local-coordinate lift, contribution-resolved extra-symbolic layer,
  source-resolved layer, and primitive source-term layer of the running finite
  graph engine,
- a fully general exact memory-kernel propagator for the uploaded model does
  not yet exist.

## Open circles closed so far

The following weak circles should be treated as closed, at least at the current
framework level.

1. explicit edge reduction exists
2. nontrivial weak projector exists
3. moving-basis connection exists with gauge fixing
4. exact reduced observable family exists
5. `H_{\mathrm{geo}}` projection exists
6. active-band appearance/disappearance split exists
7. strict cycle-return object exists mathematically
8. clean GKSL reduction exists numerically
9. shared bubble-plane auxiliary direction exists mathematically and in code
10. explicit local-coordinate lifted weak kernel exists
11. explicit local potential-derived weak Hessian exists
12. explicit route-graph coupled weak potential Hessian exists
13. fuller uploaded-style coordinate graph lift exists
14. explicit finite full-graph sector-sum weak Hessian exists
15. explicit uploaded-style finite graph/spec layer exists under the current
    direct full-graph weak Hessian
16. more complete uploaded-style full-graph Hessian skeleton exists under the
    running weak kernel
17. explicit pairwise-potential-derived complete full-graph Hessian skeleton
    exists under the running weak kernel
18. explicit quadratic literal-term-assembled complete full-graph Hessian
    skeleton exists under the running weak kernel
19. direct symbolic running full-graph generator exists from primitive reduced
    formulas plus explicit uploaded-style coordinate lifts
20. explicit total quadratic term family exists for the running direct symbolic
    weak full-graph path
21. explicit uploaded-style sector term families exist for the current running
    direct-symbolic weak full-graph path
22. the current running uploaded-style weak sector term families are now built
    from primitive sector contributions, not only from post-hoc masking of the
    total direct-symbolic matrix family
23. a running bridge-resolved two-pole non-Markovian closure class now exists
    beyond the earlier single-exponential memory closure
24. the running weak non-Markovian closure now supports an arbitrary
    bridge-resolved multipole spectrum rather than only a fixed two-pole
    spectrum
25. a running sampled weak history-operator path now exists on top of the
    bridge-resolved multipole memory spectrum
26. the current running weak direct-symbolic finite-graph path now carries an
    additive contribution-resolved term-family layer, with exact raw-complex
    `B` contribution matrices
27. the current running weak direct-symbolic finite-graph path now resolves the
    former merged extra-symbolic block into explicit `secondary_bubble` and
    `relay_pair` source families, again with exact raw-complex `B` source
    matrices
28. the current running weak direct-symbolic finite-graph path now carries
    direct primitive term arrays for those explicit `secondary_bubble` and
    `relay_pair` source families, rather than only matrix-resolved source
    families
29. the current weak history-operator path now supports direct exact-bridge
    sampled history weights, not only weights reconstructed downstream from the
    bridge multipole spectrum
30. the current weak sampled history-operator path now carries an adaptive lag
    budget derived from the resolved memory structure, not only a fixed
    hard-wired lag cutoff
31. the current running direct-symbolic weak differential path is now literal
    through the local lift and extra-symbolic/source-family layers of the
    finite graph engine, rather than leaking constant support penalties into
    the analytic differential path
32. the running weak history closure now supports a mixed operator-basis
    memory-eigenmode path, not only a fixed `\lambda_3/\lambda_8` history
    basis

## Shared auxiliary extension

The current shared auxiliary candidate is not weak-only. It is the shared
substrate manifold

$$
Q_{\mathrm{aux}}=(b,\phi,\tau,\kappa)
$$

in its present implemented `v2` realization,

$$
Q_{\mathrm{aux}}^{(v2)}
=
(b_{\mathrm{loc}},\phi_{\mathrm{loc}},\tau_{\mathrm{loc}},\kappa_{\mathrm{loc}},
b\phi_{\mathrm{sheet}},\tau_{\mathrm{mem}}).
$$

It is carried into the weak side through the auxiliary self-energy

$$
\Sigma_{\mathrm{aux}}(\omega;L)
=
K_{EQ}(L)\,D_{\mathrm{aux}}^{-1}(\omega;L)\,K_{QE}(L),
$$

and then projected as

$$
\Sigma_{\mathrm w}^{(\mathrm{aux})}(L,E)
=
P_{\mathrm w}(L,E)\,\Sigma_{\mathrm{aux}}(\omega(E);L)\,P_{\mathrm w}(L,E).
$$

This direction now has real weak-side leverage; it is not an inert extension.

## Current weak benchmark state

There are two benchmark readings that must not be conflated.

### Strict-cycle weak by itself

The strict-cycle path is no longer the old negative-collapse story, but it is
also not the same thing as the earlier less strict clean path.

Earlier exact strict-cycle readings showed:

- NOvA/MINOS collapse was fixed on the disappearance side,
- T2K geometry itself is effectively SM-flat,
- remaining T2K tension is benchmark-level parameter-point tension, not a
  T2K-specific transport failure.

### Shared structural calibration current state

At the current shared point

- `aux_v2_scale = 1.5`

weak gives:

- `dchi2_NOvA = +5.533`
- `dchi2_MINOS = +0.035`
- `T2K penalty = 0.392623`
- weak medium total `= +5.175377`

So current weak is clearly positive under the one-shot shared structural
calibration.

That is not no-fit. It is a shared structural calibration result.

## Current faithfulness verdict

The stable honest verdict for weak is:

- mathematically: `strongly completed`
- foundationally: `nontrivial and internally consistent`
- code realization: `materially faithful but not theorem-level literal`
- benchmark status: `positive under shared structural calibration`

Weak is closer to the uploaded full-physics math than strong.

But weak is still not fully literal because:

- the exact Hessian is not literally derived from the full uploaded `H_sub`
  on the complete coordinate graph,
- response differentials are analytic within the current lifted local kernel,
  and now remain literal through the running direct-symbolic local-lift and
  source-family layers, but are not yet a literal symbolic Hessian
  differential of the full uploaded coordinate potential,
- the running non-Markovian propagator now spans exponential, multipole, and
  direct sampled history-weight closure classes, and now also includes a mixed
  operator-basis history path, and now also a fixed-basis exact component
  matrix-history path with explicit `D38` cross memory, but still not a fully
  general exact uploaded memory-kernel/history operator.

### 2026-03-18 addendum

The weak running path is now more literal than the 2026-03-17 state in three
additional concrete ways:

1. the relay-pair `K` diagonal differential mismatch in the direct-symbolic
   full-graph generator was real and is now closed
2. the clean weak hook default is now
   `density_mode = "non_markovian_component_history"`
   and that running branch now genuinely consumes the raw bridge-level local
   operator family rather than silently falling back to the older fixed-basis
   component history
3. the complete full-graph literal-term branch now exactly matches the running
   direct-symbolic weak path at the reduced-block level, and the running exact
   bridge now uses that more literal branch as its raw kernel builder
4. the complete full-graph projection no longer ignores the newly added
   coordinates completely; explicit reduced-basis support now exists on
   `b_{i,2}` and `y_{ij,mn}` while the running reduced blocks remain exact
5. the complete full-graph skeleton no longer stops at nearest-neighbor relay
   pairs only; second-neighbor route-pair sectors are now explicit as well,
   while the running reduced blocks remain exact
6. the complete full-graph skeleton now spans the full route-pair family for
   the current `edge_dim = 6` weak graph:
   `(0,1) (1,2) (2,3) (3,4) (4,5) (0,2) (1,3) (2,4) (3,5) (0,3) (1,4)
   (2,5) (0,4) (1,5) (0,5)`
7. representative bridge audit of the current raw component-history path shows
   that the first retained running operator has nonzero off-diagonal content
   (`offdiag_norm = 0.11127`) while still reconstructing the extracted memory
   moments at machine precision on that representative point

Representative weak low-resolution MINOS sanity remained stable through those
changes:

- `dchi2 = +0.033`

At the same time, the current weak literalization stack is now expensive enough
that full NOvA low-resolution reruns do not finish inside a 1-hour wall-clock
budget:

- `nova_channels_official_merged_explicit_v1.json`
- `steps = 6`, `true_energy_substeps = 1` timed out at `1 hour`
- `steps = 4`, `true_energy_substeps = 1` timed out at `1 hour`

## What remains open

These are the real remaining weak open circles.

1. full literal symbolic Hessian from the uploaded substrate Hamiltonian on the
   complete uploaded coordinate set and full graph, beyond the current explicit
   more-complete finite full-graph Hessian skeleton
2. fully general exact non-Markovian kernel/history-operator realization beyond
   the current bridge-resolved multipole, sampled history-weight, matrix-history,
   and raw local-operator component-history closure classes
3. experiment-native MINOS rate/background semantics

The last item is external-data closure, not reduced weak math.

Current local audit result:

- `minos_channels_explicit_noosc_v1.json` is derived and not experiment-native,
- `minos_channels_hybrid_v1.json` is hybrid/provisional for the added channels,
- no local official experiment-native multi-channel MINOS background
  decomposition has been identified in the repo.

## Continuation boundary for future chats

If future work continues from this file, the stable weak truth is:

- weak math completion is real,
- foundational validation is real,
- weak hook/microphysics chain is real,
- shared auxiliary leverage is real,
- weak benchmark positivity currently exists at the shared point,
- but weak is still not a 100% theorem-level literal implementation of the
  uploaded math.

That is the right starting truth.
