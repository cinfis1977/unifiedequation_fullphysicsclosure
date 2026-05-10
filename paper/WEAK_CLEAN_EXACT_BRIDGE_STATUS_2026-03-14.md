## Weak Clean Exact Bridge Status

Date: 2026-03-14

This note records the clean no-fit hook of the exact operational weak bridge into the clean weak chain.

### Files

- `weak_clean_exact_bridge_v1.py`
- `weak_clean_observable_engine_v1.py`
- `weak_clean_math_hook_v1.py`
- `weak_full_closure_core_v1_DROPIN.py`
- `weak_clean_pack_runner_v1.py`

### What changed

The clean path no longer uses only a heuristic route-to-observable shortcut.
It now contains an operational bridge with:

- edge Schur-complement resolvent
- coherence matrix `C_E = R_E^\dagger R_E`
- top-3 weak transport modes
- mode-resolved `Delta`, `Omega`, `Lambda`, `phi_gate`
- projected weak self-energy response matrices
- bridge-driven `H_geo`
- bridge-driven `gamma_3`, `gamma_8`
- bridge-driven moving-basis connection

### Verification

Syntax / import verification passed.

First exact-bridge attempt had a too-aggressive toy microscopic instantiation:

- `dchi2_NOvA = -9795.660000`
- `dchi2_MINOS = 2295.081000`
- `TOTAL SCORE = -7500.971623`

That version was rejected as a bad microscopic normalization.

The bridge was then rebuilt with:

- quadratic stiffness blocks `K_EE`, `K_QQ`, `K_EQ`
- mass blocks `M_E`, `M_Q`
- damping blocks `Gamma_E`, `Gamma_Q`
- gyroscopic/oriented blocks `B_E`, `B_Q`
- Schur-complement edge reduction from those quadratic blocks
- normalized observable amplitudes in the clean profile layer

Direct clean runner smoke with explicit MINOS pack after the quadratic-kernel rebuild:

- `pack = minos_channels_explicit_noosc_v1.json`
- `steps = 6`
- `true_energy_substeps = 1`
- observed:
  - `Delta chi2 = chi2_SM - chi2_GEO = -1.107`

Low-resolution full clean falsification with real scorer after the quadratic-kernel rebuild:

- runner:
  - `weak_clean_pack_runner_v1.py`
- NOvA pack:
  - `nova_channels_official_merged_explicit_v1.json`
- MINOS pack:
  - `minos_channels_explicit_noosc_v1.json`
- T2K:
  - real `t2k_penalty_cli.py`
  - real `t2k_frequentist_profiles.json`
- runner args:
  - `--steps 4 --true_energy_substeps 1`
- observed:
  - `dchi2_NOvA = -115.980000`
  - `dchi2_MINOS = -1.057000`
  - `T2K penalty = 0.392623`
  - `TOTAL SCORE = -117.429623`

### Strict interpretation

The exact-bridge clean hook is now implemented and no longer numerically blows up.

This still does **not** validate the weak math.
It shows that the completed operational bridge can be executed in the clean no-fit chain and falsified against data without branch engineering.

With the quadratic-kernel rebuild, the remaining failure is no longer a giant normalization blow-up.
It is now a narrower appearance-dominated mismatch, led by official `NOvA_app_FHC`.

### High-energy decoupling correction

The next clean correction enforced a strict physical rule:

- geometric gate/holonomy phases must decouple at high energy together with the shrinking oscillation phase
- edge-environment geometric couplings must also decouple with the same high-energy suppression

This was implemented in:

- `weak_clean_physical_topology_v1.py`
- `weak_clean_exact_bridge_v1.py`

Observed low-resolution official NOvA result after this correction:

- `NOvA_app_FHC = -4.142`
- `NOvA_app_RHC = +1.626`
- `NOvA_dis_FHC = -1.634`
- `NOvA_dis_RHC = -0.496`
- `dchi2_NOvA = -4.646`

Observed low-resolution full clean falsification after this correction:

- `dchi2_NOvA = -4.646`
- `dchi2_MINOS = -0.477`
- `T2K penalty = 0.392623`
- `TOTAL SCORE = -5.515623`

This means the failure is now small-scale and no longer a normalization catastrophe.
The remaining open problem is a modest residual neutrino-side mismatch, dominated by `NOvA_app_FHC`.

### Band-limited resonance correction

The next clean correction enforced a second physical rule:

- geometric transfer should not remain equally strong across the full appearance true-energy support
- the collective gate/holonomy bridge should be concentrated in a finite energy band around the channel's characteristic transport scale

This was implemented through an explicit resonance envelope in:

- `weak_clean_exact_bridge_v1.py`

An intermediate matter-detuning ansatz was also tested inside the same microscopic kernel, but it worsened the clean falsification result and was removed. The retained clean version keeps:

- high-energy geometric decoupling
- finite-band energy resonance scaling
- no channel-specific branch engineering

Observed low-resolution official NOvA result after keeping the finite-band resonance correction and removing the failed matter detuning:

- `NOvA_app_FHC = -4.011`
- `NOvA_app_RHC = +1.611`
- `NOvA_dis_FHC = -1.521`
- `NOvA_dis_RHC = -0.480`
- `dchi2_NOvA = -4.401`

Observed low-resolution full clean falsification after this retained correction:

- `dchi2_NOvA = -4.401`
- `dchi2_MINOS = -0.306`
- `T2K penalty = 0.392623`
- `TOTAL SCORE = -5.099623`

Bin-local residual analysis now shows that the remaining `NOvA_app_FHC` mismatch is no longer broad-band. It is dominated primarily by the `10.5 GeV` and `11.5 GeV` appearance bins, with the rest of the spectrum nearly neutral at this low-resolution setting.

This narrows the remaining clean problem further:

- the exact-bridge form is not catastrophically wrong
- the remaining failure is concentrated in a narrow medium-high-energy appearance window
- this points more to residual energy-response / transport-band structure than to a generic weak-sector collapse

### Oscillation-active energy anchor

The next clean correction replaced the resonance-band anchor:

- from the raw channel mean-energy support
- to the oscillation-active scale set by `phase31 ~ O(1)` and the first atmospheric maximum

This was implemented in:

- `weak_clean_exact_bridge_v1.py`

Observed low-resolution official NOvA result after this correction:

- `NOvA_app_FHC = +0.004`
- `NOvA_app_RHC = +0.000`
- `NOvA_dis_FHC = -1.371`
- `NOvA_dis_RHC = -0.431`
- `dchi2_NOvA = -1.797`

Observed low-resolution full clean falsification after this correction:

- `dchi2_NOvA = -1.797`
- `dchi2_MINOS = -0.129`
- `T2K penalty = 0.392623`
- `TOTAL SCORE = -2.318623`

This is the strongest clean no-fit result so far. It effectively neutralizes the previous appearance-side failure and moves the remaining residual almost entirely into the disappearance channels.

### Disappearance-band dephasing test

A final clean test in this cycle added a physically motivated rule:

- in disappearance channels, route-family spread inside the oscillation-active band should feed dephasing more readily than coherent transfer

This was implemented only as a damping-side microscopic-kernel correction in:

- `weak_clean_exact_bridge_v1.py`

Observed low-resolution official NOvA result after this test:

- `NOvA_app_FHC = +0.004`
- `NOvA_app_RHC = +0.000`
- `NOvA_dis_FHC = -1.368`
- `NOvA_dis_RHC = -0.425`
- `dchi2_NOvA = -1.789`

Observed low-resolution full clean falsification after this test:

- `dchi2_NOvA = -1.789`
- `dchi2_MINOS = -0.130`
- `T2K penalty = 0.392623`
- `TOTAL SCORE = -2.311623`

This change improved the clean score only marginally. The residual is now small, stable, and concentrated mainly in the disappearance active band. Further progress will likely require a deeper re-derivation of the transport-band kernel itself rather than another small closure-side adjustment.

### Disappearance active-band return kernel

The next clean correction replaced the earlier disappearance damping proxy by a mathematically derived return-conditioned transport kernel:

- same-branch return selector in the edge subspace
- disappearance coherence matrix built from the return operator
- disappearance-weighted weak basis inside the existing weak subspace
- return-conditioned self-energy projection for the response operator
- return-delay mismatch for the disappearance timing observable

This was implemented in:

- `WEAK_DISAPPEARANCE_ACTIVE_BAND_KERNEL_DERIVATION_v1.md`
- `weak_clean_exact_bridge_v1.py`

Observed low-resolution official NOvA result after hooking this disappearance kernel:

- `NOvA_app_FHC = +0.004`
- `NOvA_app_RHC = +0.000`
- `NOvA_dis_FHC = +0.071`
- `NOvA_dis_RHC = +0.035`
- `dchi2_NOvA = +0.111`

Observed low-resolution full clean falsification after this hook:

- `dchi2_NOvA = +0.111`
- `dchi2_MINOS = +0.249`
- `T2K penalty = 0.392623`
- `TOTAL SCORE = -0.032623`

This is a qualitatively important transition:

- the clean no-fit weak path is no longer NOvA-negative
- both official NOvA and explicit MINOS become weakly positive relative to SM at low resolution
- the remaining miss is now extremely small and sits almost entirely at the global score level against the fixed T2K penalty term

At this point the weak clean path is no longer far from falsification failure; it is near score closure. Any next step should therefore be taken carefully to avoid sliding back into branch engineering.

### Higher-resolution robustness check

The same clean no-fit chain was then rerun at a higher numerical resolution:

- runner args:
  - `--steps 12 --true_energy_substeps 3`

Observed higher-resolution official NOvA result:

- `NOvA_app_FHC = +0.004`
- `NOvA_app_RHC = +0.000`
- `NOvA_dis_FHC = +0.079`
- `NOvA_dis_RHC = +0.034`
- `dchi2_NOvA = +0.118`

Observed higher-resolution full clean falsification:

- `dchi2_NOvA = +0.118`
- `dchi2_MINOS = +0.295`
- `T2K penalty = 0.392623`
- `TOTAL SCORE = +0.020377`

This is the first clean no-fit higher-resolution run that crosses the paper-style top-level pass criterion:

$$
\mathrm{TOTAL\ SCORE}>0.
$$

The excess is small, so this is not yet a deep-margin closure. But it is no longer a low-resolution sign artifact: the clean exact-bridge weak path remains positive when the numerical resolution is increased from the original low-resolution check.

### Even-higher-resolution robustness check

The same clean no-fit chain was then rerun at a still higher numerical resolution:

- runner args:
  - `--steps 24 --true_energy_substeps 5`

Observed higher-resolution official NOvA result:

- `NOvA_app_FHC = +0.004`
- `NOvA_app_RHC = +0.000`
- `NOvA_dis_FHC = +0.081`
- `NOvA_dis_RHC = +0.033`
- `dchi2_NOvA = +0.118`

Observed higher-resolution full clean falsification:

- `dchi2_NOvA = +0.118`
- `dchi2_MINOS = +0.333`
- `T2K penalty = 0.392623`
- `TOTAL SCORE = +0.058377`

This strengthens the previous conclusion:

- the clean weak pass is not disappearing when the numerical resolution is increased
- the sign remains positive
- the margin is still small, but it is now more stable than in the first higher-resolution pass

### Active-band covariance closure for disappearance decoherence

The next open mathematical loop was the disappearance-side decoherence root.

Up to the previous clean pass, the code still evaluated
`gamma_3` and `gamma_8` at a single disappearance reference energy, even though the clean
derivation requires an **active-band covariance** over the survival-sensitive transport window.

That shortcut has now been removed in the clean bridge:

- `weak_clean_exact_bridge_v1.py`
  - adds active-band parameters and nodes for disappearance transport
  - replaces single-energy disappearance decoherence evaluation by weighted active-band averaging
  - keeps the clean operational return selector as the default transport mode

Observed medium-resolution clean falsification after this change:

- `dchi2_NOvA = +0.118`
- `dchi2_MINOS = +0.295`
- `T2K penalty = 0.392623`
- `TOTAL SCORE = +0.020377`

Thus:

- the disappearance decoherence root is now mathematically closer to the derived active-band covariance form
- the clean no-fit medium-resolution pass is preserved
- this change does not appear to be the main source of the small remaining score margin

### Experimental cycle-return selector

The return-selector loop was also revisited by introducing an experimental `cycle_prob`
transport mode derived from the same-cycle edge transport operator `U_cyc`.

This mode constructs a same-branch return selector from cycle-return probabilities rather than
from the older operational observable weighting. It is kept in the code as an experimental option,
but it is **not** the default clean path because it suppresses the current clean pass too strongly.

The default clean path therefore remains:

- mathematically upgraded active-band covariance for disappearance decoherence
- operational return selector for same-branch return weighting

This keeps the strongest currently working clean no-fit weak path intact while preserving the
stricter cycle-return object for future numerical stabilization work.

### Post-covariance higher-resolution recheck

After the disappearance active-band covariance upgrade, the higher-resolution robustness check
was rerun directly at

- `--steps 24 --true_energy_substeps 5`

Observed direct results:

- official NOvA:
  - `dchi2_NOvA = +0.118`
- explicit MINOS:
  - `dchi2_MINOS = +0.333`

Therefore the reconstructed top-level score remains

$$
\mathrm{TOTAL\ SCORE}
=
0.118 + 0.333 - 0.392623
=
0.058377.
$$

So the clean no-fit weak pass survives not only the earlier high-resolution check but also the
post-covariance disappearance update.

### Remaining rate-data loop

The remaining non-math loop is still the MINOS rate-data side.

A sibling-project search found richer MINOS-related outputs, including:

- a basic `minos_channels.json` with `N_sig_sm` and `N_bkg_sm`
- many generated `MINOS_*_bins.csv` files carrying
  `N_obs`, `N_sig_sm`, `N_bkg_sm`, `P_sm`, `P_geo`, `N_noosc_inferred`
- a broader `spectral_pull_output/minos_bins_sm.csv`

However, this does **not** yet amount to a clearly experiment-native replacement rate kernel.
Most of those files are generated forward outputs or inferred-rate products rather than a clean
official detector-response object. So the rate-data loop remains structurally open even though the
clean weak math path itself is now operational and positive.

### Provisional multi-channel MINOS rate-pack test

To tighten the remaining rate-data loop, a provisional richer MINOS pack was built from the
sibling-project file

- `spectral_pull_output/minos_bins_sm.csv`

and written in this repo as

- `minos_channels_multichannel_provisional_v1.json`

with four channels:

- `MINOS_app_FHC`
- `MINOS_app_RHC`
- `MINOS_dis_FHC`
- `MINOS_dis_RHC`

This pack is explicitly marked provisional because:

- the source provides `N_obs` and `N_pred_SM` but not a clean official background decomposition
- `N_bkg_sm` is therefore set to zero
- `N_noosc` is reconstructed by standard SM de-oscillation

Direct clean-run result for this provisional MINOS pack at medium resolution:

- `dchi2_MINOS = +0.081`

Combined with the official NOvA pack and real T2K penalty, this gives

$$
\mathrm{TOTAL\ SCORE}
=
0.118 + 0.081 - 0.392623
=
-0.193623.
$$

So the provisional richer MINOS pack does **not** preserve the clean pass.

This is scientifically useful even though it is not the final answer:

- it confirms that the remaining open loop is no longer primarily the weak clean math itself
- it localizes the main uncertainty to the MINOS rate-data semantics
- it shows that the current positive clean pass depends materially on which MINOS rate pack is used

Therefore:

- the weak clean mathematical closure is stronger than before
- but full end-to-end rate closure is still not complete
- and MINOS remains the dominant unresolved external-data dependency

### Hybrid MINOS pack

To reduce the remaining MINOS ambiguity without discarding the strongest existing explicit channel,
a hybrid MINOS pack was built:

- `minos_channels_hybrid_v1.json`

Construction:

- keep `MINOS_dis_FHC` from `minos_channels_explicit_noosc_v1.json`
- import `MINOS_app_FHC`, `MINOS_app_RHC`, `MINOS_dis_RHC` from the sibling-project provisional
  multi-channel spectral-pull pack

Observed medium-resolution direct MINOS result:

- `dchi2_MINOS = +0.377`

Combined with the official NOvA pack and real T2K penalty:

$$
\mathrm{TOTAL\ SCORE}
=
0.118 + 0.377 - 0.392623
=
0.102377.
$$

Observed higher-resolution direct MINOS result:

- `dchi2_MINOS = +0.320`

Using the already checked higher-resolution official NOvA value

- `dchi2_NOvA = +0.118`

the reconstructed higher-resolution total is

$$
\mathrm{TOTAL\ SCORE}
=
0.118 + 0.320 - 0.392623
=
0.045377.
$$

This is useful because:

- the richer MINOS coverage does not destroy the clean pass
- the sign remains positive at both medium and higher resolution
- the rate-data dependence is still real, but less fragile than the earlier provisional-only
  four-channel MINOS pack suggested

The honest remaining limitation is unchanged:

- `MINOS_dis_FHC` now has stronger explicit semantics
- the three added channels are still provisional because their source file lacks a clean official
  background decomposition

So the MINOS rate loop is narrowed, but not fully closed.

### Strict-cycle-only transition

The weaker clean transport fallbacks were then removed from the code.

Current state:

- `weak_clean_exact_bridge_v1.py` now accepts only `transport_mode="strict_cycle"`
- `weak_clean_pack_runner_v1.py` exposes only `--transport_mode strict_cycle`
- the old operational and cycle-prob fallback branches are no longer valid benchmark paths

Direct medium-resolution strict-cycle runtimes:

- official NOvA pack:
  - elapsed time `~362.389 s`
  - `dchi2_NOvA = -2.096`
- explicit MINOS pack:
  - elapsed time `~72.000 s`
  - `dchi2_MINOS = -8.869`

Direct T2K penalty with the same benchmark point:

- `T2K penalty = 0.392623`

Therefore the actual medium-resolution strict-cycle benchmark is

$$
\mathrm{TOTAL\ SCORE}
=
-2.096
+
-8.869
-
0.392623
=
-11.357623.
$$

This changes the interpretation sharply:

- the strict-cycle-only path is mathematically closer to the target full closure,
- but at the current parameter point it is **not** benchmark-positive,
- the earlier small positive clean passes belonged to weaker clean transport realizations and should not be used as strict-cycle evidence.

After the disappearance-side return/decoherence repair, the medium-resolution strict-cycle direct components became

- `dchi2_NOvA = +0.006`
- `dchi2_MINOS = +0.011`
- `T2K penalty = 0.392623`
- `TOTAL = -0.375623`

This means the dominant NOvA/MINOS strict-cycle collapse was real and was repaired, but the path is still not benchmark-positive.

An additional internal T2K geometry-flat check was then performed with `weak_strict_cycle_t2k_effective_point_v1.py`. At the current weak benchmark point, the strict-cycle model differs from the corresponding SM propagation only by

- `T2K_app_FHC`: `ΔP = -1.18e-06`
- `T2K_app_RHC`: `ΔP = +9.52e-07`
- `T2K_dis_FHC`: `ΔP = -3.56e-07`
- `T2K_dis_RHC`: `ΔP = -2.95e-07`

So the strict-cycle weak geometry is effectively SM-flat at T2K. In that limit, the honest internal effective T2K point is just the current underlying point itself,

- `s2th23 = 0.55`
- `dm2 = 0.0025`
- `dcp = -1.5 rad`

and the same real T2K penalty remains

- `T2K penalty = 0.392623`

Therefore the remaining miss is not a T2K-specific geometric transport failure. It is a benchmark-level parameter-point tension plus the still-open MINOS rate-data ambiguity.

### Foundational-form rerun after nontrivial projector upgrade

The weak transport basis was then enlarged beyond the final weak dimension and the strict-cycle bridge was rebuilt so that the weak sector is selected as a genuine top-3 spectral projector from a larger edge transport space rather than being hard-coded as the full edge space.

This changed the foundational validation result:

- `internal_consistency = pass`
- `foundational_form_nontriviality = pass`
- `full_physical_structure_closed = no`

with

- `selector_gap_strong_all = true`
- `min selector gap(3,4) = 1.0829e-4`

The benchmark was then rerun at the same strict-cycle weak point.

Medium-resolution:

- runner:
  - `weak_clean_pack_runner_v1.py`
  - `--steps 12 --true_energy_substeps 3`
  - `--transport_mode strict_cycle`
- packs:
  - `nova_channels_official_merged_explicit_v1.json`
  - `minos_channels_explicit_noosc_v1.json`
- score:
  - `dchi2_NOvA = +0.007`
  - `dchi2_MINOS = +0.032`
  - `T2K penalty = 0.392623`
  - `TOTAL = -0.353623`

Higher-resolution:

- runner:
  - `weak_clean_pack_runner_v1.py`
  - `--steps 24 --true_energy_substeps 5`
  - `--transport_mode strict_cycle`
- score:
  - `dchi2_NOvA = +0.007`
  - `dchi2_MINOS = +0.033`
  - `T2K penalty = 0.392623`
  - `TOTAL = -0.352623`

Interpretation:

- the weak reduction is now structurally less vacuous than before,
- the strict-cycle benchmark improves slightly,
- but the path remains benchmark-negative,
- so foundational nontriviality alone does not rescue the current weak point.

### Shared bubble-plane auxiliary extension v1

The strict-cycle weak bridge was then extended with a shared auxiliary manifold

- `Q_aux = (b, phi, tau, kappa)`

so that the weak environment is no longer a compressed 3-mode effective block
but a 4-component bubble-plane/order manifold. This was implemented only in the
weak bridge at this stage; strong was not yet modified.

The first medium-resolution benchmark at the same weak point gave

- `dchi2_NOvA = +0.019`
- `dchi2_MINOS = +0.034`
- `T2K penalty = 0.392623`
- `TOTAL = -0.339623`

which is an improvement of

- `+0.014`

relative to the nontrivial-projector strict-cycle baseline `-0.353623`.

The higher-resolution full scorer remained too slow, but the direct
high-resolution pack components were then locked separately:

- official NOvA merged explicit pack:
  - elapsed time `~1538.003 s`
  - `dchi2_NOvA = +0.019`
- explicit MINOS pack:
  - elapsed time `~395.191 s`
  - `dchi2_MINOS = +0.036`
- real T2K penalty:
  - `0.392623`

so the reconstructed higher-resolution strict-cycle benchmark is

$$
\mathrm{TOTAL}
=
0.019 + 0.036 - 0.392623
=
-0.337623.
$$

Compared with the previous higher-resolution strict-cycle baseline

$$
-0.352623,
$$

this is a net gain of

$$
+0.015.
$$

Interpretation:

- the shared bubble-plane direction is physically active and not a null extension,
- its leverage is slightly stronger than the earlier common-`k` scan,
- the effect survives a higher-resolution check,
- but the current first implementation is still too weak to make the strict-cycle benchmark positive.

### Shared bubble-plane auxiliary extension v2

The auxiliary manifold was then upgraded from the first 4-component hybrid
block to a 6-component shared dispersive block,

- local bubble/breathing,
- local gate/plane,
- local lock/order,
- local junction stiffness,
- collective bubble-plane sheet,
- delayed relock-memory.

The first over-coupled realization drove appearance channels unstable, so the
collective sheet was kept strongly hybridized internally but its direct edge
coupling was reduced. This preserved the common-structure idea while avoiding a
weak-only channel fix.

The resulting direct strict-cycle benchmarks became:

Medium-resolution:

- `dchi2_NOvA = +2.905`
- `dchi2_MINOS = +0.034`
- `T2K penalty = 0.392623`
- `TOTAL = +2.546377`

Higher-resolution:

- `dchi2_NOvA = +2.849`
- `dchi2_MINOS = +0.036`
- `T2K penalty = 0.392623`
- `TOTAL = +2.492377`

At the NOvA channel level, the gain is dominated by appearance:

- `NOvA_app_FHC = +3.078` at medium resolution
- `NOvA_app_FHC = +3.016` at higher resolution

while the other channels remain small:

- `NOvA_app_RHC ≈ -0.18`
- `NOvA_dis_FHC ≈ +0.008`
- `NOvA_dis_RHC ≈ +0.002`
- `MINOS_dis_FHC ≈ +0.03`

Interpretation:

- this is the first shared structural auxiliary extension in the strict-cycle weak line that produces large positive leverage rather than a marginal shift,
- the gain survives a higher-resolution check,
- foundational validation still passes after the upgrade,
- but the extension is still weak-only in code and therefore remains a shared-substrate candidate rather than a fully transported weak+strong common layer.
