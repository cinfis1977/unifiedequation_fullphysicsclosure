# Weak Strict-Cycle Autopsy

Date: 2026-03-15

This note records the first channel/bin-level autopsy of the weak clean path after all weaker transport fallbacks were removed and the code was forced onto the strict cycle-return route.

## 1. Benchmark point

Runner:

- `weak_clean_pack_runner_v1.py`
- `--steps 12 --true_energy_substeps 3`
- `--transport_mode strict_cycle`

Observed direct pack results:

- official NOvA merged explicit pack:
  - `dchi2_NOvA = -2.096`
- explicit MINOS pack:
  - `dchi2_MINOS = -8.869`

Observed real T2K penalty at the same point:

- `T2K penalty = 0.392623`

Observed total benchmark score:

$$
\mathrm{TOTAL\ SCORE}
=
-2.096
+
-8.869
-
4.085570
=
-15.050570.
$$

## 2. Channel localization

NOvA channel breakdown:

- `NOvA_app_FHC = +0.004`
- `NOvA_app_RHC = +0.000`
- `NOvA_dis_FHC = -1.666`
- `NOvA_dis_RHC = -0.434`

MINOS:

- `MINOS_dis_FHC = -8.869`

So the strict-cycle failure is **not** appearance-driven. It is overwhelmingly a **disappearance survival-side failure**.

## 3. Bin localization

The strongest negative bins are:

### NOvA_dis_FHC

- `E = 2.125 GeV`  -> `dchi_bin = -0.411`
- `E = 1.950 GeV`  -> `dchi_bin = -0.228`
- `E = 1.850 GeV`  -> `dchi_bin = -0.222`
- `E = 1.750 GeV`  -> `dchi_bin = -0.196`

### MINOS_dis_FHC

- `E = 1.75 GeV`   -> `dchi_bin = -3.768`
- `E = 1.25 GeV`   -> `dchi_bin = -2.421`
- `E = 0.50 GeV`   -> `dchi_bin = -1.137`
- `E = 2.25 GeV`   -> `dchi_bin = -0.833`

This localizes the damage to the **disappearance active band**, especially the low-to-mid atmospheric region.

## 4. Probability-level diagnosis

The appearance channels are nearly unchanged:

- `NOvA_app_FHC` mean `P_geo/P_sm ~ 0.999897`
- `NOvA_app_RHC` mean `P_geo/P_sm ~ 1.000106`

The disappearance channels show a systematic upward shift:

- `NOvA_dis_FHC` mean `P_geo/P_sm ~ 1.002625`
- `NOvA_dis_RHC` mean `P_geo/P_sm ~ 1.001713`
- `MINOS_dis_FHC` mean `P_geo/P_sm ~ 1.001778`

The largest survival-side shifts occur in the active bins:

- NOvA_dis_FHC reaches `P_geo/P_sm ~ 1.0052`
- MINOS_dis_FHC reaches `P_geo/P_sm ~ 1.0064`

Thus the strict cycle-return path is currently making the survival channels **slightly too coherent / too high-survival** relative to SM in precisely the bins where the experiments already prefer stronger disappearance.

## 5. What this means physically

This autopsy does distinguish the next correction layer.

### It does **not** primarily point to:

- appearance-phase microphysics,
- CP-odd holonomy sign,
- generic outer weak reduced-equation form.

### It points primarily to:

- disappearance return microphysics,
- active-band survival transport,
- the balance between coherent return and dephasing in the strict cycle-return kernel.

In plain terms:

- the strict cycle-return object is currently returning too much same-branch coherence,
- or equivalently feeding too little disappearance-side decoherence,
- in the atmospheric survival band.

## 6. Math-vs-rate conclusion

This failure pattern is more diagnostic of **microphysics / reduced-kernel sign-and-balance** than of generic rate semantics, because:

1. the dominant channels are disappearance channels only,
2. the effect appears directly at the probability level (`P_geo > P_sm`),
3. appearance is essentially neutral,
4. the sign is coherent across NOvA and MINOS disappearance bins.

The remaining MINOS rate-data ambiguity still matters globally, but it is **not** the first-order explanation of the strict-cycle collapse.

## 7. Practical next move

The next physically justified target is:

- re-derive the **strict disappearance return kernel**
- specifically the coherent-return vs decoherence split inside the active band
- without changing appearance transport and without reintroducing weaker fallback transport modes

So the immediate correction target is:

- `microphysics / reduced-kernel balance`

not:

- generic event-rate semantics
- and not the outer weak GKSL/math form itself

## 8. First strict-cycle fix

The strict disappearance selector was then rebuilt from:

- the raw same-branch cycle-return amplitude,
- route occupancy weighting,
- and relock support weighting,

instead of the previous overly coherent strict unitary return object.

Observed medium-resolution direct reruns after this fix:

- `NOvA = +0.006`
- `MINOS = +0.011`

With the corrected real T2K penalty:

- `T2K penalty = 0.392623`

the reconstructed total becomes

$$
\mathrm{TOTAL\ SCORE}
=
0.006
+
0.011
-
0.392623
=
-0.375623.
$$

So the autopsy diagnosis was correct:

- the dominant strict-cycle collapse really was in disappearance-side microphysics,
- patching the return/decoherence balance almost completely neutralized the NOvA and MINOS weak-data failure,
- the remaining negative total is now dominated by the T2K-compatible parameter-point closure rather than by the previous disappearance collapse itself.

## 9. Internal T2K projection check

To remove the residual ambiguity that the remaining miss might be caused only by carrying a historical external T2K point, the strict-cycle weak model was checked against the T2K geometry directly before attempting any internal projection.

Observed direct strict-cycle vs SM deviations at the current weak point:

- `T2K_app_FHC`: `ΔP = -1.18e-06`
- `T2K_app_RHC`: `ΔP = +9.52e-07`
- `T2K_dis_FHC`: `ΔP = -3.56e-07`
- `T2K_dis_RHC`: `ΔP = -2.95e-07`

So the strict-cycle weak geometry is effectively **SM-flat** at T2K for the current benchmark point. In that limit, the only honest internal effective T2K point is just the current underlying weak point itself:

- `s2th23 = 0.55`
- `dm2 = 0.0025`
- `dcp = -1.5 rad`

and the corresponding real T2K penalty remains

- `T2K penalty = 0.392623`

So the remaining weak strict-cycle miss is **not** caused by a T2K-specific geometric distortion inside the current weak model. At T2K, the strict-cycle path is numerically almost identical to SM, and the residual penalty is therefore a benchmark-level parameter-point tension rather than a T2K microphysics failure of the current geometric transport.
