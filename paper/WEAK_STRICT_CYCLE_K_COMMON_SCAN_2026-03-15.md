# Weak Strict-Cycle Common-K Scan

Date: 2026-03-15

This note records a sensitivity check of a single cross-sector/common microscopic stiffness scale
applied uniformly to the strict-cycle quadratic blocks

- `K_EE`
- `K_QQ`
- `K_EQ`

inside `weak_clean_exact_bridge_v1.py`.

The purpose was not to retune the model, but to test whether the remaining weak miss is plausibly
dominated by a single shared `k` mismatch.

## 1. Implementation

The clean strict-cycle runner now accepts

- `--k_common_scale <float>`

which multiplies the microscopic quadratic blocks

$$
K_{EE},\ K_{QQ},\ K_{EQ}
\;\to\;
k_{\mathrm{common}}\,
K_{EE},\ k_{\mathrm{common}}\,K_{QQ},\ k_{\mathrm{common}}\,K_{EQ}.
$$

This leaves damping, bridge construction, and the external T2K penalty point unchanged.

## 2. Coarse low-resolution scan

Driver:

- `weak_strict_cycle_k_common_scan_v1.py`
- `steps = 6`
- `true_energy_substeps = 1`
- packs:
  - `nova_channels_official_merged_explicit_v1.json`
  - `minos_channels_explicit_noosc_v1.json`
- fixed external penalty:
  - `T2K penalty = 0.392623`

Observed scan:

- `k_common = 0.50`
  - `dchi2_NOvA = +0.003`
  - `dchi2_MINOS = +0.015`
  - `TOTAL = -0.374623`
- `k_common = 0.75`
  - `dchi2_NOvA = +0.005`
  - `dchi2_MINOS = +0.023`
  - `TOTAL = -0.364623`
- `k_common = 1.00`
  - `dchi2_NOvA = +0.007`
  - `dchi2_MINOS = +0.030`
  - `TOTAL = -0.355623`
- `k_common = 1.25`
  - `dchi2_NOvA = -0.001`
  - `dchi2_MINOS = +0.035`
  - `TOTAL = -0.358623`
- `k_common = 1.50`
  - `dchi2_NOvA = +0.016`
  - `dchi2_MINOS = +0.034`
  - `TOTAL = -0.342623`
- `k_common = 2.00`
  - `dchi2_NOvA = +0.016`
  - `dchi2_MINOS = +0.015`
  - `TOTAL = -0.361623`

Best low-resolution point in this scan:

- `k_common = 1.50`
- `TOTAL = -0.342623`

## 3. Medium-resolution confirmation

Medium-resolution rerun:

- `steps = 12`
- `true_energy_substeps = 3`
- `k_common = 1.50`

Observed:

- `dchi2_NOvA = +0.016`
- `dchi2_MINOS = +0.038`
- `T2K penalty = 0.392623`
- `TOTAL = -0.338623`

Baseline medium-resolution strict-cycle value at `k_common = 1.00` was

- `TOTAL = -0.353623`

So the shared-`k` scan improves the total only by

$$
\Delta \mathrm{TOTAL}
=
(-0.338623)-(-0.353623)
=
+0.015.
$$

## 4. Interpretation

The cross-sector/common stiffness scale is **not completely inert**.
It does move the weak strict-cycle benchmark slightly, and the best direction in this scan is
toward a somewhat larger common stiffness (`k_common > 1`).

But the effect is small:

- it does not produce a sign flip,
- it does not move NOvA anywhere near the `~0.4-0.5` band that would be benchmark-relevant,
- and it does not remove the remaining weak miss.

## 5. Honest conclusion

The final weak miss is **not primarily explained** by a single shared/common `k` mismatch across
microscopic sectors.

The common-`k` knob has only mild leverage. It is therefore better interpreted as a secondary
sensitivity than as the main missing closure ingredient.
