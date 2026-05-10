# BELL_FIRSTPRINCIPLES_SCORECARD_v2

This file is a scorecard summary built from locked Bell evaluation `*_summary.json` outputs.
It does not by itself declare a performance pass.

## Coverage

| run | slot6 | slots5-7 | slots4-8 |
|---|---|---|---|
| 01_11 | yes | yes | yes |
| 02_54 | yes | yes | yes |
| 03_43 | yes | yes | yes |

Coverage complete: **True**
Rows loaded: **9**
Sign matches: **0/9**
Params-hash consistent: **True**

## Params hash

- `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427`

## Scorecard table

| run | window | phase_mode | J_observed | J_model | delta_J | abs_delta_J | sign_match | params_hash |
|---|---|---|---:|---:|---:|---:|:---:|---|
| 01_11 | slot6 | surrogate_from_ch_margin_and_slot_moments | 122 | -0.00462396490372 | -122.004623965 | 122.004623965 | no | `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427` |
| 01_11 | slots5-7 | surrogate_from_ch_margin_and_slot_moments | 398 | -0.00469552272459 | -398.004695523 | 398.004695523 | no | `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427` |
| 01_11 | slots4-8 | surrogate_from_ch_margin_and_slot_moments | 550 | -0.00419156655938 | -550.004191567 | 550.004191567 | no | `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427` |
| 02_54 | slot6 | surrogate_from_ch_margin_and_slot_moments | 8 | -0.00147268974053 | -8.00147268974 | 8.00147268974 | no | `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427` |
| 02_54 | slots5-7 | surrogate_from_ch_margin_and_slot_moments | 41 | -0.00188844231846 | -41.0018884423 | 41.0018884423 | no | `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427` |
| 02_54 | slots4-8 | surrogate_from_ch_margin_and_slot_moments | 176 | -0.00311203074704 | -176.003112031 | 176.003112031 | no | `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427` |
| 03_43 | slot6 | hdf5_phase_arrays | 13 | -0.0420935671942 | -13.0420935672 | 13.0420935672 | no | `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427` |
| 03_43 | slots5-7 | hdf5_phase_arrays | 49 | -0.041937584279 | -49.0419375843 | 49.0419375843 | no | `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427` |
| 03_43 | slots4-8 | hdf5_phase_arrays | 151 | -0.0419026478428 | -151.041902648 | 151.041902648 | no | `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427` |

## Notes

- Minimum paper columns included: `run`, `window`, `J_observed`, `J_model`, `sign_match`, `abs_delta_J`, `params_hash`.
- `delta_J` is kept explicitly because first real-data eval summaries are required to include it.
- Any completeness or hash inconsistency should be treated as an evaluation-state issue, not hidden.
