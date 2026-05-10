# BELL_FIRSTPRINCIPLES_SCORECARD_v2

This file is a scorecard summary built from locked Bell evaluation `*_summary.json` outputs.
It does not by itself declare a performance pass.

## Coverage

| run | slots4-8 |
|---|---|
| 01_11 | no |
| 02_54 | no |
| 03_43 | no |

Coverage complete: **False**
Rows loaded: **3**
Sign matches: **0/3**
Params-hash consistent: **True**

## Params hash

- `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427`

## Scorecard table

| run | window | J_observed | J_model | delta_J | abs_delta_J | sign_match | params_hash |
|---|---|---:|---:|---:|---:|:---:|---|
| 01_11_CH_pockel_100kHz.run4.afterTimingfix.dat.compressed.build | slots4-8 | 550 | 0 | -550 | 550 | no | `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427` |
| 02_54_CH_pockel_100kHz.run4.afterTimingfix2.dat.compressed.build | slots4-8 | 176 | 0 | -176 | 176 | no | `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427` |
| 03_43_run4_afterfixingModeLocking.build | slots4-8 | 151 | -0.0419026478428 | -151.041902648 | 151.041902648 | no | `0220a18e62ac4021dea991922fbfc5d88028638d01da44bf5e45670e3f573427` |

## Notes

- Minimum paper columns included: `run`, `window`, `J_observed`, `J_model`, `sign_match`, `abs_delta_J`, `params_hash`.
- `delta_J` is kept explicitly because first real-data eval summaries are required to include it.
- Any completeness or hash inconsistency should be treated as an evaluation-state issue, not hidden.
