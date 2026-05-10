# Bell Status

Date: 2026-03-12

## Bottom Line

- Current effective Bell v2 pipeline does not pass.
- Current 3x3 scorecard is `0/9` sign matches.
- A plausible Bob-side global outcome-convention flip rescues only `03_43`.
- Under that convention-aware readout, the result is `3/9` sign matches, all from `03_43`.
- `01_11` and `02_54` remain negative across all three windows.

## Best Evidence

- Current 3x3 scorecard:
  - `out/BELL_FIRSTPRINCIPLES_SCORECARD_v2_effective_3x3.csv`
  - `out/BELL_FIRSTPRINCIPLES_SCORECARD_v2_effective_3x3.md`
- Convention-aware merged report:
  - `out/BELL_CONVENTION_FINAL_REPORT_v1_3x3.csv`
  - `out/BELL_CONVENTION_FINAL_REPORT_v1_3x3.md`
- Bob-flip layer budget:
  - `out/layer_isolation_allwindows_allruns/BELL_LAYER_EROSION_BUDGET_v1_bobflip.csv`
  - `out/layer_isolation_allwindows_allruns/BELL_LAYER_EROSION_BUDGET_v1_bobflip.md`
- Bob-flip CH-term erosion:
  - `out/layer_isolation_allwindows_allruns/BELL_CH_TERM_EROSION_v1_bobflip.csv`
  - `out/layer_isolation_allwindows_allruns/BELL_CH_TERM_EROSION_v1_bobflip.md`

## Provenance Status

- Real-data observed-summary path is closed from processed NIST HDF5.
- Real-data effective `instance_observables` path is now present in-repo.
- Effective Bell v2 real-data run chain is working end-to-end.
- This is still an effective/derived closure, not a waveform-first-principles closure.

## Mechanism Summary

- There is strong evidence for a local Bob-side `+/-` outcome-convention mismatch candidate.
- That mismatch is enough to make all `03_43` windows positive.
- It is not enough to rescue `01_11` or `02_54`.
- In weak runs, the main failure mode is erosion of the positive `P(++|ab)` term.
- The largest negative layer for `01_11` and most `02_54` windows is dissipation.
- The positivity loss point is usually detector stage; one `02_54` window fails already at dissipation.

## Practical Read

- Full multi-run Bell performance pass is still unlikely.
- A narrow partial salvage for `03_43` is plausible under convention-aware interpretation.
- Further tuning is low-priority unless the project goal explicitly shifts to convention-sensitive salvage rather than robust multi-run closure.
