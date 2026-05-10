# Bell first-principles real-data hook note (v1)

What is now connected:

- `EntanglementUnifiedAdapter` is used as the model-side provider.
- `nist_ch_data_observed_builder_v1_DROPIN.py` canonicalizes observed Bell summaries.
- `run_bell_first_principles_eval_v1_DROPIN.py` produces the required `*_summary.json`, `*_state_audit.json`, and `*_telemetry.json` outputs.
- `bell_firstprinciples_scorecard_v1_DROPIN.py` aggregates those summaries into the required scorecard CSV/MD pair.

Important honesty boundary:

- This builder does **not** reconstruct Bell events from raw NIST HDF5/build files.
- It expects an already-built observed summary for a given run/window.
- Therefore the code-level hook to the forward model is complete, but the raw-data reconstruction layer remains external.

Current paper-aligned target matrix:

- runs: `01_11`, `02_54`, `03_43`
- windows: `slot6`, `slots5-7`, `slots4-8`

Current embedded paper-facing evidence remains the `slots4-8` branch with positive observed `J` on all three main runs.
