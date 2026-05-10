# Bell / Entanglement reset bundle

Created: 2026-03-09 17:14:49 UTC

This bundle contains the currently present Bell / entanglement / unified-core drop-in files from this session.

## Important honesty note

- `nist_ch_data_observed_builder_v2_DROPIN.py` is a raw **event-table** builder.
- It does **not** reconstruct Bell events from waveform-level raw detector traces.
- The real files you found under `data/nist/...*.build.hdf5` are exactly the right next input class for this builder, because they appear to be build/HDF5 event-table artifacts rather than placeholder waveform zips.

## Real NIST build/HDF5 paths you reported
- `data/nist/03_43_run4_afterfixingModeLocking.build.hdf5`
- `data/nist/hdf5/2015_09_18/01_11_CH_pockel_100kHz.run4.afterTimingfix.dat.compressed.build.hdf5`
- `data/nist/hdf5/2015_09_18/02_54_CH_pockel_100kHz.run4.afterTimingfix2.dat.compressed.build.hdf5`
- training-only: `data/nist/hdf5/2015_09_18/03_31_CH_pockel_100kHz.run4.afterTimingfix2_training.dat.compressed.build.hdf5`

## Recommended next real-data runs
- run `01_11`, `02_54`, and `03_43`
- for each window: `slot6`, `slots5-7`, `slots4-8`

## Included files
- `BELL_FIRSTPRINCIPLES_SCORECARD_v1_NONREAL_FIXTURE.csv`
- `BELL_FIRSTPRINCIPLES_SCORECARD_v1_NONREAL_FIXTURE.md`
- `bell_entanglement_selected_files_20260309.zip`
- `bell_eval_nonreal_fixture_v1_state_audit.json`
- `bell_eval_nonreal_fixture_v1_summary.json`
- `bell_eval_nonreal_fixture_v1_telemetry.json`
- `bell_eval_raw_fixture_v2_state_audit.json`
- `bell_eval_raw_fixture_v2_summary.json`
- `bell_eval_raw_fixture_v2_telemetry.json`
- `bell_firstprinciples_raw_data_hook_note_v2_DROPIN.md`
- `bell_firstprinciples_realdata_hook_note_v1_DROPIN.md`
- `bell_firstprinciples_scorecard_v1_DROPIN.py`
- `bell_observed_nonreal_fixture_v1.json`
- `bell_params_locked_v1_adapter_default_DROPIN.json`
- `chsh_vs_j_microphysics_note_v1_DROPIN.md`
- `entanglement_dynamic_hook_audit_v1_DROPIN.md`
- `entanglement_dynamic_timing_hook_audit_v2_DROPIN.md`
- `entanglement_fullreset_dynamic_timing_spec_v2_DROPIN.md`
- `entanglement_fullreset_example_out_v2.json`
- `entanglement_fullreset_locked_params_template_v1_DROPIN.json`
- `entanglement_fullreset_locked_params_template_v2_DROPIN.json`
- `entanglement_fullreset_microphysics_spec_v1_DROPIN.md`
- `entanglement_fullreset_run_ctx_example_v2.json`
- `entanglement_fullreset_runner_v1_DROPIN.py`
- `entanglement_fullreset_runner_v2_DROPIN.py`
- `entanglement_fullreset_unified_hook_check_v1_DROPIN.md`
- `entanglement_microphysics_blueprint_v3_DROPIN.md`
- `entanglement_sector_adapter_compare_vs_standalone_v1.json`
- `entanglement_sector_adapter_example_out_v1.json`
- `entanglement_sector_adapter_v1_DROPIN.py`
- `nist_ch_data_observed_builder_v1_DROPIN.py`
- `nist_ch_data_observed_builder_v2_DROPIN.py`
- `nist_raw_fixture_csv_vs_h5_compare_v2.json`
- `nist_raw_fixture_events_slots4_8_from_h5_observed_v2.json`
- `nist_raw_fixture_events_slots4_8_observed_v2.json`
- `nist_raw_fixture_events_v1.csv`
- `nist_raw_fixture_events_v1.h5`
- `run_bell_first_principles_eval_v1_DROPIN.py`
- `run_bell_first_principles_eval_v2_DROPIN.py`
- `unified_gksl.py`
- `unified_gksl_v2_dimension_agnostic_core_v1_DROPIN.py`
- `unified_gksl_v2_dimension_agnostic_design_v1_DROPIN.md`
- `unified_gksl_v2_smoke_test_out_v1.json`
