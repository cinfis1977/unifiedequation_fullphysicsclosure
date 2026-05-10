# Bell raw-data hook note v2

## What is new

`nist_ch_data_observed_builder_v2_DROPIN.py` can now build the canonical observed Bell summary from:

- direct-count JSON/CSV payloads,
- raw event-table CSV files,
- raw HDF5 files that expose either:
  - a structured event dataset, or
  - separate 1D datasets for settings/outcomes/slot(/valid).

`run_bell_first_principles_eval_v2_DROPIN.py` can consume those raw inputs directly.

## What it still does **not** do

- It does **not** reconstruct Bell events from detector waveforms or analog traces.
- It does **not** infer settings/outcomes from timestamps alone.
- It does **not** fit or tune parameters to match observed Bell counts.

## Supported raw-event semantics

Each usable raw trial row must expose enough information to determine:

- Alice setting
- Bob setting
- Alice plus/click vs no-click
- Bob plus/click vs no-click
- slot/bin index
- optional validity flag

Setting normalization is inferred per file:

- native `[0,1]` is kept as-is,
- legacy `[1,2]` is mapped to `[0,1]`.

## Window logic

Supported Bell windows:

- `slot6`
- `slots5-7`
- `slots4-8`

The builder computes:

- `N_pp_ab`
- `N_p0_abp`
- `N_0p_apb`
- `N_pp_apbp`
- setting trial counts for `00, 01, 10, 11`
- `J_observed`

## Honesty boundary

This is a **raw event-table builder**, not a low-level detector reconstruction pipeline. To validate it on the true NIST branch, the actual build/HDF5 files must be run through this builder and the resulting `J_observed` must be checked against the known paper-facing data-side branch.