# Bell Layer Erosion Budget v1

- rows: 3
- sign-matched at baseline: 1/3
- positivity_lost_after[detector]: 2
- positivity_lost_after[none]: 1

| run | window | phase_mode | J_source_only | J_plus_evolution | J_plus_dissipation | J_baseline | d_evolution | d_dissipation | d_detector | positivity_lost_after | largest_negative_layer | baseline_sign_match |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| 01_11 | slots4-8 | surrogate_from_ch_margin_and_slot_moments | 0.00398704722142239 | 0.00395875812275911 | 0.000465883757006667 | -0.00280280264047216 | -2.82890986632815e-05 | -0.00349287436575244 | -0.00326868639747883 | detector | dissipation | False |
| 02_54 | slots4-8 | surrogate_from_ch_margin_and_slot_moments | 0.00292661421212782 | 0.00291613926126636 | 0.000187014249694448 | -0.00221196360939163 | -1.04749508614624e-05 | -0.00272912501157191 | -0.00239897785908608 | detector | dissipation | False |
| 03_43 | slots4-8 | hdf5_phase_arrays | 0.0425704609918641 | 0.0523755641884769 | 0.0436673412423032 | 0.00358484878653337 | 0.00980510319661282 | -0.00870822294617367 | -0.0400824924557699 | none | detector | True |
