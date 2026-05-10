# Bell Layer Erosion Budget v1

- rows: 9
- sign-matched at baseline: 3/9
- positivity_lost_after[detector]: 5
- positivity_lost_after[dissipation]: 1
- positivity_lost_after[none]: 3

| run | window | phase_mode | J_source_only | J_plus_evolution | J_plus_dissipation | J_baseline | d_evolution | d_dissipation | d_detector | positivity_lost_after | largest_negative_layer | baseline_sign_match |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| 01_11 | slot6 | surrogate_from_ch_margin_and_slot_moments | 0.00424121799735476 | 0.00477077557738167 | 0.000833544502725007 | -0.0027365471052072 | 0.000529557580026914 | -0.00393723107465666 | -0.00357009160793221 | detector | dissipation | False |
| 01_11 | slots4-8 | surrogate_from_ch_margin_and_slot_moments | 0.00398704722142239 | 0.00395875812275911 | 0.000465883757006667 | -0.00280280264047216 | -2.82890986632815e-05 | -0.00349287436575244 | -0.00326868639747883 | detector | dissipation | False |
| 01_11 | slots5-7 | surrogate_from_ch_margin_and_slot_moments | 0.00446987319340306 | 0.0044669654046385 | 0.000632221811458839 | -0.00303547408729382 | -2.90778876456659e-06 | -0.00383474359317966 | -0.00366769589875266 | detector | dissipation | False |
| 02_54 | slot6 | surrogate_from_ch_margin_and_slot_moments | 0.0012999049553816 | 0.00150426005221487 | 2.90669634236767e-05 | -0.00105154162134262 | 0.000204355096833276 | -0.0014751930887912 | -0.0010806085847663 | detector | dissipation | False |
| 02_54 | slots4-8 | surrogate_from_ch_margin_and_slot_moments | 0.00292661421212782 | 0.00291613926126636 | 0.000187014249694448 | -0.00221196360939163 | -1.04749508614624e-05 | -0.00272912501157191 | -0.00239897785908608 | detector | dissipation | False |
| 02_54 | slots5-7 | surrogate_from_ch_margin_and_slot_moments | 0.0017377897678126 | 0.00176372824786687 | -5.53067385268211e-06 | -0.00142262731259858 | 2.59384800542729e-05 | -0.00176925892171956 | -0.0014170966387459 | dissipation | dissipation | False |
| 03_43 | slot6 | hdf5_phase_arrays | 0.0425432855275755 | 0.0528802363648841 | 0.0441718727682133 | 0.00393886981853704 | 0.0103369508373086 | -0.00870836359667083 | -0.0402330029496762 | none | detector | True |
| 03_43 | slots4-8 | hdf5_phase_arrays | 0.0425704609918641 | 0.0523755641884769 | 0.0436673412423032 | 0.00358484878653337 | 0.00980510319661282 | -0.00870822294617367 | -0.0400824924557699 | none | detector | True |
| 03_43 | slots5-7 | hdf5_phase_arrays | 0.0423381056541312 | 0.0523647369309657 | 0.0436762535831153 | 0.00375748396459057 | 0.0100266312768345 | -0.00868848334785031 | -0.0399187696185248 | none | detector | True |
