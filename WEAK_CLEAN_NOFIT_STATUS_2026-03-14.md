## Weak Clean No-Fit Status

This note separates the clean no-fit weak path from the later data-conditioned branch-engineered path.

### Clean no-fit files

- `weak_clean_physical_topology_v1.py`
- `weak_clean_observable_engine_v1.py`
- `weak_clean_math_hook_v1.py`
- `weak_clean_pack_runner_v1.py`

These files:

- do not read data-derived observable profiles
- do not use channel-specific patch logic learned from scorer outcomes
- build observables from fixed physical topology assumptions plus channel geometry only
- use data only at the final falsification stage

### Branch-engineered files

- `weak_substrate_observable_engine_v1.py`
- `build_weak_observable_profile_from_pack_v2.py`
- `build_weak_observable_profile_from_pack_v3.py`
- `weak_observable_profile_from_pack_v3*.json`
- `weak_closure_native_pack_runner_v2.py`

These remain useful for diagnostics, but they are not clean no-fit evidence.

### Current clean falsification result

Using:

- `weak_clean_pack_runner_v1.py`
- `nova_channels_official_merged_explicit_v1.json`
- `minos_channels_explicit_noosc_v1.json`
- real `t2k_penalty_cli.py`
- real `t2k_frequentist_profiles.json`

Observed:

- `dchi2_NOvA = -6.151`
- `dchi2_MINOS = +52.281`
- `T2K penalty = 0.392623`
- `TOTAL SCORE = 45.737377`

Interpretation:

- clean no-fit weak path is not dead
- it beats SM overall in this scorer
- but official NOvA still prefers SM
- therefore clean dynamic full-physics weak closure is still open

### Strict conclusion

The clean no-fit weak path is now separated from the branch-engineered path.
Any future progress claim must specify which path produced it.
