# NOvA_dis_RHC term decomposition audit (2026-03-24)

## Reference

Exact-history low-res after antineutrino matter-sign fix:

- `baseline exact-history = +94.59597896179962`

## Ablations

### 1. Remove exact `H_geo`

- file: `NOvA_dis_RHC_no_hgeo.json`
- result: `+94.41835863231312`
- shift from baseline: `-0.17762032948650`

Interpretation:
- `H_geo` is not the main source of the large anomaly.

### 2. Replace exact-history by bridge GKSL path

- file: `NOvA_dis_RHC_bridge_gksl_audit.json`
- result: `+74.43152709507777`
- shift from exact-history baseline: `-20.16445186672185`

Interpretation:
- raw-history contributes a real extra gain of about `+20.16`, but the channel is already strongly anomalous before that.

### 3. Remove connection on bridge GKSL path

- file: `NOvA_dis_RHC_bridge_gksl_no_connection.json`
- result: `+74.43019212001272`
- shift from bridge GKSL baseline: `-0.00133497506505`

Interpretation:
- connection is negligible here.

### 4. Remove bridge decoherence on bridge GKSL path

- file: `NOvA_dis_RHC_bridge_gksl_no_decoherence.json`
- result: `+74.43152709507778`
- shift from bridge GKSL baseline: effectively `0.0`

Interpretation:
- bridge-provided decoherence rates are negligible here.

## Final diagnosis

The large `NOvA_dis_RHC` improvement is **not** mainly carried by:

- exact `H_geo`
- bridge connection
- bridge decoherence rates

It is also **not only** a raw-history effect.

What remains is:

1. the geometry/profile-driven substrate closure itself already gives a very large disappearance suppression on the GKSL path;
2. the exact raw-history branch adds another `~+20` on top of that.

So the deepest current suspect is not the explicit exact-bridge term family alone, but the broader weak closure mapping for this antineutrino disappearance channel:

- `clean_observable_profile_and_bridge_for_geometry(...)`
- `clean_config_from_profile(...)`
- the resulting substrate/drive/order parameters entering the running weak core.
