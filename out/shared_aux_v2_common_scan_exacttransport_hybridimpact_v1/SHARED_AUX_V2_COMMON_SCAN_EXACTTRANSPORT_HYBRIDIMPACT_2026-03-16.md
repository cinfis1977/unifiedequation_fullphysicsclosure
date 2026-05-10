# Shared Aux v2 Common Scan ExactTransport HybridImpact 2026-03-16

This note records the shared one-shot structural calibration after the strong
side was promoted to the exact transport bridge with the current hybrid
explicit-support impact map.

The weak side is unchanged. The strong side is remeasured with:

- `bridge_mode = "exact_transport_v1_operator"`
- explicit local-support impact map
- global exact coherent factor `A_str * operator_factor`

## Low-resolution scan

- `aux_v2_scale = 0.0`
  - weak total `= -0.341623`
  - strong total `= +1.6362348692564405`
  - combined total `= +1.2946118692564404`
- `aux_v2_scale = 0.5`
  - weak total `= +0.478377`
  - strong total `= +1.793121429271423`
  - combined total `= +2.271498429271423`
- `aux_v2_scale = 1.0`
  - weak total `= +2.653377`
  - strong total `= +1.9460544535713779`
  - combined total `= +4.599431453571378`
- `aux_v2_scale = 1.5`
  - weak total `= +5.323377`
  - strong total `= +2.0856726819583856`
  - combined total `= +7.409049681958386`

## Frozen point

Best common point:

- `aux_v2_scale = 1.5`

Frozen remeasure:

- weak medium total `= +5.175377`
- strong total `= +2.0856726819583856`
- combined total `= +7.261049681958386`

## Reading

The strong side remains benchmark-positive after making the impact projection
more literal than before. A fully local complex impact map was tested but
rejected because it broke `rho`; the current hybrid explicit-support map is the
best stable exact-transport realization so far.
