# Shared Aux v2 Common Scan ExactTransport 2026-03-16

This note records the shared one-shot structural calibration after promoting the
strong paper-run path to

- `bridge_mode = "exact_transport_v1_operator"`

The weak side is unchanged from the earlier shared auxiliary scan. The strong
side is remeasured with the exact transport bridge at the same common scales.

## Scan rule

Maximize

$$
\text{combined total}
=
\text{weak total}
+
\text{strong total}
$$

using the same common `aux_v2_scale` in both sectors.

## Low-resolution scan

- `aux_v2_scale = 0.0`
  - weak total `= -0.341623`
  - strong total `= +1.4302969981329172`
  - combined total `= +1.0886739981329172`
- `aux_v2_scale = 0.5`
  - weak total `= +0.478377`
  - strong total `= +1.5900856307778214`
  - combined total `= +2.068462630777821`
- `aux_v2_scale = 1.0`
  - weak total `= +2.653377`
  - strong total `= +1.746184965792054`
  - combined total `= +4.399561965792054`
- `aux_v2_scale = 1.5`
  - weak total `= +5.323377`
  - strong total `= +1.8892545499054449`
  - combined total `= +7.212631549905445`

## Frozen point

Best common point:

- `aux_v2_scale = 1.5`

Frozen remeasure:

- weak medium total `= +5.175377`
- strong total `= +1.8892545499054449`
- combined total `= +7.064631549905445`

## Reading

At this point:

- weak remains strongly positive,
- strong is now positive on the more faithful exact transport bridge,
- and the shared structural calibration remains positive after promoting the
  strong side away from the less faithful exact-operator default.
