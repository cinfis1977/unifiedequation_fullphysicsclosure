# NOvA_dis_RHC exact-history audit (2026-03-24)

## Result

- channel: `NOvA_dis_RHC`
- exact-history low-res after antineutrino matter-sign fix:
  - `chi_sm = 193.664744972334`
  - `chi_geo = 99.06876601053439`
  - `dchi2 = +94.59597896179963`

## Important conclusion

A real antineutrino matter-sign bug existed in the weak core and was fixed, but it does **not** explain the large `+94.6` improvement.

- before fix: `+94.63899449527489`
- after fix: `+94.59597896179963`
- net shift: about `-0.04301553347527`

So the main anomaly is deeper than the simple antineutrino matter-sign omission.

## Dominant positive bins

The large positive score is produced mainly by the oscillation-minimum region where GEO suppresses disappearance much more strongly than SM.

Top bin contributions:

- `E = 2.125 GeV`: `dchi2_bin = +29.0149`
  - `pred_sm = 69.87`
  - `pred_geo = 39.53`
  - `obs = 11`
  - `p_sm = 0.6909`
  - `p_geo = 0.3904`
- `E = 0.875 GeV`: `dchi2_bin = +14.9427`
- `E = 2.375 GeV`: `dchi2_bin = +13.9334`
- `E = 1.95 GeV`: `dchi2_bin = +11.5191`
- `E = 1.85 GeV`: `dchi2_bin = +10.4808`
- `E = 2.625 GeV`: `dchi2_bin = +8.9707`

## Dominant negative bins

There are also bins where GEO over-suppresses and hurts the fit:

- `E = 4.5 GeV`: `dchi2_bin = -10.2423`
- `E = 0.375 GeV`: `dchi2_bin = -3.2558`
- `E = 3.25 GeV`: `dchi2_bin = -2.4433`

## Current diagnosis

The exact-history branch is driving a very strong survival suppression in `NOvA_dis_RHC`, especially around `1.85?2.625 GeV`. That behavior is the real source of the large channel gain.

This may still be physics, but given the previous validated weak paths had `NOvA_dis_RHC` near `O(10^-1)` rather than `O(10^2)`, this exact-history channel should remain under audit rather than being treated as benchmark-final.
