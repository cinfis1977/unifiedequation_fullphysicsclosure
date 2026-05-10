# Weak Foundational Form Validation

## Scope

This report does not ask whether the weak code runs or whether the benchmark passes.
It asks whether the current strict-cycle weak mathematics is internally consistent, nontrivial as a reduction, and sufficient to count as a fully closed physical form.

## Headline

- Internal consistency: `pass`
- Foundational-form nontriviality: `pass`
- Full physical structure closed: `no`

## Core Finding

The current weak strict-cycle math is internally well-formed and the weak projector is now nontrivial in code.
The weak `top-3` subspace is selected from a larger microscopic edge transport space, and a genuine `lambda_3/lambda_4` selector gap is present in the tested channels.

## Assumption Checks

### Internally consistent

- Schur-complement coherence matrices are positive-semidefinite in the tested channels.
- `H_geo` is Hermitian and traceless in the tested channels.
- The moving-basis connection is Hermitian and traceless in the tested channels.
- `gamma_3, gamma_8` remain nonnegative in the tested channels.

### Foundationally weak / still open

- `P_w` is now a genuine reduction in code, because `edge_dim > 3` and the selected weak projector is no longer the full edge space.
- The route family is richer than the final weak sector and includes additional candidate transport channels beyond the selected weak triad.
- The remaining foundational risk is no longer vacuity of `P_w`; it is whether this enlarged transport family is itself the unique or necessary microscopic choice.

## Channel Results

### NOvA_app_FHC

- type: `appearance`
- reference energy: `10.5 GeV`
- weak_dim/edge_dim/env_dim: `3/6/6`
- route modes: `6` -> `edge_coherent, edge_shear, mixed_bridge, relay_loop, bulk_return, lock_memory`
- top-3 projector nontrivial: `True`
- selector gap available: `True`
- selector gap(3,4): `3.918975e+01`
- Schur PSD: `True` (min eval `5.153125e+03`)
- H_geo Hermiticity residual: `0.000e+00`
- Connection Hermiticity residual: `0.000e+00`
- gamma3/gamma8: `8.867197e-29`, `1.592719e-36`

### NOvA_dis_FHC

- type: `disappearance`
- reference energy: `1.63336 GeV`
- weak_dim/edge_dim/env_dim: `3/6/6`
- route modes: `6` -> `edge_coherent, edge_shear, mixed_bridge, relay_loop, bulk_return, lock_memory`
- top-3 projector nontrivial: `True`
- selector gap available: `True`
- selector gap(3,4): `9.206059e-01`
- Schur PSD: `True` (min eval `1.851369e+00`)
- H_geo Hermiticity residual: `0.000e+00`
- Connection Hermiticity residual: `0.000e+00`
- gamma3/gamma8: `2.497734e-17`, `2.954015e-20`

### MINOS_dis_FHC

- type: `disappearance`
- reference energy: `1.48212 GeV`
- weak_dim/edge_dim/env_dim: `3/6/6`
- route modes: `6` -> `edge_coherent, edge_shear, mixed_bridge, relay_loop, bulk_return, lock_memory`
- top-3 projector nontrivial: `True`
- selector gap available: `True`
- selector gap(3,4): `3.960500e-01`
- Schur PSD: `True` (min eval `8.003452e-01`)
- H_geo Hermiticity residual: `0.000e+00`
- Connection Hermiticity residual: `0.000e+00`
- gamma3/gamma8: `1.594889e-17`, `6.456327e-23`

### T2K_app_FHC

- type: `appearance`
- reference energy: `0.6 GeV`
- weak_dim/edge_dim/env_dim: `3/6/6`
- route modes: `6` -> `edge_coherent, edge_shear, mixed_bridge, relay_loop, bulk_return, lock_memory`
- top-3 projector nontrivial: `True`
- selector gap available: `True`
- selector gap(3,4): `1.082903e-04`
- Schur PSD: `True` (min eval `3.957201e-02`)
- H_geo Hermiticity residual: `0.000e+00`
- Connection Hermiticity residual: `0.000e+00`
- gamma3/gamma8: `3.300188e-19`, `0.000000e+00`

### T2K_dis_FHC

- type: `disappearance`
- reference energy: `0.594865 GeV`
- weak_dim/edge_dim/env_dim: `3/6/6`
- route modes: `6` -> `edge_coherent, edge_shear, mixed_bridge, relay_loop, bulk_return, lock_memory`
- top-3 projector nontrivial: `True`
- selector gap available: `True`
- selector gap(3,4): `2.703509e-04`
- Schur PSD: `True` (min eval `5.504210e-04`)
- H_geo Hermiticity residual: `0.000e+00`
- Connection Hermiticity residual: `0.000e+00`
- gamma3/gamma8: `3.476405e-19`, `1.815348e-24`

## Verdict

The current weak math is no longer a vague scaffold. It is a mathematically explicit operational closure candidate.
Its weak-subspace extraction is now nontrivial in code, but foundational necessity is still open because the enlarged microscopic transport family is still a model choice rather than a theorem-level derivation.
