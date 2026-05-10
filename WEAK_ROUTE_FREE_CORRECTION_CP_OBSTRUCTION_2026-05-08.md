# Weak Route-Free Correction CP Obstruction - 2026-05-08

## Current Label

Route-free non-autonomous correction CP-obstruction diagnostic.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is whether the non-autonomous FDT correction term can
be inserted directly into the local CP channel.

The non-autonomous FDT extension showed:

```text
partial_s N(L,s) = R(L,s) + Q_corr(L,s)
```

and the correction is not small. Therefore the next question was whether
`Q_corr` can be interpreted as a CP Kossakowski/memory coefficient.

## Diagnostic

Files added:

- `weak_route_free_correction_cp_obstruction_v1.py`
- `tmp_route_free_correction_cp_obstruction_probe.py`

Output:

- `out/weak_batch17_eval_20260401/route_free_correction_cp_obstruction_probe.json`

The probe checks Hermiticity and block-Toeplitz positivity of the correction
history.

### Appearance

At the finest diagnostic grid:

```text
dL = 0.015625
correction lag0 min eig = -1.2043171170337038e-07
correction lag0 non-Hermiticity = 3.4660572259458917e-06
correction block min eig = -8.845228936515151e-05
correction block non-Hermiticity = 3.9213961095151576e-05
correction / response = 7.150516062219481
```

### Disappearance

At the finest diagnostic grid:

```text
dL = 0.015625
correction lag0 min eig = -4.7199570053644906e-07
correction lag0 non-Hermiticity = 4.839425987193082e-06
correction block min eig = -0.00011872156482606995
correction block non-Hermiticity = 5.47518549215141e-05
correction / response = 9.131949848278326
```

## Interpretation

The correction object is not a CP coefficient:

- it is not Hermitian
- its block-Toeplitz form is not positive
- it is larger than the response norm in the diagnostic path

Therefore the correction must not be patched into the local CP dissipator. Doing
so would repeat the earlier response-as-dissipator error in a different form.

## Closure Separation

Core math closure:

- Advanced, not complete.
- The local correction-patch path is structurally rejected.

Operational observable closure:

- Not complete.
- No production weak bridge was changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Use an enlarged auxiliary CP dynamics, or derive a different theorem-level
   decomposition where the correction enters without violating CP.
2. Prove that the selected enlarged dynamics reproduces the required
   non-autonomous response/noise relation after tracing the auxiliary sector.
3. Only then integrate into production weak runtime and benchmark as validation
   or falsification.

## Verdict

Current label: route-free correction CP-obstruction diagnostic.

Full physics closure: no.

Targeted open circle: whether non-autonomous correction can be used as local CP
coefficient.

What was actually done: tested the correction coefficient for Hermiticity and
block-Toeplitz positivity and found it fails both.

Legacy/heuristic residue: no benchmark constants, scalar gates, clipping,
synthetic suppressors, or route tables were introduced.

Does this directly serve closure: yes, because it prevents an invalid local
correction patch from entering the active theorem path.

Benchmark relevance: none.
