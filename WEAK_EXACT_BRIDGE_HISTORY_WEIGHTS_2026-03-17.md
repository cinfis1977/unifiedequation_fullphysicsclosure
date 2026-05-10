# Weak Exact-Bridge History Weights 2026-03-17

## Scope

This note records the step in which the running weak history-operator path was
lifted from spectrum-reconstructed history weights to exact-bridge direct
sampled history weights.

The updated file is:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

The existing running core already knew how to consume:

- `exact_bridge.memory_kernel_history(...)`

and this step makes that method real on the weak exact bridge.

## What changed

Previously the current weak history-operator path did this:

- exact bridge produced a finite multipole spectrum,
- the core resolved that spectrum,
- then discrete history weights were reconstructed from that resolved spectrum.

That is no longer the only running path.

The exact bridge now exports:

- `memory_kernel_history(L, x, dL, max_lags)`

directly.

So the current running history-operator path can now consume direct sampled
history weights from the exact bridge itself rather than only rebuilding them
from the intermediate finite multipole spectrum.

## What this closes

This closes the following sub-circle:

`The current weak history-operator path should support direct exact-bridge sampled history weights, not only history weights reconstructed downstream from the bridge multipole spectrum.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the fully general exact non-Markovian kernel/history operator of the uploaded model.`

The current closure is:

- exact-bridge direct sampled history weights exist,
- the running core can consume them,
- but the kernel is still represented through the current bridge-resolved
  finite memory structure rather than a fully general exact uploaded
  history operator.

## Validation

### Compile

- `python -m py_compile weak_clean_exact_bridge_v1.py weak_full_closure_core_v1_DROPIN.py weak_clean_math_hook_v1.py` passed.

### Direct history-weight check

At a representative MINOS disappearance bridge point:

- `g3_inst_diff = 0.0`
- `g8_inst_diff = 0.0`
- `w3_diff = 0.0`
- `w8_diff = 0.0`

relative to the earlier spectrum-reconstructed history path.

In the same checked point:

- `nonzero_w3 = 0`
- `nonzero_w8 = 0`

So the current benchmark regime still sits in the short-memory resolved limit,
but the running path now reaches that limit through the exact bridge’s direct
sampled history weights.

### End-to-end weak sanity

Low-resolution direct MINOS strict-cycle sanity remained positive:

- `pack = minos_channels_explicit_noosc_v1.json`
- `steps = 6`
- `true_energy_substeps = 1`
- observed:
  - `dchi2 = +0.033`

This completed in about `701 s`.

## Updated honesty boundary

Correct statement:

`Weak now has a running exact-bridge direct sampled history-weight path on top of the current non-Markovian closure classes.`

Still incorrect statement:

`Weak now has the fully general exact non-Markovian kernel/history operator of the uploaded model.`
