# Weak Strict Return Analytic Differential 2026-03-16

## Scope

This note records the step in which the remaining numerical differential inside
the strict disappearance return selector was removed from the running weak
response path.

The target object was

$$
\Pi_{\mathrm{ret}}^{\mathrm{strict}}(L,E),
$$

which had still been differentiated numerically even after the raw-kernel and
self-energy differentials had already become analytic.

## What changed

In [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py):

- the phase-space generator differential was added,
- the one-cycle edge transfer amplitude differential was added,
- the strict return selector differential was added,
- the disappearance response path now uses

$$
d\Pi_{\mathrm{ret}}^{\mathrm{strict}}
$$

analytically instead of centered finite-difference on shifted selectors.

The return-selector chain is now:

1. analytic raw-kernel differential
2. analytic phase-space generator differential
3. analytic one-cycle transfer differential
4. analytic strict return-selector differential
5. analytic reduced disappearance response differential

## Technical honesty boundary

This is analytic only within the current structured transport engine.

It is **not** yet:

- a literal symbolic Hessian of the uploaded full `H_sub`,
- an exact non-Markovian numerical propagator,
- experiment-native MINOS external closure.

## Validation

### Differential agreement

The new analytic

$$
d\Pi_{\mathrm{ret}}^{\mathrm{strict}}
$$

was checked against centered finite-difference of the strict return selector.

Observed agreement at a representative disappearance point:

- `delta`: relative error `7.78e-08`
- `lambda`: relative error `1.42e-09`
- `omega_even`: relative error `2.60e-07`
- `omega_odd`: relative error `3.65e-07`
- `phi_gate`: relative error `1.41e-07`

Absolute discrepancies are all `O(10^-9)` or below.

### Weak benchmark sanity

The current weak benchmark behavior remained unchanged:

- MINOS direct strict-cycle check: `dchi2 = +0.036`
- NOvA low-resolution strict-cycle sanity: `dchi2_NOvA = +5.685`

So this closure step did not break the current weak path.

## Updated weak truth after this step

Correct statement:

`The strict cycle-return differential is now analytic inside the current
structured weak engine.`

Still incorrect statement:

`Weak is now fully literal end-to-end with respect to the uploaded full
substrate Hamiltonian.`
