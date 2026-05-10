# Weak Route-Free Enlarged CP Dynamics - 2026-05-08

## Current Label

Route-free enlarged auxiliary CP boundary candidate.

Full physics closure: no.

Benchmark result: none.

## Targeted Open Circle

The targeted open circle is the failure of the direct non-autonomous correction
patch as a CP dissipator.

Since the correction object is non-Hermitian and not block-positive, a
theorem-level path should move to an enlarged CP state rather than forcing the
correction into a reduced local Kossakowski coefficient.

## Structural Candidate

Files added:

- `weak_route_free_enlarged_cp_dynamics_v1.py`
- `tmp_route_free_enlarged_cp_dynamics_probe.py`

The enlarged Hilbert space is:

```text
H_total = H_flavor tensor H_aux
dim(H_flavor) = 3
dim(H_aux) = 1 + dim(Q_lift) = 11
dim(H_total) = 33
```

The auxiliary sector uses the contractive Q realization:

```text
A_tilde + A_tilde^dagger = -D
D >= 0
```

with:

```text
H_aux = (i/2)(A_tilde - A_tilde^dagger)
D = sum_r c_r c_r^dagger
```

The joint Hamiltonian candidate is:

```text
H_joint =
  H_system tensor I_aux
  + I_system tensor H_aux
  + H_int
```

with port interaction:

```text
H_int = sum_i L_i tensor a_i^dagger + L_i^dagger tensor a_i
```

where `L_i` are directed flavor edge operators and `a_i` is built from the
route-free force-output port row for the same operator.

Because the finite auxiliary density is normalized as:

```text
rho_aux = S_tilde / Tr(S_tilde)
```

the force-output port is scaled by the model-derived covariance amplitude:

```text
g_cov = sqrt(Tr(S_tilde))
```

This is documented and verified in:

- `WEAK_ROUTE_FREE_AUXILIARY_CORRELATION_REPRODUCTION_2026-05-08.md`

The collapse operators are:

```text
I_system tensor C_r
```

where `C_r` are the auxiliary damping collapse operators from the route-free
contractive Q dilation.

This is a local enlarged GKSL boundary candidate. It is not yet proven to
reproduce the full non-autonomous reduced exact-history kernel after tracing the
auxiliary sector.

## Probe

Output:

- `out/weak_batch17_eval_20260401/route_free_enlarged_cp_dynamics_probe.json`

The probe uses an exact finite-step Liouvillian exponential on the joint
`33 x 33` density matrix.

### Appearance

```text
auxiliary dim = 11
joint dim = 33
collapse count = 10
H_joint Hermiticity error = 0.0
H_interaction norm = 0.24700749289753418
covariance port scale = 458.2469020470608
auxiliary density trace = 1.0
auxiliary density min eig = 0.0
joint final trace error = 6.661338147750939e-16
joint min eig = -8.821230261528541e-16
reduced trace = 0.9999999999999989
reduced min eig = 1.272330040404276e-14
```

### Disappearance

```text
auxiliary dim = 11
joint dim = 33
collapse count = 10
H_joint Hermiticity error = 0.0
H_interaction norm = 0.27726701957219785
covariance port scale = 458.2469020470608
auxiliary density trace = 1.0
auxiliary density min eig = 0.0
joint final trace error = 3.3306690738754696e-16
joint min eig = -1.2334746337325366e-15
reduced trace = 0.9999999999999998
reduced min eig = 4.124985603129753e-06
```

The small negative joint eigenvalues are numerical roundoff around machine
precision.

## Interpretation

The enlarged dynamics is CP/TP at the local GKSL boundary:

- the joint Hamiltonian is Hermitian
- collapse operators are explicit
- the Liouvillian is GKSL form
- exact finite-step evolution preserves trace and positivity up to numerical
  roundoff
- the reduced system state remains trace-preserving and positive in the probe

This is a better theorem direction than inserting the non-autonomous correction
into a reduced local CP coefficient.

However, full physics closure is still absent.

The current finite single-excitation auxiliary density encodes the physical
covariance direction after trace normalization. The physical covariance
intensity is represented by the derived port scale `sqrt(Tr(S_tilde))`.

The local force-noise reproduction is verified in
`WEAK_ROUTE_FREE_AUXILIARY_CORRELATION_REPRODUCTION_2026-05-08.md`. The remaining
open issue is not local force-noise reproduction; it is the full non-autonomous
trace-out theorem including the covariance-trace gauge, response, and correction
terms.

The path-level finite auxiliary diagnostic is documented in:

- `WEAK_ROUTE_FREE_NONAUTONOMOUS_AUXILIARY_REPRODUCTION_2026-05-08.md`

It shows that a normalized finite auxiliary requires a trace-gauge cocycle
derived from `Tr(S_tilde)` to reproduce non-autonomous force-noise exactly.

The trace-gauge connection is documented in:

- `WEAK_ROUTE_FREE_TRACE_GAUGE_CONNECTION_2026-05-08.md`

It closes the path-level force-noise normalization mismatch for the finite
auxiliary representation.

The moving contractive-coordinate metric gauge is documented in:

- `WEAK_ROUTE_FREE_METRIC_GAUGE_EQUIVALENCE_2026-05-08.md`

It shows that the path-level contractive auxiliary generator must include
`G_P = d(P^{1/2})/dL P^{-1/2}` to remain equivalent to the original Q-sector
path.

The direct GKSL/passivity test of `A_tilde + G_P` is documented in:

- `WEAK_ROUTE_FREE_GAUGED_AUXILIARY_GKSL_OBSTRUCTION_2026-05-08.md`

It shows that direct insertion of the metric-gauge corrected generator as a
passive GKSL auxiliary fails. A moving-frame CP dilation is still required.

## Closure Separation

Core math closure:

- Advanced, not complete.
- A model-derived enlarged GKSL boundary now exists.
- The reduced exact-history reproduction theorem remains open.

Operational observable closure:

- Not complete.
- No production weak bridge was changed.

Benchmark result:

- None.
- No benchmark was run or interpreted.

## Remaining Open Circles

1. Derive a moving-frame CP dilation for the metric-gauge connection.
2. Build the full non-autonomous enlarged CP runtime along the substrate path
   with trace-gauge and CP-compatible metric-gauge handling.
3. Prove that tracing the auxiliary sector reproduces the non-autonomous
   response/noise relation, including correction terms.
4. Check whether any higher-order statistics require a Gaussian/thermal
   auxiliary dilation beyond the verified local two-point force-noise kernel.
4. Only after theorem-level runtime closure, integrate into production weak
   bridge and benchmark as validation or falsification.

## Verdict

Current label: route-free enlarged auxiliary CP boundary candidate.

Full physics closure: no.

Targeted open circle: avoid invalid reduced correction patch by moving to an
enlarged CP dynamics.

What was actually done: added a model-derived joint GKSL boundary using the
contractive Q auxiliary Hamiltonian, auxiliary damping collapse operators, and
force-output port interaction; verified local finite-step trace and positivity
diagnostics.

Legacy/heuristic residue: no benchmark constants, scalar gates, clipping,
synthetic suppressors, route tables, or fitted covariance scales were
introduced. The normalized finite auxiliary density is a declared limitation,
not a claimed exact covariance theorem.

Does this directly serve closure: yes, because it moves the non-autonomous
correction problem from invalid reduced local patching toward a CP enlarged
state construction.

Benchmark relevance: none.
