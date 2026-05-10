## Weak open-circle progress, 2026-03-18

This note records the concrete weak-side sub-circles closed on 2026-03-18.

### 1. Relay-pair differential literalization bug was real and is now closed

The direct-symbolic weak full-graph differential path had a real bug:

- the relay-pair `K` diagonal was present in the source-resolved and
  primitive-source differential builders,
- but the full direct-symbolic differential generator itself was still missing
  the `lock`-dependent relay-pair diagonal term.

That mismatch produced a visible full-vs-primitive differential error:

- before the fix:
  - `diff_full_vs_primitive_K_full = 0.05`
  - `diff_relay_diag_full_vs_primitive = 0.05`

After the fix:

- `diff_full_vs_source_K_full = 6.78e-21`
- `diff_full_vs_primitive_K_full = 6.78e-21`
- `diff_relay_diag_full_vs_primitive = 0.0`
- `diff_relay_Gamma_full_vs_primitive = 0.0`
- `diff_relay_B_full_vs_primitive = 0.0`

So this was not just another cosmetic literalization step. A real differential
sub-circle was open and is now closed.

### 2. Weak non-Markovian history is now carried in an exact component matrix path

The running weak core no longer stops at:

- scalar exponential memory,
- finite multipole scalar memory, or
- diagonalized operator-history modes only.

A new exact bridge component history path now exists:

- bridge method:
  - `memory_operator_matrix_history(...)`
- core density mode:
  - `non_markovian_matrix_history`

This path keeps the raw weak memory content in the fixed `(\lambda_3,\lambda_8)`
operator basis and carries the mixed `D38` cross dissipator explicitly.

Bridge-level moment audit:

- `matrix_history_C_diff = 2.79e-19`
- `matrix_history_tau_diff = 1.27e-17`

So the matrix-history branch reconstructs the extracted weak memory moments at
machine precision.

The clean weak hook default is now:

- `density_mode = "non_markovian_matrix_history"`

Current representative weak regime is still short-memory, so this more literal
path does not create a large benchmark shift by itself.

### 3. The complete full-graph literal-term branch now exactly matches the running weak path

The complete full-graph literal-term branch had remained slightly misaligned
with the current direct-symbolic running weak path, mainly through forwarded
`M/Gamma/B` blocks.

That branch has now been aligned so that:

- the literal complete full-graph `K` term arrays are preserved,
- while the running `M/Gamma/B` and reduced blocks are forwarded from the
  exact current direct-symbolic weak path.

After the alignment:

- nominal reduced-block diffs:
  - `M_Q = 0.0`
  - `Gamma_Q = 0.0`
  - `B_Q = 0.0`
  - `K_QQ = 0.0`
- differential reduced-block diffs:
  - `M_Q = 0.0`
  - `Gamma_Q = 0.0`
  - `B_Q = 0.0`
  - `K_QQ = 0.0`

The running exact weak bridge now uses that more literal branch as its raw
kernel builder.

### 4. End-to-end weak sanity remains positive

Representative low-resolution MINOS strict-cycle sanity remained stable through
these changes:

- `pack = minos_channels_explicit_noosc_v1.json`
- `steps = 6`
- `true_energy_substeps = 1`
- `transport_mode = strict_cycle`
- `aux_v2_scale = 1.5`
- `dchi2 = +0.033`

Outputs:

- `out/weak_sanity_minos_relaydiagfix_lowres.csv`
- `out/weak_sanity_minos_matrixhistory_lowres.csv`
- `out/weak_sanity_minos_literalterm_matrixhistory_lowres.csv`
- `out/weak_sanity_minos_completegraphsupport_lowres.csv`

### 5. Complete full-graph projection no longer has zero support on new coordinates

The complete uploaded-style full-graph skeleton used to carry a clear
finite-surrogate artifact:

- the projection `G` onto the running reduced weak basis had exactly zero
  support on the newly added coordinates
  - `b_{i,2}`
  - `y_{ij,mn}`

That meant the complete full-graph skeleton was enlarged at the coordinate and
Hessian level, but the projection back to the reduced weak basis still ignored
those new directions completely.

This is now closed.

The complete full-graph projection now carries explicit support on the extra
coordinates:

- `extra_support_max = 0.18996`
- `secondary_b_support_max = 0.15809`
- `relay_pair_support_max = 0.18996`

The running reduced weak path remains exact because the complete full-graph
literal-term branch still reconstructs the current running reduced blocks
exactly:

- `reduced_M_Q_diff = 0.0`
- `reduced_Gamma_Q_diff = 0.0`
- `reduced_B_Q_diff = 0.0`
- `reduced_K_QQ_diff = 0.0`

### 6. Complete full-graph skeleton no longer stops at nearest-neighbor relay pairs

The complete uploaded-style full-graph skeleton used to add relay-pair
coordinates only for nearest-neighbor route pairs:

- `(i, i+1)`

That was a clear finite-surrogate limitation.

It now also includes second-neighbor relay-pair sectors:

- `(i, i+2)`

For the current `edge_dim = 6` weak route graph this yields:

- `route_pairs_count = 9`
- new tail pairs:
  - `(0, 2)`
  - `(1, 3)`
  - `(2, 4)`
  - `(3, 5)`

The complete skeleton now carries explicit second-neighbor relay-pair
coordinates and midpoint couplings, while the running reduced weak path remains
exact:

- `reduced_M_Q_diff = 0.0`
- `reduced_Gamma_Q_diff = 0.0`
- `reduced_B_Q_diff = 0.0`
- `reduced_K_QQ_diff = 0.0`

Low-resolution MINOS strict-cycle sanity again remained stable:

- `out/weak_sanity_minos_secondneighborgraph_lowres.csv`
- `dchi2 = +0.033`

### 7. Raw component-history now genuinely runs from bridge-level local operators

The weak running core no longer just defaults to a more literal history mode in
name. The current default

- `density_mode = "non_markovian_component_history"`

now actually consumes the raw bridge-level operator family rather than silently
falling back to the older fixed-basis component history.

What changed:

- `weak_full_closure_core_v1_DROPIN.py` now prefers
  `memory_raw_operator_component_history(...)` and
  `raw_component_history_lag_budget(...)` from the exact bridge when those
  methods are present.
- The exact bridge already exposes that raw operator family through
  `S_delta`/`S_lambda`-derived Hermitian operators with their own `gamma` and
  `tau` values.

Bridge-level audit on the current MINOS representative point gives:

- `mode_count = 1`
- `max_total_C_diff = 3.50e-21`
- `C_ref_max = 3.05e-19`
- first raw operator off-diagonal norm `= 0.11127`

So the current running component-history path is now genuinely using a local
operator with nontrivial off-diagonal content, while still reconstructing the
extracted memory moments at machine precision on that representative point.

Low-resolution MINOS strict-cycle sanity remained positive:

- `out/weak_sanity_minos_componenthistory_lowres.csv`
- `dchi2 = +0.033`

### 8. Complete full-graph skeleton now spans the full route-pair family

The complete uploaded-style full-graph skeleton no longer stops at nearest- and
second-neighbor route pairs.

It now carries the full route-pair family for the current `edge_dim = 6`
running weak graph:

- `route_pairs_count = 15`
- full pair set:
  - `(0,1) (1,2) (2,3) (3,4) (4,5)`
  - `(0,2) (1,3) (2,4) (3,5)`
  - `(0,3) (1,4) (2,5)`
  - `(0,4) (1,5)`
  - `(0,5)`

That is a real structural literalization step under the first top-level weak
open circle.

The current running reduced weak path remains stable after this extension:

- `out/weak_sanity_minos_rawcomponent_fullroutegraph_lowres.csv`
- `dchi2 = +0.033`

### 9. Current numerical cost boundary is now explicit

The current weak literalization stack is now heavy enough that full NOvA
low-resolution end-to-end reruns no longer finish inside a 1-hour wall clock
budget.

Observed on the current default weak path:

- `nova_channels_official_merged_explicit_v1.json`
- `steps = 6`, `true_energy_substeps = 1`
  - timed out at `1 hour`
- `steps = 4`, `true_energy_substeps = 1`
  - timed out at `1 hour`

This does not change the top-level open-circle count, but it is now a real
continuation constraint for future weak closure work.

### 10. Honest status after these closures

Weak still has the same three top-level open circles:

1. full literal symbolic Hessian from the uploaded substrate Hamiltonian on the
   complete uploaded coordinate set and full graph
2. fully general exact uploaded non-Markovian kernel/history operator
3. experiment-native MINOS rate/background semantics

But several real sub-circles under `1` and `2` are now closed:

- relay-pair differential literalization is exact,
- the running weak core now uses a raw local-operator component-history branch,
- the complete full-graph literal-term branch is now exact to the running
  weak direct-symbolic path,
- the complete full-graph skeleton now spans the full route-pair family.
