Current label: disappearance connection open circle narrowed; raw-frame Berry connection candidate rejected as non-improving

Full physics closure? no

Targeted open circle:
- disappearance intrinsic connection
- specifically whether the derivative-quotient bundle formula was the source of the survival-pole amplification

What was actually done:
- ran [tmp_batch17_dis_connection_candidate_probe.py](C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/tmp_batch17_dis_connection_candidate_probe.py)
- candidate connection:
  - compute the raw return theorem basis from `(C_raw, T_ret_B_raw, C_shadow_raw)`
  - compute central finite-difference basis transport along `dx_dL`
  - align phases to the reference basis
  - return `Herm(i V^dagger dV/dL - trace/3)`
- no source patch landed

Legacy/heuristic residue:
- no gates, windows, anchors, suppressors, or rescalings were introduced

Does this directly serve closure? yes
- it tests whether a direct gauge-frame connection fixes the failure without synthetic damping

Benchmark relevance: falsification/validation only

Result:
- the raw-frame candidate is numerically identical to the current full connection behavior:
  - `1.35 GeV: full 0.7557863484, raw-frame 0.7557863479`
  - `1.95 GeV: full 0.3751683762, raw-frame 0.3751683744`
  - `2.125 GeV: full 0.8958910088, raw-frame 0.8958910095`
  - `2.75 GeV: full 0.8004866960, raw-frame 0.8004866939`

Conclusion:
- the derivative quotient implementation is not the first issue
- the same connection appears when computed as direct raw-basis Berry transport
- the next open circle is semantic: whether this internal bundle connection should enter the physical flavor evolution as an active connection Hamiltonian at all, or only through a gauge-covariant response/curvature construction

Next closure-facing target:
- audit the mathematical role of `connection()` in the exact-history core
- derive whether a pure basis connection must cancel from physical probabilities unless it has nonzero curvature/holonomy tied to the weak observable object
- do not replace it with zero as a fix; `no_connection` is only diagnostic evidence
