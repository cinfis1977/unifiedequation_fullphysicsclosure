Current label: fixed-flavor residual object audit after connection cancellation

Full physics closure? no

Targeted open circle:
- after removing the theorem-bundle Berry connection from the fixed-flavor Hamiltonian, identify which non-legacy weak objects remain active in the physical fixed-flavor path
- distinguish physical substrate objects from internal-frame artifacts

What was actually done:
- ran `tmp_batch17_fixed_flavor_object_audit.py` against `batch17_eval_20260401/weak_clean_exact_bridge_v1.py`
- used `.tmp_weak_batch_20260322/weak_full_closure_core_v1_DROPIN.py` as the exact-history runtime core
- audited public `h_geo`, public `connection`, and raw exact-history memory matrix history at focused NOvA appearance/disappearance energies
- no propagation score was optimized and no benchmark-shaped parameter was introduced

Legacy/heuristic residue:
- no new gate, suppressor, anchor, window, scaled reference, handoff, or benchmark-fitted constant was added
- this audit is diagnostic-only
- the active BATCH17 bridge still contains older internal theorem-candidate machinery whose closure status remains unproven

Does this directly serve closure? yes
- the previous layer isolation showed the runaway was caused by inserting an internal theorem-bundle connection into a fixed-flavor propagation core
- once that pure frame connection is removed, closure requires identifying the remaining gauge-invariant physical weak objects
- the audit checks whether those remaining objects are `H_geo`, raw exact-history memory, or something not yet represented in the fixed-flavor core

Benchmark relevance: validation only

Audit output:
- `out/weak_batch17_eval_20260401/fixed_flavor_object_audit.json`
- post-cleanup verification output: `out/weak_batch17_eval_20260401/fixed_flavor_object_audit_after_connection_cleanup.json`
- the pre-cleanup and post-cleanup audit outputs are identical

Public connection cleanup:
- removed unreachable legacy code from `batch17_eval_20260401/weak_clean_exact_bridge_v1.py::connection`
- the public method now has one active behavior: return zero internal-frame connection for the fixed-flavor exact-history core
- intrinsic connection builders remain available as non-public diagnostic/theorem-candidate methods

Appearance-channel residual objects:
- public `connection` norm is exactly zero at all audited energies
- `H_geo` is Hermitian and traceless to numerical precision
- `H_geo` norms are tiny: `3.714e-08` at 2.25 GeV, then between `2.612e-13` and `3.891e-11` across the higher-energy focused tail
- raw memory has one mode at each audited point
- raw memory instantaneous norm is nonzero only at 2.25 GeV: `5.933e-10`
- raw memory history weights are zero at all audited appearance points

Disappearance-channel residual objects:
- public `connection` norm is exactly zero at all audited energies
- `H_geo` is Hermitian and traceless to numerical precision
- `H_geo` norms range from `2.864e-08` to `2.930e-07`
- raw memory has one mode at each audited point
- raw memory instantaneous norms are between `2.606e-16` and `8.943e-14` except 2.75 GeV, where it is zero
- raw memory history weights are zero except 2.75 GeV, where the weight norm is `1.005e-13`

Interpretation:
- the fixed-flavor active path is now internally consistent with the representation audit, but the remaining physical substrate terms are extremely small at the focused points
- this means the previous large BATCH16/BATCH17 deviations were not evidence of a strong physical weak correction; they were caused by a representation misuse of the internal frame connection
- this does not close the weak model

Remaining closure work:
- decide theoremically whether the final weak closure is fixed-flavor or moving-bundle
- if fixed-flavor is final, derive the complete gauge-invariant physical object set after connection cancellation
- if moving-bundle is final, implement the density-matrix representation map, probability pullback, and connection terms consistently as one coupled structure
- only after that should broader benchmark validation be used as falsification
