Current label: active appearance theorem candidate has no new synthetic suppressor; legacy helper residue remains outside the active theorem object

Full physics closure? no

Targeted open circle:
- active-path residue audit for the 2026-05-07 appearance theorem candidate

What was actually audited:
- `batch17_eval_20260401/weak_clean_exact_bridge_v1.py`
- active appearance functions:
  - `_appearance_theorem_object`
  - `_appearance_connection_from_theorem_object`
  - `_appearance_structural_envelope`
- related legacy helper functions:
  - `_appearance_reference_pi_profile`
  - `_appearance_reference_pi_turnon_profile`
  - `_appearance_reference_pi_metrics`
  - `_appearance_transport_map`
  - `_appearance_tail_anchor_gate`
  - `_appearance_anchor_reference`
  - `_appearance_anchor_blocks`
  - `_appearance_live_local_blocks`

Active theorem path:
- `_appearance_theorem_object` now constructs:
  - `Sigma_branch = Herm(S_plus Sigma_E S_minus + S_minus Sigma_E S_plus)`
  - `T_app = R_E Sigma_branch R_E`
  - `T_app,B = R_E Sigma_branch Sigma_E R_E`
  - `C_shadow = trace_normalized PSD(Sigma_branch^dagger Sigma_branch)`
- `_appearance_connection_from_theorem_object` returns the intrinsic 3x3 bundle connection directly.

Legacy/heuristic residue:
- no new gates, anchors, handoffs, suppressors, windows, or benchmark-shaped rescalings were introduced in the active theorem object
- old appearance helper functions still exist in the file
- those helpers are not removed by this patch and should be treated as legacy residue until deleted or proven unreachable from all active theorem paths

Does this directly serve closure? yes
- the audit separates the new theorem candidate from older operational helper residue
- it prevents the focused validation result from being mislabelled as full closure

Benchmark relevance: none

Remaining cleanup:
- remove or quarantine legacy appearance helper functions after the theorem candidate is stabilized
- prove that no runtime route calls those helpers in the active exact-history theorem path
