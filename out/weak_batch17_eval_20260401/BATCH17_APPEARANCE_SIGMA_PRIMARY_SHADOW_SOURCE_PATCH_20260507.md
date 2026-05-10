Current label: focused theorem-level appearance transport/triple repair landed on the BATCH17 eval source

Full physics closure? no

Targeted open circle:
- theorem-level appearance transport object
- specifically the primary appearance transport and the shadow companion used in the lexicographic triple

What was actually done:
- the extracted BATCH17 eval bridge was patched at:
  - `batch17_eval_20260401/weak_clean_exact_bridge_v1.py`
- prior required correction:
  - removed the invalid `A_app0 @ conn_bundle @ A_app0` appearance connection sandwich
  - rebuilt disappearance connection from the raw theorem triple rather than the enveloped object
- appearance theorem object was then structurally changed:
  - old primary: `T_conv = R_E @ Pi_conv @ R_E`
  - new primary: `T_app = R_E @ Sigma_branch @ R_E`
  - where `Sigma_branch = hermitize(S_plus @ Sigma_E @ S_minus + S_minus @ Sigma_E @ S_plus)`
  - old shadow: survival-dominated `Pi_ret` companion
  - new shadow: trace-normalized PSD footprint of `Sigma_branch`

Legacy/heuristic residue:
- no new gates, handoffs, anchors, suppressors, windows, rescalings, or benchmark-shaped constants were introduced
- the patch is still a theorem candidate, not a completed proof

Does this directly serve closure? yes
- previous audits showed that basis/connection cleanup and selector variants did not cure the appearance tail
- the raw spectral probe showed cross-branch `Sigma_E` transport is bounded where `R_E @ Pi_conv @ R_E` is pole-dominated
- replacing the survival-dominated shadow companion with a primary-derived PSD companion removes the tail catastrophe in the focused exact-history propagation probe

Benchmark relevance: validation/falsification only

Focused source-level result:
- output file: `out/weak_batch17_eval_20260401/source_focus_sigma_primary_shadow.json`
- `2.25 GeV ratio = 0.9660737188`
- `4.75 GeV ratio = 0.9343114003`
- `5.00 GeV ratio = 0.9189376392`
- `12.93 GeV ratio = 0.9561598100`
- `14.36 GeV ratio = 1.0173791342`
- `18.36 GeV ratio = 0.6920994994`

Structural audit:
- `T_primary_norm(14.36 GeV) = 0.0064028752`
- `T_primary_norm(18.36 GeV) = 0.0335175634`
- `C_app_top_eigs(14.36 GeV) = [4.0996e-05, 5.4111e-10, 9.2788e-21]`
- `C_app_top_eigs(18.36 GeV) = [1.1234e-03, 1.5295e-08, 7.2399e-20]`
- `C_shadow_top_eigs` is bounded and trace-normalized instead of survival-dominated

Conclusion:
- the focused appearance tail catastrophe from the uploaded BATCH17 branch is not present after this theorem-object patch
- this is the first clean appearance theorem-object candidate that controls the known focused tail points without synthetic suppressors
- full physics closure is still not established

Remaining closure work:
- formalize why `Sigma_branch` is the correct appearance primary transport object
- formalize why the primary-derived PSD footprint is the correct appearance shadow companion
- rerun disappearance with the raw-theorem triple patch in the same source tree
- run full exact-history channel validation only after the theorem object is internally justified
