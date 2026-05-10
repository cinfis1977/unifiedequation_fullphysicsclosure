Current label: appearance theorem candidate improved; disappearance theorem object remains open

Full physics closure? no

Targeted open circle:
- disappearance theorem path in the same corrected BATCH17 eval source
- specifically whether the raw-theorem triple connection correction is internally sufficient

What was actually done:
- ran [tmp_batch17_dis_source_focus_probe.py](C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/tmp_batch17_dis_source_focus_probe.py)
- evaluated the corrected BATCH17 source:
  - `batch17_eval_20260401/weak_clean_exact_bridge_v1.py`
- no new physics patch landed in this step

Legacy/heuristic residue:
- no new residue was introduced by the probe
- disappearance still uses the BATCH17 disappearance primary/shadow theorem object plus the raw-triple connection correction

Does this directly serve closure? yes
- after the appearance object repair, the disappearance side must be checked as a theorem path rather than assumed closed
- this probe falsifies the idea that the raw-triple connection correction alone closes disappearance

Benchmark relevance: falsification/validation only

Focused disappearance result:
- `1.25 GeV ratio = 0.8783413980`
- `1.35 GeV ratio = 0.7557863484`
- `1.45 GeV ratio = 0.6829272133`
- `1.95 GeV ratio = 0.3751683762`
- `2.125 GeV ratio = 0.8958910088`
- `2.75 GeV ratio = 0.8004866960`

Structural audit:
- the raw disappearance return transport grows quickly:
  - `||T_raw||(1.95 GeV) = 10.8022`
  - `||T_raw||(2.75 GeV) = 41.9761`
- the self-energy-assisted secondary is tiny:
  - `||T_B_raw||(1.95 GeV) = 6.0230e-05`
  - `||T_B_raw||(2.75 GeV) = 2.1840e-05`
- this indicates that the disappearance triple remains dominated by the return carrier and has a weak secondary/shadow stabilizer.

Conclusion:
- disappearance is not closed by the raw-triple connection correction alone
- the next closure-facing disappearance target is the theorem object itself, not another connection wrapper
- likely target: replace the survival-pole-dominated disappearance secondary/shadow structure with a self-energy footprint consistent with return-channel dynamics
