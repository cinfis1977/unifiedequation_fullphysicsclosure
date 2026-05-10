Current label: disappearance theorem object not closed; active failure is intrinsic connection

Full physics closure? no

Targeted open circle:
- disappearance theorem path after the appearance sigma-branch repair
- specifically whether the remaining failure comes from `h_geo`, primary/shadow theorem object, or connection

What was actually done:
- ran [tmp_batch17_dis_layer_isolation_probe.py](C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/tmp_batch17_dis_layer_isolation_probe.py)
- evaluated the corrected BATCH17 source:
  - `batch17_eval_20260401/weak_clean_exact_bridge_v1.py`
- modes:
  - `full`
  - `no_connection`
  - `no_h_geo`

Legacy/heuristic residue:
- no new residue was introduced
- no suppressor, gate, or window was added

Does this directly serve closure? yes
- this isolates the actual theorem failure layer before any new construction

Benchmark relevance: falsification/validation only

Layer isolation result:
- `no_connection` returns the disappearance probabilities almost exactly to SM:
  - `1.35 GeV ratio = 0.999806`
  - `1.95 GeV ratio = 0.999527`
  - `2.125 GeV ratio = 0.999397`
  - `2.75 GeV ratio = 0.998561`
- `no_h_geo` is essentially the same as full:
  - `1.35 GeV ratio = 0.755830`
  - `1.95 GeV ratio = 0.375720`
  - `2.125 GeV ratio = 0.895167`
  - `2.75 GeV ratio = 0.800427`

Conclusion:
- the remaining disappearance failure is not `h_geo`
- it is not cured by swapping the shadow companion alone
- it is the active intrinsic connection produced from the disappearance theorem bundle

Next closure-facing target:
- derive a connection formula that is gauge-covariant and intrinsic but not survival-pole amplified
- do not add a suppressor or benchmark-shaped gate
- candidate direction: use the unitary frame derivative of the raw return basis or a projected Berry connection with explicit degeneracy handling, then prove why it is the correct connection for the return-sector theorem bundle
