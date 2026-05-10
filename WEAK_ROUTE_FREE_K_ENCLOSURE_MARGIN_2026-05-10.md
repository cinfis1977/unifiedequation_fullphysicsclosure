# Weak Route-Free Combined K Enclosure Margin

Date: 2026-05-10

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: nested-sample enclosure-margin diagnostic exists.

Full physics closure: no.

Targeted open circle: interval-enclosed combined `K_i` for certified adaptive
step control.

Benchmark relevance: none.

## Probe

Script:

```text
tmp_route_free_combined_k_enclosure_margin_probe.py
```

Input artifacts:

```text
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_65_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_129_py314_fastpc.json
out/weak_batch17_eval_20260401/route_free_combined_kossakowski_step_bound_257_py314_fastpc.json
```

Output artifact:

```text
out/weak_batch17_eval_20260401/route_free_combined_k_enclosure_margin_65_129_257_py314_fastpc.json
```

Active path change:

```text
none
```

## What It Measures

For each parent interval, the probe compares:

```text
parent midpoint K_i
max(child K_{i,1}, child K_{i,2})
```

for each component:

```text
system_hamiltonian
auxiliary_hamiltonian
interaction_hamiltonian
kossakowski_dissipator_nuclear
total
```

This is not an interval proof. It is a nested-sample margin diagnostic that
measures how much child samples exceed the parent sample.

## Results

65 -> 129:

```text
max child/parent K ratio, total = 1.117946135360988
max child/parent K ratio, Kossakowski = 1.2122636991662477
global child/parent bound ratio, total = 0.4950468943642005
```

129 -> 257:

```text
max child/parent K ratio, total = 1.1128913174183934
max child/parent K ratio, Kossakowski = 1.1040399889811996
global child/parent bound ratio, total = 0.497298304464776
```

Interpretation:

```text
child K samples exceed parent midpoint K by about 11-12% for the total bound;
the Kossakowski component had one larger 65->129 excursion around 21%;
global bounds still halve under refinement;
the combined K field appears smooth enough for interval enclosure work.
```

## Closure Meaning

This improves the next theorem target:

```text
do not use an arbitrary collapse-factor safety margin;
derive an interval enclosure for the combined K_i;
use nested-sample ratios only as diagnostic evidence for expected enclosure
  scale;
promote nothing into active runtime until the interval enclosure is proved or
  machine-certified.
```

## Next Step

The next closure-level implementation target is:

```text
construct a certified/admissible K_i^cert object per interval;
initial candidate form:
  K_i^cert >= sup_{L in interval} [
    2||dH_aux/dL||_op
    + 2||dH_int/dL||_op
    + 2||dC/dL||_*
  ]
```

This should be derived from interval bounds on the substrate path and energy
frame objects, not from benchmark behavior.

## Verdict

Current label: nested-sample enclosure-margin diagnostic exists.

Full physics closure: no.

What was actually done: generated the 257-point combined Kossakowski artifact
and compared nested K samples across 65->129 and 129->257 refinements.

Legacy/heuristic residue: none added to the active solution path.

Does this directly serve closure: yes. It quantifies the remaining gap between
midpoint-sampled `K_i` and the interval-enclosed `K_i^cert` needed for a real
adaptive step certificate.

Benchmark relevance: none.
