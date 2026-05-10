# CHSH vs J (CH/Eberhard) in the entanglement full-reset program

## Purpose

This note records the **model-faithful** distinction between the two Bell observables that matter in the current entanglement reset:

- **Primary observable:** `J` (CH / Eberhard form)
- **Secondary observable:** `S` (CHSH form)

This matches the current paper-side closure target for the Bell sector: a locked first-principles Bell forward model must produce model-side Bell probabilities, with `J` treated as the primary target and `S` as secondary.

## 1. What CHSH measures

CHSH is built from correlators

\[
E(x,y) = P(++|xy) + P(--|xy) - P(+-|xy) - P(-+|xy)
\]

and then combined as

\[
S = E(a,b) - E(a,b') + E(a',b) + E(a',b').
\]

### Structural meaning

CHSH mainly tests whether the model produces the **right signed pattern of two-outcome correlations** across four setting pairs.

If a model can produce a strong setting-dependent correlation structure, it may already look CHSH-viable even if its detector-side event bookkeeping is still incomplete.

### What CHSH does **not** force by itself

CHSH does **not** by itself force a physically explicit treatment of:

- no-click events,
- single-arm losses,
- coincidence-gate acceptance,
- `+0`, `0+`, `00` event channels as first-class model outputs.

A scaffold that works with effectively postselected `\pm 1` outcomes can therefore look respectable in CHSH before it is honest enough for a first-principles Bell closure.

## 2. What J measures

The CH / Eberhard direction used here is the count/probability-side quantity

\[
J = P(++|ab) - P(+0|ab') - P(0+|a'b) - P(++|a'b')
\]

or the count analogue with the same structure.

### Structural meaning

J does **not** ask only whether the two arms are correlated.
It asks whether the model produces the **right balance** between:

- desired coincidences,
- undesired single-arm clicks,
- undesired coincidences in the wrong setting block.

So J is harsher than CHSH for a real optical Bell forward model.

### What J forces

J forces the model to produce, from theory:

- `P(++|xy)`
- `P(+0|xy)`
- `P(0+|xy)`
- and implicitly the remaining probability mass (`P(00|xy)` and/or two-sign outcomes depending on instrument convention)

This means J forces a **state -> instrument -> event-class** mapping that is much closer to real detector logic.

## 3. Why CHSH can look okay while J still fails

This is the central issue in the current Bell reset.

A model can produce:

- the right **sign pattern** of correlators,
- strong apparent setting dependence,
- even a nontrivial CHSH-like Bell direction,

while still failing J because it does **not** correctly model:

- how pair transport creates true coincidences,
- how losses produce single-sided events,
- how time gating suppresses or passes event pairs,
- how no-click channels compete with click channels.

In plain language:

- CHSH asks: "Do the two sides line up in the right pattern?"
- J asks: "Do they line up **and** do the click/no-click counts break down correctly?"

That is why CHSH-viability can be present while J-viability is absent.

## 4. Consequence for microphysics design

A model-faithful Bell sector cannot stop at a correlator engine.
It must contain four distinct layers:

1. **Source microphysics**
   - how the paired state is created,
   - what the initial shared degrees of freedom are,
   - how opposite-spin / phase locking / kiss-region structure is encoded.

2. **Dynamic propagation**
   - how the pair evolves in time,
   - how the shared auxiliary-field / plane memory decays or detaches,
   - how local loss channels act during transport,
   - how arrival-time mismatch is generated.

3. **Measurement/instrument map**
   - how analyzer settings act on the local state,
   - how click/no-click is produced,
   - how detector efficiency / threshold / acceptance enters.

4. **Coincidence logic**
   - how time-window acceptance is defined,
   - how jitter affects pass/fail,
   - how missed coincidences are redistributed into singles.

CHSH can sometimes be approximated while leaving layer 4 weak or implicit.
J cannot.

## 5. Why J is the right primary observable for this reset

For the current entanglement rebuild, J is the more honest primary target because it directly pressures the exact things the old scaffold underrepresented:

- no-click sector,
- timing mismatch,
- single-arm losses,
- detector/instrument bookkeeping,
- coincidence-window structure.

So J is better aligned with a full microphysics + dynamic + detector forward model.
CHSH remains useful, but as a **secondary** projection of the same model.

## 6. Model-faithful reading in the current program

If the model is truly faithful, then the workflow should be:

source/dynamics/instrument/time-gate
-> event probabilities
-> `J_model`
-> `S_model` (secondary derived diagnostic)

not the reverse.

In particular, the model should **not** be designed to hit CHSH first and then patched until J also looks positive.
That would reverse the logic of the Bell reset.

## 7. Minimal acceptance logic for future work

For a serious Bell forward model, the following should be true:

- It can generate synthetic Bell-direction structure without reading observed Bell counts.
- It outputs event-resolved probabilities, not just correlators.
- It keeps parameters locked.
- It is evaluated first on real data using `J` as the primary scorecard target.
- `S` is reported as a secondary consistency projection, not as the only success criterion.

## 8. Bottom line

### CHSH
Good for testing whether a model carries the right **correlation geometry**.

### J
Necessary for testing whether a model carries the right **physical event bookkeeping**.

Therefore:

A Bell forward model that is intended to be dynamic, detector-aware, and model-faithful must be built to survive **J-first** evaluation.
