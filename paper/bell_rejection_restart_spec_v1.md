# bell_rejection_restart_spec_v1

## 0. Purpose

This document records a **hard rejection / restart decision** for the current entanglement forward-model branch.

Its purpose is not to soften, rescue, or reinterpret the current scaffold work.
Its purpose is to state plainly:

> the current entanglement forward-model branch is **not model-faithful** and must **not** be used as progress toward a first-principles Bell closure.

This document does **not** modify existing paper files.
It defines the rejection boundary and the minimum restart conditions.

---

## 1. Immediate branch disposition

The following artifacts are **rejected for entanglement forward-model use**:

- `bell_dynamic_forward_model_v1.py`
- `test_bell_forward_mechanism_v1.py`
- `test_bell_forward_mechanism_v2.py`
- `test_bell_forward_mechanism_v3.py`

Status of these files:

- archive / audit-only
- not model-faithful
- not acceptable as forward-theory progress
- not acceptable as paper-facing entanglement closure artifacts

They may still be kept as history of what was tried.
They must **not** be cited as evidence that a faithful Bell forward model exists.

---

## 2. Clean rejection statement

The correct judgment is:

1. `bell_dynamic_forward_model_v1.py` is a **generic scaffold**, not a faithful entanglement model.
2. Any synthetic gate built on top of that scaffold inherits the same non-faithful status.
3. Therefore the current entanglement forward-model branch is **invalid for model-faithful use**.

This rejection is not about whether the code runs.
It is about whether the code is derived from the intended substrate physics.

Running code is not sufficient.
Hashes, telemetry, toy gates, and no-fit language do not rescue a non-faithful mapping.

---

## 3. Why the current branch is rejected

The present branch is rejected because it permits effective structures that were **not derived from bubble-kiss microphysics**:

- a generic two-qubit state space was introduced as a starting point rather than a derived reduction
- a generic POVM / measurement layer was introduced without a bubble-kiss microphysical derivation
- Hamiltonian and dissipator terms were allowed to exist without a complete substrate-variable mapping
- effective parameters were allowed to exist as scaffold knobs rather than derived substrate quantities

This means the branch is not merely incomplete.
It is **architecturally unfaithful** to the stated requirement.

---

## 4. Restart axioms

Any restarted entanglement branch must obey all of the following:

1. **No generic two-qubit mapping**
   - A two-qubit effective description may appear only as a derived reduction from explicit substrate variables.

2. **No abstract POVM unless derived from bubble-kiss microphysics**
   - Measurement operators must not be introduced as free abstract objects.
   - They must come from an explicit derivation or reduction from the substrate-side interaction/measurement chain.

3. **Every effective term must map to explicit substrate variables**
   - No orphan `H` term
   - no orphan dissipator
   - no orphan visibility / efficiency / bias / coupling knob

4. **Otherwise reject as non-faithful**
   - If any effective term lacks an explicit substrate map, the branch is rejected.

These are hard restart axioms, not suggestions.

---

## 5. Mandatory substrate-to-effective mapping chain

Before any new faithful forward-model code is accepted, the branch must provide an explicit mapping chain:

1. **Bubble-kiss substrate variables**
   - the primitive variables that actually exist in the intended microphysical picture

2. **Interaction / transition map**
   - how those substrate variables generate event-level interaction structure

3. **Reduction map**
   - if an effective reduced state is used, how the reduction is performed and under what assumptions

4. **Measurement derivation**
   - how detector/event outcomes arise from the substrate-side interaction chain

5. **Observable map**
   - how the derived event quantities yield `P(++|ab)`, `P(+0|ab')`, `P(0+|a'b)`, `P(++|a'b')`, then `J_model`

If any one of these five links is missing, the branch is not faithful.

---

## 6. Hard reject conditions

The restarted branch must be rejected immediately if any of the following appears:

- a generic two-qubit density matrix introduced without derivation
- an abstract POVM inserted because it is mathematically convenient
- an `eta`, visibility, bias, coupling, or phase term without substrate identity
- a term justified only by "it captures decoherence" without explicit variable mapping
- any search / tuning / fitting / nudging to make `J` or `S` look better
- any toy case invented purely to pass a synthetic gate
- any branch where the theory-to-code mapping is replaced by a generic effective ansatz

Reject means:

- do not promote
- do not treat as partial closure
- do not call it model-faithful

---

## 7. What remains valid after this rejection

This rejection does **not** erase the already-established data-side / audit-side facts:

- CHSH/NIST audit exists
- preregistered memory diagnostic exists
- data-side CH/Eberhard audit exists

What is rejected is the claim that the current forward-model scaffold is faithful.

So the valid reading is:

> the entanglement data/audit path exists, but the attempted faithful forward-model branch failed and must be restarted.

---

## 8. Required next artifact before any new code branch

No new entanglement forward-model code branch should be treated as active until a mapping document exists that answers:

- what the bubble-kiss substrate variables are
- how each effective degree of freedom is derived
- how measurement is derived
- how `J_model` arises from that chain

In other words:

> **mapping first, code second**

Without that order, the restart is invalid.

---

## 9. Allowed next-step types

Only two next-step directions are acceptable:

1. a **theory-motivated mapping spec** derived from bubble-kiss microphysics
2. a **theory-motivated model revision** written only after that mapping exists

Not acceptable:

- "find a J-positive toy"
- "repair the old scaffold until it passes"
- "keep the same abstract state space and rename it"
- "treat generic effective terms as placeholders and call that progress"

---

## 10. Broader project consequence

This rejection implies a broader hygiene rule:

> no sector should be called model-faithful without a sector-by-sector code audit of the theory-to-code map.

This does not automatically reject every other sector.
It does mean that "faithful" labels elsewhere must be considered provisional until audited explicitly.

---

## 11. Final ruling

The clean ruling is:

> **In the entanglement branch, the current forward-model work is invalid as model-faithful progress and must not be used. A new branch must not begin until bubble-kiss-microphysics-derived mapping is written first.**

That is the restart boundary.
