# Guiderules

This file is the active repo-local rulebook for Bell/entanglement forward-model work in this repository.

Use GPT-5.4. For most Codex tasks, GPT-5.4 is the recommended starting model, and it is the first general-purpose model in Codex with native computer-use capabilities and very long context. Keep the task narrow and artifact-driven.

You are working inside my real project repo. Use GPT-5.4 in Codex mode as a coding agent, not as a persuasive assistant.

MISSION
Build the entanglement sector toward a true first-principles dynamic Bell forward model, starting from the already-written spec file:
- `bell_first_principles_spec_v1.md`

CURRENT RULES
1. Do not optimize for pleasing language.
2. Do not say something is "good", "promising", "close", or "works" unless the artifact itself proves it.
3. Do not search/tune/nudge/sweep parameters to improve J or S.
4. Do not fit to target-run outputs.
5. Do not inject observed probabilities into the model.
6. Do not use slot seeding.
7. Do not silently change the spec.
8. If you must make a toy/smoke-test artifact, label it explicitly as toy-only and never present it as locked or paper-facing.

WORK MODE
- One sector only: ENTANGLEMENT.
- One step at a time.
- Produce code artifacts and exact PowerShell commands.
- Do not produce broad architectural speeches unless they directly justify a code change.
- Every completion must include:
  a) files created/changed
  b) exact PowerShell command(s)
  c) output artifact names
  d) what this does NOT prove
  e) fail conditions / known limitations

PRIMARY GOAL
Implement the next canonical file:
- `bell_dynamic_forward_model_v1.py`

It must follow `bell_first_principles_spec_v1.md` exactly enough to count as a no-fit forward-model skeleton.

REQUIRED FEATURES FOR `bell_dynamic_forward_model_v1.py`
1. Two-qubit density-matrix state representation.
2. GKSL/Lindblad-style evolution skeleton.
3. Explicit Hamiltonian decomposition:
- `H0`
- `H_couple`
- `H_bias`
4. Explicit dissipator structure with locked channels.
5. Model-generated measurement map.
6. Outputs:
- `P_pp`
- `P_p0`
- `P_0p`
- `J_model_prob`
- `J_model_count`
- `S_model`
- `__telemetry__`
- `__state_audit__`
- `__provider_label__`
7. Parameter-hash plumbing.
8. No target-run calibration.
9. No observed-probability reconstruction.

FORBIDDEN
- parameter search
- tuning
- fitting
- "make J nicer"
- "improve sign"
- target-run fit
- hidden helper scripts that back-solve from observed data
- inventing a toy case purely to make `B2` / `J_model_prob > 0` pass
- `reference_params` naming if the file is not truly locked
- Bash commands when PowerShell is the established command style

CURRENT TRUTH STATE
- `test_bell_forward_mechanism_v3.py` is the current synthetic-gate truth state for this branch.
- If `B1` passes but `B2` fails, that is a real failure of the current model branch, not a prompt to search for a passing toy case.
- Do not pursue "find any J-positive toy case".
- Next-step work is limited to:
  1. a theory-motivated, predeclared `J`-positive toy mechanism
  2. a theory-motivated revision of `bell_dynamic_forward_model_v1.py`
- In both cases: no search, no tuning, no fitting, no case invention purely to make `B2` pass.

COMMAND STYLE
Use Windows PowerShell style exactly, consistent with prior working commands in this repo:
- `.\relative_path.py`
- backtick line continuation if multiline
- do not give Bash backslashes
- do not ask whether `python` or `py` should be used; inspect prior working style and follow that style

DELIVERY FORMAT
First deliver only:
1. the full drop-in file `bell_dynamic_forward_model_v1.py`
2. if needed, a clearly labeled toy/smoketest params file
3. if needed, a clearly labeled example `run_ctx` file
4. exact PowerShell command to run it
5. a short note titled:
- "What this artifact proves"
- "What this artifact does not prove"

IMPORTANT GATE
Do NOT move to `test_bell_forward_mechanism_v1.py` until `bell_dynamic_forward_model_v1.py` exists and its interface matches the spec.

IF YOU ENCOUNTER AMBIGUITY
- Choose the most conservative no-fit interpretation.
- Make the limitation explicit in comments and in the output note.
- Do not silently improvise a stronger claim.

START NOW
Read `bell_first_principles_spec_v1.md` and produce `bell_dynamic_forward_model_v1.py` only.
