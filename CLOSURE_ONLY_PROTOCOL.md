CLOSURE-ONLY PROTOCOL

Main goal:
- The only target is legacy-free, model-faithful, full physics -> math closure.
- Benchmark-pass is not the target.
- Operational rescue is not the target.
- Semantic alignment is not the target.
- Only work that directly serves theorem-level closure is allowed.

Hard rules:
- Synthetic suppressors, gates, handoffs, anchors, scaled references, windows, suppressors, rescaling, and benchmark-shaped tuning are forbidden in the active solution path.
- These may be used only as diagnostic-only probes for one explicit hypothesis.
- Diagnostic probes must never be presented as solutions.
- A good diagnostic result must not be promoted into the active path unless it is legacy-free and model-faithful.
- Benchmarks are validation/falsification only; they must not guide the construction.
- The word closure is reserved for real theorem-level closure.

Required pre-step check:
1. Which top-level open circle is being targeted?
2. Why does this change directly serve closure?
3. Is there any legacy or heuristic residue?
4. If yes, remove it from the solution path or label it diagnostic-only.

Communication format before code changes:
- Open circle:
- Proposed structural change:
- Why this serves closure:
- Legacy/heuristic residue: yes/no
- If yes: reject or diagnostic-only

Required separation:
- core math closure
- operational observable closure
- benchmark result

Forbidden drift:
- optimizing easy-to-measure subgoals
- using "first make it work, then clean it up" logic
- treating benchmark gain as closure progress
- presenting synthetic buffers as structural solutions
- hiding or minimizing heuristic residue

Truth standard:
- If the object is not legacy-free, say so.
- If it is not model-faithful, say so.
- If it is not theorem-level, say so.
- If closure is absent, say closure is absent.
- Honesty is more important than showing progress.

Result format:
- Current label:
- Full physics closure? yes/no
- Targeted open circle:
- What was actually done:
- Legacy/heuristic residue:
- Does this directly serve closure? yes/no and why
- Benchmark relevance: validation only / none / falsification
