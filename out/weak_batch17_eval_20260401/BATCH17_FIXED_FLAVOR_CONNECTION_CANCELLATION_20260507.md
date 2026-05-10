Current label: fixed-flavor representation connection cancellation landed on BATCH17 eval source

Full physics closure? no

Targeted open circle:
- representation map between theorem-bundle basis and physical flavor density matrix
- specifically whether the internal theorem-bundle Berry connection should enter fixed-flavor Hamiltonian evolution

What was actually done:
- patched `batch17_eval_20260401/weak_clean_exact_bridge_v1.py`
- public `connection()` now returns the zero 3x3 matrix for the fixed-flavor exact-history core
- intrinsic appearance/disappearance connection builders remain in the file for diagnostics and future moving-basis closure work

Legacy/heuristic residue:
- no gate, handoff, anchor, suppressor, window, rescaling, or benchmark-shaped constant was added
- this is not a numerical damping patch
- it implements the representation audit conclusion that the theorem-bundle Berry connection is an internal frame connection unless the core is rewritten in the moving theorem-bundle representation

Does this directly serve closure? yes
- the exact-history core initializes and measures rho in fixed flavor basis
- no moving-bundle representation map is applied to rho before probability extraction
- inserting `A_conn = i V^dagger dV/dL` into `H_total` treated an internal frame connection as a physical Hamiltonian term
- fixed-flavor representation requires that pure internal connection to cancel

Benchmark relevance: validation/falsification only

Focused appearance result after connection cancellation:
- output: `out/weak_batch17_eval_20260401/source_focus_after_connection_cancel_app.json`
- `2.25 GeV ratio = 0.9982054506`
- `4.75 GeV ratio = 0.9974856293`
- `5.00 GeV ratio = 0.9974296883`
- `12.93 GeV ratio = 0.9966288356`
- `14.36 GeV ratio = 0.9966778122`
- `18.36 GeV ratio = 0.9971334671`

Focused disappearance result after connection cancellation:
- output: `out/weak_batch17_eval_20260401/dis_source_focus_after_connection_cancel.json`
- `1.25 GeV ratio = 0.9998928110`
- `1.35 GeV ratio = 0.9998063497`
- `1.45 GeV ratio = 0.9998056379`
- `1.95 GeV ratio = 0.9995271858`
- `2.125 GeV ratio = 0.9993967306`
- `2.75 GeV ratio = 0.9985611954`

Important caveat:
- these focused results show representation consistency, not full weak physics closure
- the current fixed-flavor path may make the weak correction nearly invisible at the focused points
- the remaining object-level question is whether nontrivial weak effects should enter through `H_geo`, memory, curvature/holonomy, or a fully moving-bundle representation

Remaining closure work:
- prove fixed-flavor representation is the intended final weak representation, or implement the moving-bundle representation consistently
- if fixed-flavor is retained, prove which gauge-invariant objects remain physical after connection cancellation
- run internal consistency checks before any full benchmark validation
