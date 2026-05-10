# Weak Route-Free Kernel Diagnostic Audit

Current label: diagnostic-only route-free kernel prototype

Full physics closure? no

Targeted open circle:
- test whether the newly defined edge-lift/projector/coupling construction can be represented in code without static route topology

What was actually done:
- added `weak_route_free_kernel_v1.py`
- added `tmp_route_free_kernel_invariant_probe.py`
- added fixed-flavor pullback helpers for edge covariance -> `H_geo` and Lindblad families
- ran compile and invariant checks
- did not integrate the route-free kernel into the active benchmark bridge
- did not run any benchmark

Legacy/heuristic residue:
- no static route weights, route delays, route locks, gate phase tables, holonomy phase tables, or orientation constants are used in `weak_route_free_kernel_v1.py`
- the module uses only flavor projectors, edge operator basis, SM-Hamiltonian-derived features, substrate state/flow, graph incidence, normalization, and `mu_w`
- numerical tolerances appear only as floating-point zero guards

Does this directly serve closure? yes
- it converts the route-free derivation into executable structural objects
- it gives a concrete replacement target for `_route_modes` and `_quadratic_kernel`
- it stays diagnostic-only until theorem and representation audits are complete

Benchmark relevance: none

Diagnostic output:
- `out/weak_batch17_eval_20260401/route_free_kernel_invariant_probe.json`

Invariant results:
- appearance projector idempotency error: `0.0`
- disappearance projector idempotency error: `0.0`
- projector Hermiticity errors: `0.0`
- `M_E`, `M_Q`, `K_EE`, `K_QQ`, `Gamma_E`, `Gamma_Q` Hermiticity errors: `0.0`
- `B_E` and `B_Q` skew errors: `0.0`
- `M_E` min eigenvalue: `1.0`
- `M_Q` min eigenvalue: `1.0`
- `K_EE` min eigenvalue: `2.5e-3`
- `K_QQ` min eigenvalue: `4.6208833866839575e-3`
- `Gamma_E` and `Gamma_Q` min eigenvalues are zero up to numerical roundoff
- `C_app` and `C_dis` are PSD up to numerical roundoff
- fixed-flavor `H_app` Hermiticity error: `0.0`
- fixed-flavor `H_dis` Hermiticity error: `0.0`
- fixed-flavor `H_app` trace magnitude: `5.293955920339377e-23`
- fixed-flavor `H_dis` trace magnitude: `0.0`
- appearance Lindblad family count: `2`
- disappearance Lindblad family count: `4`
- Lindblad operator Hilbert-Schmidt norms are `1.0` up to numerical precision
- Lindblad rates are nonnegative up to numerical precision

Important interpretation:
- `Sigma_E` is not Hermitian in the diagnostic probe; Hermiticity error was `4.742905276423094e-08`
- this is expected because `D_Q` contains dissipative and skew transport terms, so the Schur self-energy is generally non-Hermitian
- the positive transport objects are `C_app = T_app^dagger T_app` and `C_dis = T_dis^dagger T_dis`, not `Sigma_E` itself

Core math closure:
- not closed
- the route-free kernel is a theorem-candidate implementation, not a proof of completeness/stability

Operational observable closure:
- not closed
- active bridge still uses the BATCH17 route/static H_sub path

Benchmark result:
- none
- benchmark validation must wait until this kernel replaces the old path through a documented representation-preserving integration

Next closure-only step:
- create an integration branch that bypasses `weak_clean_physical_topology_v1.py`
- keep the route-free path diagnostic until fixed-flavor runtime integration is separately audited
