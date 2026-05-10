# entanglement_fullreset_unified_hook_check_v1_DROPIN

## Verified facts

- The paper's entanglement checklist requires a locked specification of the state space, coherent generator, dissipator, and measurement map.
- The paper's common unified-equation form is sector-pluggable:
  $$
  \frac{d\rho}{d\lambda} = -i[H_{\mathrm{vac}} + \sum_s H_s,\rho] + \sum_s \mathcal D_s[\rho].
  $$
- The currently uploaded `entanglement_sector.py` is not a Bell forward model; it is a minimal CHSH-side dephasing helper.

## Honest hook verdict

### Mathematical compatibility
The new full-reset entanglement microphysics is mathematically compatible with the unified-equation contract:

- sector Hamiltonian contribution: `H_s = H_ent`,
- sector dissipator contribution: `D_s = D_ent`,
- sector observable map: Bell instrument map applied after propagation.

### Repository-code compatibility
This part is **not fully verified yet**.
Reason: the actual `unified_gksl.py` implementation was **not uploaded** in this conversation.

So the strongest honest statement is:

- **math hook:** yes,
- **current class/API hook:** not yet proven from uploaded artefacts alone.

## Consequence for implementation

Because the current `UnifiedGKSL` source is missing, the safest drop-in implementation path is:

1. write the new Bell runner as a **self-contained 9x9 GKSL solver**,
2. keep its public contract aligned with the paper's `compute_bell_probabilities(...)` expectation,
3. only after `unified_gksl.py` is uploaded, add a thin adapter layer if the core solver class is truly sector-agnostic.

## Red-flag condition

If `UnifiedGKSL` is hardcoded to a 2x2 or fixed-sector state size, then the new entanglement sector cannot be honestly described as already "hooked" without modifying the unified layer itself.

That is exactly why the code provided in the companion Python file is self-contained first.
