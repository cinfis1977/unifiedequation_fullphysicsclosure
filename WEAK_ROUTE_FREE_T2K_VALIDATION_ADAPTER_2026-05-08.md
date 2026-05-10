# Weak Route-Free T2K Validation Adapter - 2026-05-08

## Current Label

Route-free T2K validation proxy after physical feature pullback fix.

Full physics closure: no.

Benchmark result: validation proxy near-SM with small positive combined proxy.

## Targeted Boundary

The targeted boundary was the first legacy-free T2K validation hook after the
route-free theorem gate passed.

The adapter is:

```text
tmp_route_free_t2k_validation_adapter.py
```

Output:

```text
out/weak_batch17_eval_20260401/route_free_t2k_validation_adapter.json
```

The adapter refuses to run unless:

```text
out/weak_batch17_eval_20260401/route_free_closure_gate_probe.json
```

has:

```text
gate_pass = true
benchmark_ran = false
```

## What The Adapter Uses

Model path:

```text
weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime
```

Legacy weak runner:

```text
not used
```

SM baseline:

```text
internal clean PMNS Hamiltonian
```

T2K profile penalty:

```text
t2k_release_extract/t2k_frequentist_profiles.json
```

Approximate count pack:

```text
t2k_channels_real_approx.json
```

Important limitation:

```text
t2k_channels_real_approx.json is non-official digitized approximate data.
The count comparison is representative-energy total-count proxy, not a full
binned official T2K likelihood.
```

## Result

Representative total-count proxy after the active physical feature pullback
fix:

```text
count proxy dchi2_SM_minus_route_free = 0.018675569592343066
route_free_better_than_SM = true
```

Effective T2K profile penalty:

```text
penalty improvement vs nominal = -0.001801899694264697
```

Combined proxy:

```text
count proxy dchi2 = 0.018675569592343066
T2K penalty improvement = -0.001801899694264697
combined improvement proxy = 0.01687366989807837
route_free_better_than_SM_proxy = true
```

This is a proxy validation result, not a closure proof and not an official T2K
claim.

## Channel-Level Result

```text
T2K_app_FHC:
  E_rep = 0.4326550387596899 GeV
  P_SM = 0.04454783230624657
  P_route_free = 0.044557305
  ratio = 1.000212650
  dchi2 proxy = 0.012425578

T2K_app_RHC:
  E_rep = 0.522353714661407 GeV
  P_SM = 0.024626962466631312
  P_route_free = 0.024634945
  ratio = 1.000324149
  dchi2 proxy = 0.006648811

T2K_dis_FHC:
  E_rep = 0.9972698907956318 GeV
  P_SM = 0.804795182843955
  P_route_free = 0.804780424
  ratio = 0.999981662
  dchi2 proxy = -0.000666420

T2K_dis_RHC:
  E_rep = 1.2146350639578634 GeV
  P_SM = 0.8653313681405356
  P_route_free = 0.865319741
  ratio = 0.999986563
  dchi2 proxy = 0.000267601
```

Runtime trace/positivity remains healthy.

## Interpretation

The previous pre-fix validation was strongly negative because the active kernel
HS-normalized the SM feature pullback and erased the physical per-km magnitude
of `H_SM`. That failure is recorded in:

```text
WEAK_ROUTE_FREE_PHYSICAL_UNIT_HANDOFF_AUDIT_2026-05-08.md
```

The active physical feature pullback fix is recorded in:

```text
WEAK_ROUTE_FREE_PHYSICAL_FEATURE_PULLBACK_FIX_2026-05-08.md
```

The updated validation shows that the previous runaway is removed. It does not
prove full physics closure, because the result is still a representative-energy
proxy and broader physical validation remains open.

## Closure Separation

Core math closure:

- Still advanced, not complete.
- The theorem path remains internally gated and legacy-free.

Operational observable closure:

- Legacy-free validation adapter exists.
- The current physical-baseline output is near-SM and slightly positive on the
  representative proxy.

Benchmark result:

- Proxy slightly positive.
- Not official T2K claim.
- Not a tuning target.

## Remaining Open Circle

The next structural open circle is:

```text
broader validation of the physical feature pullback across T2K/NOvA/MINOS and
paper-level proof that the physical SM pullback, not the normalized direction
bundle, is the model-faithful exact-history object.
```

This must be derived from the kernel/energy-frame construction. It cannot be
introduced as a fitted damping scale.

## Verdict

Current label: route-free T2K validation proxy after physical feature pullback
fix.

Full physics closure: no.

Targeted boundary: first legacy-free T2K validation hook.

What was actually done: built and ran a legacy-free route-free T2K validation
adapter using clean PMNS baseline, representative energies, approximate count
proxy, and T2K profile penalty projection.

Legacy/heuristic residue: no legacy weak runner imports. The validation pack is
approximate and explicitly not official.

Does this directly serve closure: yes, because it validates that the physical
feature pullback removes the first physical-baseline runaway without adding a
benchmark-shaped suppressor.

Benchmark relevance: validation proxy only.
