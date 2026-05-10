# Weak Route-Free Broad Validation

Date: 2026-05-08

Protocol: `CLOSURE_ONLY_PROTOCOL.md`

## Status

Current label: route-free broad validation proxy after physical feature
pullback fix and runtime/correlation diagnostic separation.

Full physics closure: no.

Benchmark relevance: validation/falsification only.

## Adapter

Script:

```text
tmp_route_free_broad_validation_adapter.py
```

Output:

```text
out/weak_batch17_eval_20260401/route_free_broad_validation_adapter.json
```

Canonical model entrypoint:

```text
weak_route_free_active_theorem_path_v1.propagate_intrinsic_route_free_energy_frame_runtime
```

Legacy weak runner:

```text
not used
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

## Packs

```text
NOvA  = nova_channels_official_merged_v1.json
MINOS = minos_channels_hybrid_v1.json
T2K   = t2k_channels_real_approx.json
```

Data limitations:

```text
NOvA pack is a local public-release-derived JSON proxy, not a full official likelihood.
MINOS hybrid pack includes provisional sibling channels; only MINOS_dis_FHC is explicit/current.
T2K pack is a non-official digitized approximate pack.
All count comparisons use representative-energy signal-only scaling, not full binned likelihoods.
```

Numerical grid:

```text
points = 33
```

This is a numerical-stability grid for long-baseline matrix exponentials, not a
fitted physics parameter.

## Combined Result

```text
NOvA count dchi2 = -0.00011852164073111737
MINOS count dchi2 = -0.00034628683251547443
T2K count dchi2 = 0.007327815842558039

total count dchi2 = 0.006863007369311447
T2K penalty improvement = -0.001801899694264697

combined count plus T2K penalty improvement = 0.00506110767504675
route_free_better_than_sm_proxy = true
```

This is a very small positive proxy result. It is not an official experimental
claim and not a full closure proof.

## Channel Results

NOvA:

```text
NOvA_app_FHC
  E = 10.598650 GeV
  P_SM = 0.000712804
  P_route_free = 0.000712828
  ratio = 1.000033904
  dchi2 = -0.000177403

NOvA_app_RHC
  E = 11.173943 GeV
  P_SM = 0.000612571
  P_route_free = 0.000612592
  ratio = 1.000035523
  dchi2 = -0.000006646

NOvA_dis_FHC
  E = 2.491254 GeV
  P_SM = 0.767639096
  P_route_free = 0.767634741
  ratio = 0.999994327
  dchi2 = 0.000070930

NOvA_dis_RHC
  E = 2.666396 GeV
  P_SM = 0.794962143
  P_route_free = 0.794957992
  ratio = 0.999994779
  dchi2 = -0.000005402
```

MINOS:

```text
MINOS_dis_FHC
  E = 4.281287 GeV
  P_SM = 0.931083778
  P_route_free = 0.931081694
  ratio = 0.999997762
  dchi2 = 0.000320453

MINOS_app_FHC
  E = 4.302817 GeV
  P_SM = 0.003591483
  P_route_free = 0.003591614
  ratio = 1.000036525
  dchi2 = -0.000379963

MINOS_app_RHC
  E = 4.360434 GeV
  P_SM = 0.003153676
  P_route_free = 0.003153804
  ratio = 1.000040564
  dchi2 = -0.000316456

MINOS_dis_RHC
  E = 6.572504 GeV
  P_SM = 0.970357497
  P_route_free = 0.970356537
  ratio = 0.999999011
  dchi2 = 0.000029679
```

T2K:

```text
T2K_app_FHC
  E = 0.432655 GeV
  P_SM = 0.044547832
  P_route_free = 0.044551668
  ratio = 1.000086109
  dchi2 = 0.005033502

T2K_app_RHC
  E = 0.522354 GeV
  P_SM = 0.024626962
  P_route_free = 0.024630091
  ratio = 1.000127041
  dchi2 = 0.002607197

T2K_dis_FHC
  E = 0.997270 GeV
  P_SM = 0.804795183
  P_route_free = 0.804783517
  ratio = 0.999985505
  dchi2 = -0.000526763

T2K_dis_RHC
  E = 1.214635 GeV
  P_SM = 0.865331368
  P_route_free = 0.865322075
  ratio = 0.999989260
  dchi2 = 0.000213881
```

## Interpretation

The physical feature pullback fix removes the earlier appearance runaway. In
this broad representative-energy proxy, route-free probabilities remain very
close to SM and the combined count plus T2K penalty proxy is slightly positive.

This does not establish full physics closure because:

```text
the validation is representative-energy, not full binned likelihood;
MINOS sibling channels are provisional;
NOvA/T2K packs are local proxy packs;
the production-grade numerical step-control theorem is still incomplete.
```

The current result is nevertheless useful: it no longer falsifies the active
route-free path at the first physical-baseline validation layer.

## Remaining Open Circles

1. Replace representative-energy validation with full binned convolution where
   official pack information supports it.
2. Upgrade the finite-step runtime to a production-grade adaptive/stable
   exponential implementation and record a physical-baseline step-control
   theorem.
3. Validate official or better-curated NOvA/MINOS/T2K likelihood proxies.
4. If non-SM improvement is required, derive it from the exact-history
   substrate law or kernel transport, not from benchmark fitting.

## Verdict

Current label: broad validation proxy slightly positive after physical feature
pullback fix.

Full physics closure: no.

What was actually done: ran a legacy-free route-free validation proxy across
NOvA, MINOS, and T2K using the canonical active theorem runtime.

Legacy/heuristic residue: no legacy weak runner. Validation packs are proxy
data artifacts and are not part of the active solution path.

Does this directly serve closure: yes. It checks whether the active theorem path
survives broader physical-baseline validation after the structural unit fix.

Benchmark relevance: validation/falsification only.
