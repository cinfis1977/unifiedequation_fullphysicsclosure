# Shared Aux V2 Common Scan Signfix v1

- low-res weak scan grid: `[0.0, 0.5, 1.0, 1.5]`
- best common scale: `1.5`
- exact strong bridge mode: `exact_full_closure_v2_operator`
- exact strong bridge sign fix: `A_locked -> -A_locked` inside the explicit additive `chi_geo` path

## Scan

- scale=0.0: weak_total=-0.341623, strong_total=+1.463255, combined_total=+1.121632
- scale=0.5: weak_total=+0.478377, strong_total=+1.479100, combined_total=+1.957477
- scale=1.0: weak_total=+2.653377, strong_total=+1.494270, combined_total=+4.147647
- scale=1.5: weak_total=+5.323377, strong_total=+1.508761, combined_total=+6.832138

## Frozen Point

- weak medium-res total: `+5.175377`
- strong total: `+1.508761`
- combined frozen total: `+6.684138`

## Reading

The exact strong bridge remained slightly negative until the additive-bridge sign
convention was checked directly. With the same external locked point
`A_locked = -0.003`, the explicit additive `chi_geo` path requires the opposite
internal sign relative to the older source-modulated hook. After that fix:

- strong becomes benchmark-positive on its own
- the shared common-scale scan remains monotone in `aux_v2_scale`
- the combined weak+strong frozen point is now clearly positive
