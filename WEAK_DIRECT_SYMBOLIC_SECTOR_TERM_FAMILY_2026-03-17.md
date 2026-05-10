# Weak Direct Symbolic Sector Term Family 2026-03-17

## Scope

This note records the step in which the running weak direct-symbolic total
quadratic term family was lifted into explicit uploaded-style sector term
families:

- `H_CT`,
- `H_RT`,
- `H_bubble`,
- `H_plane`,
- `H_coup`,
- `H_mis`.

The new module is:

- [weak_uploaded_hsub_direct_symbolic_sector_term_family_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_direct_symbolic_sector_term_family_v1.py)

and it now feeds:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The running weak direct-symbolic path no longer stops at a total quadratic term
family only.

It is now explicitly sectorized into uploaded-style sector term families for
the current running coordinate graph:

- CT-like edge sector,
- RT-like relay sector,
- bubble sector,
- plane/order sector,
- coupling sector,
- mismatch remainder sector.

## What this closes

This closes the following claim:

`The current running weak direct-symbolic path should be explicitly decomposable into uploaded-style sector term families, not only into a total quadratic term family.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the theorem-level literal uploaded H_sub sector term family on the complete substrate graph.`

The current closure is:

- direct-symbolic,
- total-term-family explicit,
- sector-term-family explicit,

but still not the theorem-level literal uploaded `H_sub` term family on the
complete substrate graph.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_direct_symbolic_sector_term_family_v1.py weak_clean_exact_bridge_v1.py` passed.

### Exact reconstruction

Against the previous direct-symbolic total term-family path:

- `max diff = 0.0`

So the sector sum exactly reconstructs the current total running path.

Observed example counts in the tested snapshot:

- `K_CT` diagonal terms: `48`
- `K_RT` diagonal terms: `104`
- `K_bubble` diagonal terms: `18`
- `K_plane` diagonal terms: `18`
- `K_coup` off-diagonal terms: `3540`
- `K_mis` off-diagonal terms: `0`

### End-to-end weak sanity

- MINOS direct strict-cycle check remained `dchi2 = +0.036`

The completed MINOS sanity took about `1199 s`.

The full NOvA low-resolution rerun was not repeated in this turn because the
sector sum reconstructs the previous total path exactly.

## Updated honesty boundary

Correct statement:

`Weak now has explicit uploaded-style sector term families for the current running direct-symbolic full-graph path.`

Still incorrect statement:

`Weak now has the theorem-level literal uploaded H_sub sector term family on the complete substrate graph.`
