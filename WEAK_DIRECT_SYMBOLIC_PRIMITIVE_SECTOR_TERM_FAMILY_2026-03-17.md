# Weak Direct Symbolic Primitive Sector Term Family 2026-03-17

## Scope

This note records the step in which the running weak direct-symbolic
uploaded-style sector term family stopped being only a post-hoc masking of the
current total term family.

The new module is:

- [weak_uploaded_hsub_direct_symbolic_primitive_sector_term_family_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_direct_symbolic_primitive_sector_term_family_v1.py)

and it now feeds:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The current running weak direct-symbolic sector term family is now assembled
from primitive pieces:

- local-lifted CT / bubble / plane / RT / coupling sectors,
- explicit full-graph orthogonal-support remainder routed to `H_mis`,
- primitive extra-symbolic secondary-bubble terms,
- primitive extra-symbolic relay-pair terms.

So the current running weak path no longer obtains its sector term families only
by masking a total matrix after the fact.

## What this closes

This closes the following claim:

`The current running weak uploaded-style sector term family should be buildable from primitive sector contributions, not only from a post-hoc decomposition of the total direct-symbolic term family.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the theorem-level literal uploaded H_sub sector term family on the complete substrate graph.`

The current closure is:

- direct-symbolic,
- primitive-sector-built for the current running finite graph,
- still not the theorem-level literal uploaded `H_sub` term family on the
  complete substrate graph.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_direct_symbolic_primitive_sector_term_family_v1.py weak_clean_exact_bridge_v1.py` passed.

### Exact reconstruction against the current direct-symbolic running path

Against the direct-symbolic full-graph generator:

- `max total/full-block diff = 0.0`
- `max reduced running-block diff = 0.0`

So the primitive sector builder exactly reconstructs the current running
direct-symbolic weak path.

Against the previous post-hoc sector-term-family builder:

- reduced running blocks still match exactly,
- but `B_full` differs at `4.41e-4` because the old post-hoc sectorization did
  not exactly reconstruct that full matrix.

So the new primitive sector path is more literal at the current running
full-matrix level while preserving the actual running reduced weak blocks.

### End-to-end weak sanity

- MINOS direct strict-cycle check remained `dchi2 = +0.036`

The completed MINOS sanity took about `948 s`.

The full NOvA low-resolution rerun was not repeated in this turn because the
running reduced weak blocks are exactly preserved.

## Updated honesty boundary

Correct statement:

`Weak now has explicit uploaded-style sector term families for the current running direct-symbolic full-graph path, assembled from primitive sector contributions rather than only from post-hoc total-matrix masking.`

Still incorrect statement:

`Weak now has the theorem-level literal uploaded H_sub sector term family on the complete substrate graph.`
