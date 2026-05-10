# Weak Direct Symbolic Full-Graph Generator 2026-03-17

## Scope

This note records the step in which the running weak full-graph path was moved
off the purely reconstructive chain and onto a direct symbolic full-graph
generator built from primitive reduced weak formulas plus explicit
uploaded-style coordinate lifts.

The new module is:

- [weak_uploaded_hsub_direct_symbolic_full_graph_generator_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_uploaded_hsub_direct_symbolic_full_graph_generator_v1.py)

and it now feeds:

- [weak_clean_exact_bridge_v1.py](/C:/Dropbox/projects/new_master_equation_with_gauga_structure_test_git/weak_clean_exact_bridge_v1.py)

## What changed

The running weak full-graph path no longer needs to pass through the full
reconstructive stack

- direct finite graph,
- complete skeleton,
- pairwise-potential skeleton,
- literal-term reconstruction

to produce the current running weak blocks.

Instead, the current running full-graph object is now generated directly from:

1. primitive reduced weak formulas,
2. the explicit local coordinate lift,
3. the explicit uploaded-style full graph/spec,
4. a direct symbolic extra-coordinate term family.

## What this closes

This closes the following claim:

`The current running weak full-graph path should have a direct symbolic generator from primitive reduced formulas and explicit coordinate lifts, rather than relying only on a reconstructive builder chain.`

That is now true.

## What this does not close

This still does **not** mean:

`Weak now has the literal symbolic Hessian of the complete uploaded substrate graph.`

The current closure is:

- direct-symbolic at the running weak full-graph level,
- benchmark-preserving,
- less reconstructive than before,

but still not the unique theorem-level literal symbolic Hessian on the complete
uploaded substrate graph.

## Validation

### Compile

- `python -m py_compile weak_uploaded_hsub_direct_symbolic_full_graph_generator_v1.py weak_clean_exact_bridge_v1.py` passed.

### Reduced-block comparison

Against the previous literal-term full-graph path, the current running reduced
blocks differ only at a tiny level:

- `max reduced-block diff = 8.470098284066898e-06`

The mode-observable smoke remained stable.

### End-to-end weak sanity

Current weak behavior remained unchanged:

- MINOS direct strict-cycle check: `dchi2 = +0.036`
- NOvA low-resolution strict-cycle sanity: `dchi2_NOvA = +5.685`

So the new direct symbolic full-graph generator preserves the current running
weak path.

## Cost

This is still expensive, but materially better than the previous
literal-term-assembled running path.

Observed sanity timings in this turn:

- MINOS direct strict-cycle sanity: about `394 s`
- NOvA low-resolution strict-cycle sanity: about `927 s`

## Updated honesty boundary

Correct statement:

`Weak now has a direct symbolic running full-graph generator built from primitive reduced formulas and explicit uploaded-style coordinate lifts.`

Still incorrect statement:

`Weak now has the literal symbolic Hessian of the complete uploaded substrate graph.`
