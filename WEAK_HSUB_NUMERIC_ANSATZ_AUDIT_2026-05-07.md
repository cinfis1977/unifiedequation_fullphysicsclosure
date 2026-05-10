# Weak H_sub Numeric Ansatz Audit

Current label: uploaded full-graph H_sub stack contains active numeric ansatz residue

Full physics closure? no

Targeted open circle:
- whether the uploaded weak full-graph H_sub construction is already legacy-free and model-faithful

## Finding

It is not already theorem-level closure.

The active H_sub construction contains hardcoded numerical profiles and coefficient laws in multiple layers:

```text
weak_clean_physical_topology_v1.py
weak_uploaded_hsub_direct_finite_full_graph_hessian_v1.py
weak_uploaded_hsub_complete_full_graph_hessian_skeleton_v1.py
weak_uploaded_hsub_direct_symbolic_primitive_source_term_family_v1.py
weak_uploaded_hsub_direct_symbolic_source_resolved_term_family_v1.py
```

These coefficients enter the active kernel path through:

```text
_quadratic_kernel
  -> build_complete_full_graph_primitive_source_term_family_hsub_blocks
  -> build_complete_full_graph_hessian_skeleton_blocks
  -> build_direct_symbolic_primitive_source_term_family_hsub_blocks
```

## Examples Of Active Numeric Ansatz Residue

Static topology:

```text
appearance weights: [0.26, 0.18, 0.16, 0.14, 0.14, 0.12]
disappearance weights: [0.16, 0.14, 0.24, 0.12, 0.22, 0.12]
locks, gate phases, holonomy phases, orientation table
```

Finite graph projection profiles:

```text
route edge profile: [0.48, 0.34, 0.24, 0.16, 0.16, 0.24, 0.34, 0.48]
relay profile: [0.58, 0.42, 0.42, 0.58]
orthogonal penalties: 1.20, 0.07, 3.40
```

Complete graph skeleton profiles:

```text
secondary bubble profile: 0.42
relay pair profiles: [0.58, 0.42, 0.42, 0.58], [0.46, 0.54, 0.54, 0.46]
fixed couplings such as 1.45, -0.18, -0.31, -0.05, -0.03
fixed damping/mass terms such as 1.12, 0.045, 0.010
```

Primitive source sector laws:

```text
K_bubble = 1.10 + 0.18 aux + 0.08 delay^2 + 0.05 lock
Gamma_bubble = 0.038 + 0.012 aux + 0.006 lock
relay diagonal = 0.62 + 0.12 coherence + 0.08 sheet + 0.05(...)
relay offdiagonal = -(0.010 + 0.008 coherence + 0.004 gate + 0.003 holo)
```

These numbers may be operationally useful, but they are not derived from the exact-history equations in the current code.

## Closure Consequence

The weak stack is not yet `legacy-free, model-faithful, full physics -> math closure`.

The connection bug was a representation error. The remaining problem is deeper: the microscopic quadratic kernel is not yet derived from a closed weak variational/operator principle. It is still assembled from scripted graph ansatz coefficients.

## Minimum Acceptable Replacement

A theorem-level weak H_sub construction must specify:

- a primitive state space and inner product
- an action, quadratic form, or generator from which `M`, `Gamma`, `B`, and `K` follow
- a Schur-complement split into edge/environment sectors that does not depend on channel-specific fitted route tables
- appearance/disappearance selectors derived from physical source/target projectors or exact operator blocks
- any numerical constants fixed by normalization, symmetry, conservation, dimensional analysis, or a declared physical coupling, not by benchmark behavior

## Rejected Directions

- retune the existing coefficient tables
- replace the topology table with another hand-authored route table
- keep scripted graph coefficients and call them exact-history closure
- use benchmark pass/fail to select coefficients

## Acceptable Next Work

The next closure-only step is to derive a route-free weak quadratic kernel skeleton:

```text
S_2[x] = 1/2 <dot x, M(x) dot x>
       + 1/2 <x, K(x) x>
       + <dot x, B(x) x>
       + dissipative positive form Gamma(x)
```

with all four forms generated from graph incidence, projectors, substrate state, and weak symmetry constraints.

Only after that derivation exists should code be written against it.

Core math closure:
- not closed
- the H_sub generator itself remains open

Operational observable closure:
- not closed
- fixed-flavor output after connection cancellation is not enough

Benchmark result:
- validation/falsification only
- irrelevant for closing this ansatz residue
