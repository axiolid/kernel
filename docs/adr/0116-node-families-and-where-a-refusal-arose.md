# 0116 — Node families, side tables and where a refusal arose

- **Status:** Accepted
- **Date:** 2026-12-23
- **Deciders:** maintainer
- **Supersedes:** —

## Context

An importer lowers a source model into a `GeometryGraph` and compiles it. Three things
were missing (#211, #212).

- Whether every node family compiles or is refused was not known: the enums are
  `#[non_exhaustive]`, a compiler ends in a catch-all arm, and nothing listed the
  families. The mesh compiler's arm named an operation (`CurveEvaluation`), not the
  family.
- A refusal did not say at which node it arose. In a building's graph of thousands of
  nodes "surface of revolution" names nothing.
- Every importer kept its own map from nodes to source entities, with nothing to stop
  a handle of another graph from reading an entry.

The graph names no source and must not (ADR 0009, 0036).

## Decision

- **`NodeFamily`** in `axiolid-model`: a value per variant of `GeometryNode`, and of the
  relations and operations in it, with a name and `NodeFamily::ALL`. One macro generates
  the enum, the names and the list; `family()` matches without a catch-all in the crate
  that owns the enums, so a variant without a family does not compile.
- **Both compilers name what they refuse** by that name, as `UnsupportedInput`.
  `tests/node_families.rs` has a node of every family and says what each compiler makes
  of it. A new family fails there until someone decides.
- **`GeometryGraph::reachable(roots)`** walks what the roots are built from, each node
  once, after those it refers to.
- **`NodeTable<T>`** maps nodes of one graph to values and refuses a node of another.
- **`compile_mesh_located` and `compile_exact_located`** return a `Refusal`: the error
  and the node that was being compiled. The error is the one the other entry points
  return, unchanged.

## Alternatives considered

| Option | Why not |
| --- | --- |
| A visitor trait with a method per family | Thirty default methods to say what a `match` says, and a new family is ignored without a word. |
| The node in `GeomError` | The contracts crate does not know the graph, and every consumer that matches on an error would find it wrapped. |
| A callback in the options | It would run for every compile, and options are values compared and cloned. |
| Provenance as a field of the node | The graph would carry its sources, compare unequal for them and put them on the wire. |
| A bounding box compiled to a box | It is a statement about a body, not one. |

## Consequences

**Positive**

- An importer reports the source entity of a refusal, and tests its own lowering against
  `NodeFamily::ALL`.

**Negative / costs**

- The mesh compiler's refusal of a node that is no body is `UnsupportedInput`, where it
  was `Unsupported`; the operation is the same.
- A refusal of what a node reads in place (its profile, its directrix) is the node's.
- `SOLID_FAMILY_NAMES` has one name more: a spine with sections at stations has its own.

## Relation to existing code

`crates/representations/modeling/graph/src/{family,table,graph}.rs`,
`crates/execution/compile/src/{refusal,compiler,exact}.rs`,
`scripts/probe_node_families_mutants.py`.
