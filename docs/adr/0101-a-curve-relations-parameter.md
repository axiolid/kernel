# 0101 — A curve relation's parameter

- **Status:** Accepted
- **Date:** 2026-11-06
- **Deciders:** Friedrich Schrödter
- **Supersedes:** —
- **Amends:** [0082](./0082-stations-measure-in-their-basis-curves-convention.md)

## Context

Issue #424 (consumer: openbimrs/ifc#693). A trim reads its selectors in the
parameter of the curve it trims, and an IFC sweep range on an
`IfcTrimmedCurve` circle directrix is angles of that circle. The reference
polyline compiler (#311, #317) trimmed an atomic curve only: a trim of a
trim, of a composite, of an offset or of a placed curve was refused, so a
directrix sampled as a polyline could not be compared with the swept one.

Three readers of the same relation each had a rule of their own:

- the sweep directrix (`crate::directrix`) reads a trim of a trim in its
  basis's parameter, a sweep range on a trimmed circle being angles of the
  circle, a closed conic wrapped across its seam;
- a station basis (ADR 0082, #285) read a trim of a relation as arc length
  along the relation, which differs on a trim of a trim;
- the polyline compiler had none.

## Decision

**D1. One parameter per relation.** Every reader takes the same one:

| Relation | Its parameter |
| --- | --- |
| a trim | its basis's parameter (ISO 10303-42 inheritance) |
| a composite | its 3D arc length from its start (ADR 0082) |
| an offset | its basis's parameter |
| an instance, a curve placed at a station | its source's parameter |
| an atomic curve | its own |

A trim of a relation keeps a span of that parameter. Where the carrier is a
closed conic or a trim of one the selectors are read modulo the period into
the inner trim's arc; elsewhere they must lie within the inner span, to the linear tolerance
along the curve: the tolerance over a certified upper bound of the carrier's
speed, in parameter units (`1/r` of a circle, `1/|d|` of a line, the larger
semi-axis of an ellipse, the evaluator's derivative bound of a B-spline, `1`
for a composite's arc length), so exporter noise passes as it does along
the curve. Where no bound is known, and in a station basis, which has no
options, the slack is `1e-12 * max(1, |x|)`, as the station measures admit a
distance. A full turn
ends where it starts: an end that lands on its start is its end when it is the
larger one asked, so `[pi, 2 pi]` of a full turn is its far half.
The outer trim's sense
reverses the polyline the span flattens to; the span itself is the inner
trim's.

**D2. A trim of a composite is cut through the station flattening.** That is
the one arc-length measure the kernel has, so a polyline cut lands on the
point a station reads at the same distance (within the arc-length
tolerance of the inverse). The pieces between the two distances are read
from `CompositeBasis::pieces_between`; each is flattened between the
native parameters the kernel reads at its start and end measures
(`StationPiece::native_span`) with the existing certified chord bounds. A
cut inside an ellipse or a B-spline piece lies off the distance asked by the
quadrature of its length; the bound adds that certified error
(`CompositeBasis::distance_interval_at`, width at most an eighth of the
chord budget): the part of the trimmed curve a polyline does not reach,
`max(0, upper(start) - start, end - lower(end))`.

**D3. The station basis reads a trim of a trim the same way.** This amends
ADR 0082 (its amendment of 2026-11-06): a trim of a trim, through curves
placed at stations, is read in the inner trim's basis's parameter instead of
as arc length along the inner trim. A trim of a trim of a composite reads
the composite's arc length.

**D4. Refused by name.** Each is an `UnsupportedInput` for the curve
evaluation, naming the case:

- a point or arc-length selector on a trim of an offset (#432);
- a trim of a composite measured in plan distance (elevated or banked
  pieces): its parameter would be a plan distance;
- a trim of a composite that ends inside an offset segment: an offset
  segment is measured by its own length, which is not read back to its
  basis's parameter;
- an offset of a trimmed composite cut inside a piece whose length is a
  quadrature: the certified error is along the basis, not along the offset;
- a trim of a composite holding an instanced curve, a parameter curve or a
  surface curve its p-curve governs: no arc length is measured along it.

A trimmed composite needs its joints within `JOINT_TOLERANCE` (`1e-9`
relative), as a station basis does, while an untrimmed one takes the
linear tolerance: a composite whose joints are a hair apart compiles
untrimmed and is refused, as a gap, when trimmed.

## Alternatives considered

| Option | Why not |
| --- | --- |
| Measure arc length a second time inside `polyline.rs` | Duplicates the certified lengths and would disagree with the stations on a quadrature piece. |
| Read a trim of a trim as arc length along the inner trim, as stations did | A 0..90 sweep range on an `IfcTrimmedCurve` circle directrix means 0..90 degrees of the circle, as the directrix reads it. |
| Keep the station reading and refuse the nested trim in a trimmed composite | Two readings of one relation: silent wrong geometry in whichever consumer reads it the other way. The maintainer decided one convention (F1). |

## Consequences

**Positive**

- A sampled directrix, a polyline and a station on one trim of a trim agree.
- A trim of a composite compiles with a certified bound, the cut included.

**Negative / costs**

- A station on a trim of a trim moves where the outer selectors were
  distances along the inner trim (a behaviour change in `axiolid-mesh-compile`,
  recorded in its changelog).

## Relation to existing code

- `crates/execution/compile/src/station/trim.rs`: the carrier and the span
  of a trim, shared by the polyline compiler and the station basis.
- `crates/execution/compile/src/polyline.rs`: `node`, `composite_window`.
- `crates/execution/compile/src/station/basis.rs`: `flatten_in`.
- `crates/algorithms/parametric/evaluate/src/station/composite.rs`:
  `StationPiece::native_span`, `CompositeBasis::distance_interval_at` and
  `end_points`.
- Tests `polyline_relation_trims.rs`, `station_trim_of_trim.rs`,
  `station_cut.rs`; probe `scripts/probe_polyline_relation_trims_mutants.py`.

## Amendment 2026-12-23: a closed composite is trimmed round its joint (#433)

D4 refused a trim of a closed composite whose selectors run against its sense, as it was
not decided whether it goes round. The polyline compiler alone refused it. A station took
the part between the two selectors, and so did a sweep, which ran along it backwards: the
part the trim leaves out.

- **Decision.** It goes round, as ISO 10303-42 has it for any closed basis and as a trim of
  a conic does here: from the first selector in the trim's sense, through the closing joint,
  to the second. The polyline, the stations and the directrix, sampled or in exact pieces,
  read it alike.
- **The span** ends past the length, `[y, x + L]`. A trim or a sweep range above it reads its
  parameters modulo the length into that span, as one above a trimmed circle does.
- **At the joint.** A selector on it, by either name, is the end of the curve that the trim
  runs to, and a trim from the joint to itself is the whole curve.
- **Closed** is a composite whose ends meet as its joints must: within `JOINT_TOLERANCE` for a
  polyline or a station, within the linear tolerance for a sweep. An open one keeps the
  part between its selectors.
- **Still refused.** A selector past the ends of the curve.
- **Tests and probe.** `closed_composite_trims.rs`; `scripts/probe_closing_joint_mutants.py`.

## Amendment 2026-12-23: points and arc lengths on a relation (#432)

A trim of a relation read only parameters. A file that states its trims by points, as one
exported from three-point arcs does, could not be read where the basis is a composite or a
trim.

- **Decision.** The three readers find a selector's parameter by one function. A relation
  that has another curve's parameter hands the selector to it, a point carried back by the
  placement: a trim to its basis, a placed curve to its source, a surface curve to its 3D
  curve. An atomic curve resolves it as it does its own. A composite's parameter is its arc
  length, so an arc length is one, and a point is found on its pieces.
- **An arc length** runs from the basis's start in the trim's sense, as on an atomic curve,
  and against the sense from the end of a closed composite.
- **A point** is on the curve within the tolerance, or refused, and never projected. Where
  pieces meet it is one distance, and on the closing joint the start. One the curve passes
  twice is refused by name, as it names no one distance.
- **Which selector** is read follows the preference as on an atomic curve. A Cartesian
  preference on a relation was refused with a parameter beside it; the parameter is now
  read where the point is not on the curve.
- **Still refused.** On an offset: a length along it is its own and a point of it is none
  of its basis. A length through an instance that scales, and a composite no arc length
  runs along.
- **Tests and probe.** `closed_composite_trims.rs`, which compares each with the same trim
  stated by parameters, for every reader; `scripts/probe_relation_selectors_mutants.py`.

## Amendment 2026-12-23: a closed polyline or B-spline is trimmed round its seam (#524)

The amendments above left one closed curve out: a polyline or a B-spline trimmed by itself.
Selectors against the sense named the part between them, for every reader and without a word.

- **Decision.** It goes round through the seam, with the same span: `[y, x + P]` for the
  period `P` of the curve's own parameter, read modulo `P` by a trim or a sweep range above
  it. A conic is evaluated past its domain and these curves are not, so each reader cuts the
  span at the seam into two parts that join there (`station/seam.rs`).
- **Closed** is a curve that ends where it starts, within the tolerance of a composite's
  joints. The declared flag is not read. A polyline marked closed ends on its first point by
  what the flag means, one that repeats its first point is closed without it, and a B-spline
  marked closed whose ends do not meet is read as open. Refusing the last was rejected: its
  geometry is well defined, and a trim along the sense of it was always read.
- **An arc length** against the sense runs back from the end of the curve, as on a composite.
- **A point** on a polyline is inverted as a B-spline's is. The seam of a closed polyline is its
  start, as either end reads the same, unless the curve passes it again. The seam of a
  B-spline named by a point stays refused as ambiguous: its inversion does not tell the two
  ends from a third pass.
- **Carried conics.** A sweep along a trim of a circle that a surface curve or a placement
  carries sorted the two angles, and now crosses the seam.
- **The deviation report** of a sweep round a B-spline's seam is unbounded by name: the seam may
  be a corner, and the smooth sweep's bound is stated for one span.
- **Tests and probe.** `closed_curve_trims.rs`; `scripts/probe_seam_trims_mutants.py`.
