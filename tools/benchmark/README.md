# axiolid-benchmark

The kernel's own measurement system: deterministic workloads with a ground truth
derived from how they were built, validation that every benchmark must pass
before its number counts, wall-clock and instruction-count benchmarks, and
tests that assert how cost grows. It measures this kernel only. Comparison
against OCCT, CGAL, Manifold, ifc-lite and Truck lives in the sibling
`benchmarks` repository, which can point at any kernel checkout and compare a
base against a head. The crate is in the `tools` layer and is never published,
so it stays out of the release.

## Layout

| Path | What it answers |
| --- | --- |
| `src/workload.rs` | Seeded inputs with derived ground truth, byte-identical on every machine |
| `src/validate.rs` | The correctness checks a result must pass before it is reported |
| `src/dataset.rs` | Small inputs that once broke something, built in code with the reason beside them |
| `benches/micro.rs` | Where wall-clock time goes (criterion) |
| `benches/regression.rs` | Instruction counts under callgrind (iai-callgrind), the CI regression signal |
| `benches/scenario.rs` | End-to-end cost through the public `axiolid::application` facade |
| `benches/audit.rs` | How the mesh audit scales with triangle count |
| `benches/exact_openings.rs` | Cost per placed opening cut exactly from a placed wall, by openings already cut (#228) |
| `benches/cone_apex.rs` | A block cut exactly from a cone past its axis, from a millimetre to a nanometre, whose sides cut it in hyperbolas that turn within that (#521) |
| `benches/inverted_edges.rs` | A face ruled between a wide arc and one of radius 0.03, meshed without pcurves: its edges need samples a hundred times as close at one end as at the other (#497) |
| `benches/boundary_distance.rs` | Exact boundary distance between building elements that touch or cross, and a control pair apart (#273); the same pairs at georeferenced coordinates (450012, 5599993), and two regular 8- and 128-gon prisms 1.1 m apart at the origin and there (#318) |
| `benches/minkowski_plan.rs` | Time and peak memory of the exact Minkowski sum and erosion of a floor's walls by a 0.9 m square, against corner count (#292) |
| `benches/minkowski_furniture.rs` | Time, peak memory and result hash of the exact Minkowski sum and erosion of furniture outlines by a 1.7 m by 0.9 m rectangle, axis-aligned and turned, against corner count (#344) |
| `benches/disc_erosion.rs` | Time and peak memory of the inner and outer disc erosions of a room whose walls carry 0.5 mm teeth or exactly collinear corners, at 102, 602 and 1,202 corners, beside the plain rectangle (#323); and of the erosions and dilations of the toothed room and of the same ring as a hole, at 2,402, 5,002 and 10,002 corners (#330) |
| `benches/triangulate_points.rs` | Planar Delaunay triangulation of 1k to 16k random points, whose growth shows the adjacency is maintained locally (#268) |
| `benches/triangulate_constraints.rs` | Planar triangulation of a jittered grid of 10k and 50k points with 4,950 and 12,432 zigzag breaklines, whose constraint recovery follows the edges a constraint crosses (#355) |
| `benches/certified_length.rs` | Certified joint distances along an offset by distances beside an ellipse at window tolerances, `1e-6` to `1e-9` (#307) |
| `benches/overlay_soup.rs` | The exact union of soups whose rings share no edges (2,000 random triangles, two 1000-gons) and of two meshes given as soups, against the grid backend `i_overlay` (#218) |
| `benches/boolean_deviation.rs` | A boolean's mesh with and without its measured deviation report, for an all-planar wall less two doors, measured in both directions (#329), a wall with a round window (#314), a box intersected with a bent tube that meets its face obliquely (#380), and a wall whose top is warped by 0.02 mm less an opening flush with its sides or 0.03 mm out of them (#525, #526) |
| `benches/overlay_slender.rs` | The plan footprint of `k` = 100, 200, 400 overlapping slender boxes: the soup's union with itself and its intersection with a 5 cm square, against `k` (#315) |
| `benches/shared_volumes.rs` | The certified volume a column of 44 to 4,028 triangles shares with each of 200 small ones, both checked on every call and each prepared once (#527) |
| `benches/bvh_external.rs` | `axiolid_spatial::Bvh` beside the `bvh` crate, one core each: build, 2,000 box, ray and nearest questions and all overlapping pairs over 50,000 boxes, spread evenly, crowded, and in slivers and clusters that a split at the median cannot part; both have to find the same first (#205) |
| `benches/field_sampling.rs` | A layered field over a hall with 20,000 to 1,000,000 triangles of ground at cells of 0.25 m, row by row, and beside every triangle at every cell on the smallest; `--features field-parallel` for all cores (#210) |
| `tests/scaling.rs` | Growth rate asserted from operation counts, run by `cargo test` |
| `examples/filter_probe.rs` | Which `orient3d` inputs actually escalate past the floating-point filter |
| `examples/grouping_probe.rs` | How much independent work the grouped wall subtraction exposes |

## Running

```bash
cargo bench -p axiolid-benchmark --bench micro      # wall clock
cargo bench -p axiolid-benchmark --bench scenario   # end to end
cargo bench -p axiolid-benchmark --bench exact_openings  # exact placed openings
cargo bench -p axiolid-benchmark --bench cone_apex  # a cone cut past its axis
cargo bench -p axiolid-benchmark --bench inverted_edges  # a face without pcurves on a pivoting ruling
cargo bench -p axiolid-benchmark --bench boundary_distance  # touching elements
cargo bench -p axiolid-benchmark --bench minkowski_plan  # plan morphology, time and peak memory
cargo bench -p axiolid-benchmark --bench minkowski_furniture  # furniture morphology, time, memory, hash
cargo bench -p axiolid-benchmark --bench disc_erosion  # disc erosions and dilations of toothed walls, time and peak memory
cargo bench -p axiolid-benchmark --bench triangulate_points  # planar triangulation against point count
cargo bench -p axiolid-benchmark --bench triangulate_constraints  # constrained triangulation of breaklines, wall clock
cargo bench -p axiolid-benchmark --bench overlay_soup  # exact soup unions against the grid backend
cargo bench -p axiolid-benchmark --bench overlay_slender  # overlapping slender parts against their count
cargo bench -p axiolid-benchmark --bench certified_length  # certified lengths at window tolerances
cargo bench -p axiolid-benchmark --bench boolean_deviation  # a boolean's measured deviation report
cargo bench -p axiolid-benchmark --bench shared_volumes  # one body's volumes shared with many
cargo bench -p axiolid-benchmark --bench bvh_external  # the bounding volume hierarchy beside another
cargo bench -p axiolid-benchmark --bench field_sampling  # a layered field over a large mesh
scripts/bench-regression.sh                         # instruction counts
cargo test -p axiolid-benchmark                     # scaling assertions
```

`scripts/bench-regression.sh` needs valgrind and an `iai-callgrind-runner`
whose version equals the `iai-callgrind` version in `Cargo.toml`. It skips
cleanly when either is missing:

```bash
sudo apt-get install valgrind
cargo install iai-callgrind-runner --version 0.16.1
```

On every pull request, `.github/workflows/performance.yml` runs the regression
benchmarks on the base commit and on the head, so the base is measured on the
same runner rather than read from a recorded baseline.

## Method

- **An unvalidated result is not a measurement.** A kernel that declines the
  work, fails silently, or is optimised away looks fast. Every case checks its
  output against the ground truth from `src/workload.rs` and fails instead of
  reporting a fast wrong answer.
- **Instruction count shows regressions, not speed.** It ignores cache
  behaviour and memory latency, so a change can remove instructions and still
  run slower. Before claiming a speedup, confirm it in wall clock and in cache
  counters (`valgrind --tool=cachegrind` or `callgrind_annotate`).
- **Wall clock is not a gate.** Frequency scaling and noisy neighbours move it
  by more than most real regressions.
- **Ask the predicate, don't guess the input.** A near-degenerate `orient3d`
  case built by shrinking an offset does not escalate, because the filter's
  error bound shrinks with it. Run `examples/filter_probe.rs` before adding a
  predicate case that claims to exercise the exact path.
- **Re-run a probe before assuming parallelism.** On the wall workload,
  `examples/grouping_probe.rs` shows 4 to 256 disjoint openings fuse into one
  group, so parallelism across groups gains nothing there.
