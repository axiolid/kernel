//! Sections on the binary64 grid (#435): whatever the frame, the returned
//! rings and chains lie as the exact ones do, up to what has no width left.
//!
//! The checks here know nothing of how the section was made. They read the
//! returned coordinates with `orient2d`, which is exact on them.

use axiolid_contracts::{ExecutionOptions, GeomError, Sign};
use axiolid_core::{Frame3, Point2, Point3, Tolerance, Vec3};
use axiolid_dispatch::MeshPlaneSectionRegistry;
use axiolid_mesh::TriMesh;
use axiolid_mesh_section_contract::{
    CutRegionLimits, InPlaneSide, PlaneSection, RegionLimits, SectionLimits, SectionRequest,
    SectionRole,
};
use axiolid_reference::{orient2d, ScalarSection};

type Span = (f64, f64);

/// Boxes as separate shells of one mesh.
fn boxes(parts: &[[Span; 3]]) -> TriMesh {
    let mut positions = Vec::new();
    let mut indices: Vec<u32> = Vec::new();
    for &[x, y, z] in parts {
        let base = positions.len() as u32;
        for z in [z.0, z.1] {
            for (x, y) in [(x.0, y.0), (x.1, y.0), (x.1, y.1), (x.0, y.1)] {
                positions.push(Point3::new(x, y, z));
            }
        }
        indices.extend(
            [
                0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4, 1, 2, 6, 1, 6, 5, 2, 3, 7, 2,
                7, 6, 3, 0, 4, 3, 4, 7,
            ]
            .map(|index: u32| index + base),
        );
    }
    TriMesh::new(positions, indices)
}

/// A solid over `x` by `y` whose top steps down from `z.1` to `step` at
/// `middle`, appended to `mesh`. The plane through the step meets it in a
/// region and a cut that ends on it.
fn push_step(mesh: &mut TriMesh, x: Span, y: Span, z: Span, (middle, step): Span) {
    let base = mesh.positions.len() as u32;
    let profile = [
        (x.0, z.0),
        (x.1, z.0),
        (x.1, step),
        (middle, step),
        (middle, z.1),
        (x.0, z.1),
    ];
    for y in [y.0, y.1] {
        let side = profile.iter().map(|&(x, z)| Point3::new(x, y, z));
        mesh.positions.extend(side);
    }
    for i in 1..5 {
        let caps = [0, i, i + 1, 6, 6 + i + 1, 6 + i];
        mesh.indices.extend(caps.map(|index| index + base));
    }
    for i in 0..6 {
        let j = (i + 1) % 6;
        let wall = [i, 6 + j, j, i, 6 + i, 6 + j];
        mesh.indices.extend(wall.map(|index| index + base));
    }
}

/// A horizontal plane at `z`, turned by `angle` about the vertical.
fn turned(angle: f64, origin: Point3) -> Frame3 {
    let (s, c) = angle.sin_cos();
    Frame3 {
        origin,
        x: Vec3::new(c, s, 0.0),
        y: Vec3::new(-s, c, 0.0),
        z: Vec3::Z,
    }
}

fn section(mesh: &TriMesh, frame: Frame3, role: SectionRole) -> Result<PlaneSection, GeomError> {
    let mut request = SectionRequest::new(
        frame,
        SectionLimits::new(100_000, 100_000, 100_000, 10_000),
        RegionLimits::new(10_000, 100_000, 10_000_000),
    )
    .with_role(role);
    if role == SectionRole::Solid {
        request = request.with_cut_regions(CutRegionLimits::new(10_000, 100_000, 10_000_000));
    }
    let mut registry = MeshPlaneSectionRegistry::new();
    registry.register(0, ScalarSection::new());
    let options = ExecutionOptions::new(Tolerance::new(1e-9, 1e-9).expect("tolerance"));
    registry.section_request(mesh, &request, &options)
}

fn turn(a: Point2, b: Point2, c: Point2) -> Sign {
    orient2d(a, b, c).sign().expect("exact")
}

/// Whether collinear `p` lies strictly inside `a`-`b`.
fn inside(a: Point2, b: Point2, p: Point2) -> bool {
    let key = |p: Point2| (p.x, p.y);
    let (low, high) = if key(a) < key(b) { (a, b) } else { (b, a) };
    key(low) < key(p) && key(p) < key(high)
}

/// The edges of a ring.
fn edges(ring: &[Point2]) -> impl Iterator<Item = (Point2, Point2)> + '_ {
    (0..ring.len()).map(|i| (ring[i], ring[(i + 1) % ring.len()]))
}

/// No two edges cross, and unless `beside` says it may, no vertex lies inside an
/// edge: a neighbour's vertex a ring runs straight past is none of its own.
fn assert_planar(what: &str, edges: &[(Point2, Point2)], beside: bool) {
    for (i, &(a, b)) in edges.iter().enumerate() {
        assert_ne!(a, b, "{what}: an edge without a length");
        for &(c, d) in &edges[i + 1..] {
            let (min, max) = (a.min(b), a.max(b));
            if c.max(d).cmplt(min).any() || c.min(d).cmpgt(max).any() {
                continue;
            }
            let (to_c, to_d) = (turn(a, b, c), turn(a, b, d));
            let (to_a, to_b) = (turn(c, d, a), turn(c, d, b));
            let opposite = |s: Sign, t: Sign| s != t && s != Sign::Zero && t != Sign::Zero;
            assert!(
                !(opposite(to_c, to_d) && opposite(to_a, to_b)),
                "{what}: {a}-{b} crosses {c}-{d}"
            );
            for (sign, p, from, to) in [
                (to_c, c, a, b),
                (to_d, d, a, b),
                (to_a, a, c, d),
                (to_b, b, c, d),
            ] {
                assert!(
                    beside || sign != Sign::Zero || !inside(from, to, p),
                    "{what}: {p} lies inside {from}-{to}"
                );
            }
        }
    }
}

fn area(ring: &[Point2]) -> f64 {
    edges(ring).map(|(a, b)| a.perp_dot(b)).sum::<f64>() / 2.0
}

/// Which way a simple ring runs: its turn at its smallest vertex, where a
/// canonical ring starts. An area in binary64 has no sign to trust far out.
fn winding(ring: &[Point2]) -> Sign {
    turn(ring[ring.len() - 1], ring[0], ring[1])
}

/// Everything a section says about itself, held against its coordinates.
fn check(what: &str, section: &PlaneSection) {
    check_beside(what, section, false);
}

fn check_beside(what: &str, section: &PlaneSection, beside: bool) {
    let cut = section.cut_regions.as_deref().unwrap_or_default();
    let mut all = Vec::new();
    let regions = section.regions.iter().map(|r| (&r.outer, &r.holes));
    for (outer, holes) in regions.chain(cut.iter().map(|r| (&r.outer, &r.holes))) {
        assert_eq!(winding(outer), Sign::Positive, "{what}: an outer ring");
        for ring in std::iter::once(outer).chain(holes) {
            let mut sorted: Vec<[u64; 2]> = ring
                .iter()
                .map(|p| [p.x.to_bits(), p.y.to_bits()])
                .collect();
            sorted.sort_unstable();
            sorted.dedup();
            assert_eq!(sorted.len(), ring.len(), "{what}: a vertex twice");
            all.extend(edges(ring));
        }
        for hole in holes {
            assert_eq!(winding(hole), Sign::Negative, "{what}: a hole");
        }
    }
    for chain in &section.chains {
        all.extend(chain.points.windows(2).map(|pair| (pair[0], pair[1])));
        if chain.is_closed() {
            all.push((chain.points[chain.points.len() - 1], chain.points[0]));
        }
    }
    assert_planar(what, &all, beside);
    // The chains of a solid run along the rings of its cut, bit for bit, and
    // its regions of both sides are cut regions.
    if section.evidence.role != SectionRole::Solid {
        return;
    }
    let along: Vec<(Point2, Point2)> = cut
        .iter()
        .flat_map(|r| std::iter::once(&r.outer).chain(&r.holes))
        .flat_map(|ring| edges(ring))
        .collect();
    // A chain that ends at the plane's own regions ends on one.
    let faces = section.regions.iter();
    let faces: Vec<(Point2, Point2)> = faces
        .flat_map(|r| std::iter::once(&r.outer).chain(&r.holes))
        .flat_map(|ring| edges(ring))
        .collect();
    let bordered = |p: Point2| {
        let mut faces = faces.iter();
        faces.any(|&(a, b)| p == a || (turn(a, b, p) == Sign::Zero && inside(a, b, p)))
    };
    for chain in section.chains.iter().filter(|chain| !chain.is_closed()) {
        for p in [chain.points[0], chain.points[chain.points.len() - 1]] {
            assert!(bordered(p), "{what}: a chain ends at {p}, on no region");
        }
    }
    for chain in &section.chains {
        let mut edges = chain.points.windows(2);
        let on = |a: Point2, b: Point2| along.contains(&(a, b)) || along.contains(&(b, a));
        assert!(edges.all(|p| on(p[0], p[1])), "{what}");
    }
    for region in &section.regions {
        if region.side == InPlaneSide::Both {
            let same = |r: &&axiolid_mesh_section_contract::CutRegion| {
                r.outer == region.outer && r.holes == region.holes
            };
            assert!(cut.iter().any(|r| same(&r)), "{what}: a Both region");
        }
    }
}

/// A small seeded generator; the scenes need spread, not quality.
struct Lcg(u64);

impl Lcg {
    fn below(&mut self, n: u64) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 33) % n
    }

    fn unit(&mut self) -> f64 {
        self.below(1 << 30) as f64 / f64::from(1 << 30)
    }
}

/// Boxes that fill cells of an uneven grid, each at its own heights: they
/// touch along faces, parts of faces, edges and corners, and never overlap.
/// Their tops and bottoms are at heights 0 to 3, planes of the section.
/// Some are stepped solids of one piece instead, given as their two parts.
fn packed(rng: &mut Lcg) -> (Vec<[Span; 3]>, TriMesh) {
    let lines: Vec<f64> = (0..5)
        .scan(0.0, |at, _| {
            *at += 0.1 + 0.7 * rng.unit();
            Some(*at)
        })
        .collect();
    let (mut parts, mut alone) = (Vec::new(), Vec::new());
    let mut stepped = boxes(&[]);
    for i in 0..4 {
        for j in 0..4 {
            if rng.below(3) == 0 {
                continue;
            }
            // Half of the columns are cut in two along x at a place of their own.
            let (x, y) = ((lines[i], lines[i + 1]), (lines[j], lines[j + 1]));
            let low = rng.below(3) as f64;
            let high = low + 1.0 + rng.below(2) as f64;
            let middle = x.0 + (x.1 - x.0) * (0.2 + 0.6 * rng.unit());
            if rng.below(3) == 0 {
                push_step(&mut stepped, x, y, (0.0, 3.0), (middle, low.max(1.0)));
                parts.push([(x.0, middle), y, (0.0, 3.0)]);
                parts.push([(middle, x.1), y, (0.0, low.max(1.0))]);
            } else if rng.below(2) == 0 {
                alone.push([(x.0, middle), y, (low, high)]);
                alone.push([(middle, x.1), y, (rng.below(2) as f64, 3.0)]);
            } else {
                alone.push([x, y, (low, high)]);
                // One more on top, set back on one side.
                if rng.below(2) == 0 {
                    let back = x.0 + (x.1 - x.0) * 0.5 * rng.unit();
                    alone.push([(back, x.1), y, (high, high + 1.0)]);
                }
            }
        }
    }
    let mut mesh = boxes(&alone);
    let base = mesh.positions.len() as u32;
    mesh.positions.extend(stepped.positions);
    mesh.indices
        .extend(stepped.indices.iter().map(|i| i + base));
    parts.extend(alone);
    (parts, mesh)
}

#[test]
fn sections_of_touching_boxes_are_planar_in_every_frame() {
    let mut rng = Lcg(0x435);
    let (mut bent, mut both, mut open) = (0, 0, 0);
    for case in 0..250 {
        let (parts, mesh) = packed(&mut rng);
        if parts.is_empty() {
            continue;
        }
        let angle = std::f64::consts::TAU * rng.unit();
        for z in [0.5, 1.0, 1.5, 2.0, 2.5] {
            let what = format!("case {case} at {z}");
            let frame = turned(angle, Point3::new(rng.unit(), 10.0 * rng.unit(), z));
            let found = section(&mesh, frame, SectionRole::Solid)
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            check(&what, &found);
            // The solid part of the cut has the boxes' own area.
            let expected: f64 = parts
                .iter()
                .filter(|[_, _, h]| h.0 < z && z < h.1)
                .map(|[x, y, _]| (x.1 - x.0) * (y.1 - y.0))
                .sum();
            let cut = found.cut_regions.as_deref().unwrap_or_default();
            let whole: f64 = cut
                .iter()
                .map(|r| area(&r.outer) + r.holes.iter().map(|h| area(h)).sum::<f64>())
                .sum();
            let faces: f64 = found
                .regions
                .iter()
                .filter(|r| r.side == InPlaneSide::Both)
                .map(|r| area(&r.outer) + r.holes.iter().map(|h| area(h)).sum::<f64>())
                .sum();
            assert!((whole - faces - expected).abs() < 1e-12, "{what}");
            let evidence = found.evidence;
            let gone = (evidence.collapsed_regions, evidence.collapsed_chains);
            assert_eq!(gone, (0, 0), "{what}");
            assert!(evidence.snap_displacement.get() < 1e-14, "{what}");
            bent += usize::from(evidence.rerouted_edges > 0);
            both += usize::from(faces > 0.0);
            open += evidence.open_chains;
        }
    }
    assert!(bent > 300 && both > 50, "{bent} bent, {both} both");
    assert!(open > 100, "{open}");
}

/// The solid over a polygon that all of `centre` can see, between heights 0 and 1.
fn prism(profile: &[(f64, f64)], centre: (f64, f64)) -> TriMesh {
    let count = profile.len() as u32;
    let around = profile.iter().chain([&centre]);
    let level = |z: f64| around.clone().map(move |&(x, y)| Point3::new(x, y, z));
    let positions = level(0.0).chain(level(1.0)).collect();
    let (up, middle) = (count + 1, count);
    let side = |i: u32| {
        let j = (i + 1) % count;
        let walls = [i, j, up + j, i, up + j, up + i];
        let caps = [middle, j, i, up + middle, up + i, up + j];
        walls.into_iter().chain(caps)
    };
    TriMesh::new(positions, (0..count).flat_map(side).collect())
}

fn joined(parts: &[TriMesh]) -> TriMesh {
    let (mut positions, mut indices) = (Vec::new(), Vec::new());
    for part in parts {
        let base = positions.len() as u32;
        positions.extend(part.positions.iter().copied());
        indices.extend(part.indices.iter().map(|i| i + base));
    }
    TriMesh::new(positions, indices)
}

/// A wedge's edge on the middle of a block's side, and another's on the next one:
/// whichever way it rounds, neither crosses. The block's ring has all of its own
/// corners, and one of a wedge only where it bends there.
#[test]
fn a_vertex_on_a_side_is_a_vertex_of_it_only_where_it_bends() {
    // One corner is so flat that rounding straightens it at times: it stays.
    let corners = [
        (0.0, 0.0),
        (0.5, -1e-17),
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
    ];
    let block = prism(&corners, (0.5, 0.5));
    let right = prism(&[(1.0, 0.375), (1.5, 0.1), (1.7, 0.8)], (1.4, 0.4));
    let above = prism(&[(0.625, 1.0), (0.9, 1.6), (0.2, 1.5)], (0.6, 1.4));
    let (mut bends, mut straight) = (0, 0);
    for k in 0..400 {
        let frame = turned(f64::from(k) * 0.0157, Point3::new(0.3, 5.1, 0.5));
        let own = section(&block, frame, SectionRole::Solid).expect("a block");
        let own = &own.cut_regions.as_deref().unwrap_or_default()[0].outer;
        assert_eq!(own.len(), 5);
        for parts in [
            vec![block.clone(), right.clone()],
            vec![block.clone(), right.clone(), above.clone()],
        ] {
            let what = format!("turn {k}, {} parts", parts.len());
            let found = section(&joined(&parts), frame, SectionRole::Solid)
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            check_beside(&what, &found, true);
            let cut = found.cut_regions.as_deref().unwrap_or_default();
            assert_eq!(cut.len(), parts.len(), "{what}");
            let ring = cut.iter().map(|r| &r.outer);
            let ring = ring.max_by_key(|ring| ring.len()).expect("a ring");
            assert!(own.iter().all(|p| ring.contains(p)), "{what}: {ring:?}");
            for i in 0..ring.len() {
                let (a, p, b) = (
                    ring[i],
                    ring[(i + 1) % ring.len()],
                    ring[(i + 2) % ring.len()],
                );
                if !own.contains(&p) {
                    assert_ne!(turn(a, p, b), Sign::Zero, "{what}: {p} does not bend it");
                }
            }
            let met = ring.len() - own.len();
            bends += met;
            straight += parts.len() - 1 - met;
        }
    }
    assert!(bends > 100 && straight > 20, "{bends} {straight}");
}

/// A ring with a neck narrower than the grid is two that touch.
#[test]
fn a_neck_thinner_than_the_rounding_parts_its_ring() {
    let d = 1e-11;
    let profile = [
        (0.0, 0.0),
        (1.0, 0.0),
        (1.0, 1.0 - d),
        (2.0, 1.0 - d),
        (2.0, 2.0),
        (1.0 - d, 2.0),
        (1.0 - d, 1.0),
        (0.0, 1.0),
    ];
    let neck = prism(&profile, (1.0 - d / 2.0, 1.0 - d / 2.0));
    let mut parted = 0;
    for k in 0..200 {
        let origin = Point3::new(-3_000_000.0, 2_500_000.0, 0.5);
        let frame = turned(f64::from(k) * 0.031, origin);
        for role in [SectionRole::Solid, SectionRole::Sheet] {
            let what = format!("turn {k}, {role:?}");
            let found = section(&neck, frame, role).unwrap_or_else(|e| panic!("{what}: {e}"));
            check(&what, &found);
            for chain in &found.chains {
                let mut points = chain.points.iter().map(|p| [p.x.to_bits(), p.y.to_bits()]);
                let mut seen = std::collections::BTreeSet::new();
                assert!(
                    points.all(|p| seen.insert(p)),
                    "{what}: a chain meets itself"
                );
            }
            parted += usize::from(found.chains.len() == 2);
        }
    }
    assert!(parted > 200, "{parted}");
}

#[test]
fn a_part_thinner_than_the_rounding_is_dropped_and_counted() {
    // The frame's origin is millions away, so the grid is 4.7e-10 wide at the
    // solids. A plate of 1e-10 beside a block, and a gap as wide between two.
    let thin = 1e-10;
    let away = |angle: f64| turned(angle, Point3::new(-3_000_000.0, 2_500_000.0, 0.5));
    let frame = away(0.7);
    let block = [(0.0, 1.0), (0.0, 1.0), (0.0, 1.0)];
    let plate = [(3.0, 3.0 + thin), (0.0, 1.0), (0.0, 1.0)];
    let one = section(&boxes(&[block, plate]), frame, SectionRole::Solid).expect("a section");
    check("a plate alone", &one);
    let evidence = one.evidence;
    assert!(evidence.snap_displacement.get() >= thin / 2.0);
    // The plate is thinner than a step of the grid. It leaves nothing, or where
    // the steps fall that way a sliver as wide as one.
    let left = one.cut_regions.as_deref().unwrap_or_default().len();
    assert_eq!(left + evidence.collapsed_regions, 2);
    assert_eq!(one.chains.len() + evidence.collapsed_chains, 2);

    // Over all turns both happen, and nothing is refused.
    let (mut dropped, mut kept) = (0, 0);
    for k in 0..200 {
        let frame = away(f64::from(k) * 0.031);
        let gap = [(1.0 + thin, 2.0), (0.0, 1.0), (0.0, 1.0)];
        for role in [SectionRole::Solid, SectionRole::Sheet] {
            let what = format!("turn {k}, {role:?}");
            let found = section(&boxes(&[block, plate, gap]), frame, role)
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            check(&what, &found);
            let gone = found.evidence.collapsed_chains;
            assert_eq!(found.evidence.closed_chains + gone, 3, "{what}");
            dropped += gone;
            kept += usize::from(gone == 0);
        }
    }
    assert!(dropped > 20 && kept > 20, "{dropped} {kept}");
}

#[test]
fn faces_thinner_than_the_rounding_are_dropped_from_the_plane() {
    let thin = 1e-11;
    let mut dropped = 0;
    for k in 0..200 {
        let origin = Point3::new(-3_000_000.0, 2_500_000.0, 1.0);
        let frame = turned(f64::from(k) * 0.031, origin);
        // Tops at the plane: a block, and a rib of no width beside it.
        let mesh = boxes(&[
            [(0.0, 1.0), (0.0, 1.0), (0.0, 1.0)],
            [(3.0, 3.0 + thin), (0.0, 1.0), (0.0, 1.0)],
        ]);
        let what = format!("turn {k}");
        let found = section(&mesh, frame, SectionRole::Solid)
            .unwrap_or_else(|error| panic!("{what}: {error}"));
        check(&what, &found);
        let gone = found.evidence.collapsed_regions;
        assert_eq!(found.regions.len() + gone, 2, "{what}");
        dropped += gone;
    }
    assert!(dropped > 20, "{dropped}");
}

#[test]
fn an_output_point_is_the_exact_one_rounded_once() {
    // The edge from (0,0,-1) to (1,2,3) crosses z = 0 a quarter of the way up
    // and the frame is turned by a 3-4-5 triangle: exactly
    // (0.25 * 0.6 + 0.5 * 0.8, -0.25 * 0.8 + 0.5 * 0.6) for its own axes.
    let mesh = TriMesh::new(
        vec![
            Point3::new(0.0, 0.0, -1.0),
            Point3::new(1.0, 2.0, 3.0),
            Point3::new(3.0, -1.0, 3.0),
        ],
        vec![0, 1, 2],
    );
    let (x, y) = (Vec3::new(0.6, 0.8, 0.0), Vec3::new(-0.8, 0.6, 0.0));
    for origin in [Point3::ZERO, Point3::new(0.5, -0.25, 0.0)] {
        let frame = Frame3 {
            origin,
            x,
            y,
            z: Vec3::Z,
        };
        let found = section(&mesh, frame, SectionRole::Sheet).expect("a chain");
        assert_eq!(found.chains.len(), 1);
        // Halves and quarters of the axes are exact, and their sums round once.
        for (px, py) in [(0.25, 0.5), (0.75, -0.25)] {
            let (a, b) = (px - origin.x, py - origin.y);
            let point = Point2::new(a * x.x + b * x.y, a * y.x + b * y.y);
            let near = |p: &&Point2| p.distance(point) < 1e-15;
            let hit = found.chains[0].points.iter().find(near);
            assert!(hit.is_some(), "{point}: {:?}", found.chains[0].points);
        }
        let displacement = found.evidence.snap_displacement.get();
        assert!(displacement > 0.0 && displacement <= f64::EPSILON);
    }
}
