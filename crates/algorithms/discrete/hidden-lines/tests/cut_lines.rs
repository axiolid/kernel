//! The lines no mesh edge carries (#474): crossings of triangles and the
//! outlines of near-plane caps.
//!
//! Beside scenes with hand-derived lines, two properties hold everywhere: the
//! crossings of two closed surfaces are closed curves, and the outlines of the
//! visible regions are what the drawing shows, line for line.

mod common;

use std::collections::BTreeMap;

use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{Point2, Point3, Tolerance, Vec3};
use axiolid_hidden_lines::{ScalarHiddenLines, ScalarVisibleFaces, ScanHiddenLines};
use axiolid_mesh::TriMesh;
use axiolid_mesh_hidden_lines_contract::conformance::cut_lines::CutLineConformanceSuite;
use axiolid_mesh_hidden_lines_contract::{
    CutLine, CutLineOutcome, CutLineSelection, CutLineSource, EdgeSelection, FaceSource,
    HiddenLineError, HiddenLineLimits, HiddenLineMesh, HiddenLineRequest, MeshHiddenLines, MeshId,
    MeshRole, View, Visibility,
};
use common::{box_mesh, isometric_frame, looking_along, plan_frame, solids, LIMITS};

fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::new(1e-9, 1e-9).expect("tolerance"))
}

fn try_cut(
    provider: &dyn MeshHiddenLines,
    meshes: &[HiddenLineMesh<'_>],
    view: View,
    selection: CutLineSelection,
    limits: HiddenLineLimits,
    options: &ExecutionOptions,
) -> Result<CutLineOutcome, HiddenLineError> {
    let request = HiddenLineRequest::new(meshes, view, EdgeSelection::new(None), limits);
    provider.cut_lines(&request, selection, options)
}

fn cut(meshes: &[HiddenLineMesh<'_>], view: View) -> CutLineOutcome {
    let all = CutLineSelection::all();
    try_cut(
        &ScalarHiddenLines::new(),
        meshes,
        view,
        all,
        LIMITS,
        &options(),
    )
    .unwrap_or_else(|error| panic!("{error}"))
}

fn length(outcome: &CutLineOutcome, visibility: Visibility) -> f64 {
    outcome
        .lines
        .iter()
        .filter(|line| line.visibility == visibility)
        .map(|line| line.start.distance(line.end))
        .sum()
}

/// The faces of `mesh` turned inside out.
fn reversed(mesh: &TriMesh) -> TriMesh {
    let mut indices = mesh.indices.clone();
    for triangle in indices.as_chunks_mut::<3>().0 {
        triangle.swap(1, 2);
    }
    TriMesh::new(mesh.positions.clone(), indices)
}

/// A post `[0, 1]^2 x [0, 3]` through a slab `[-1, 2]^2 x [1, 2]`: their
/// surfaces meet in the post's outline at the slab's two faces.
fn post_through_slab() -> [TriMesh; 2] {
    [
        box_mesh([0.0, 0.0, 0.0], [1.0, 1.0, 3.0]),
        box_mesh([-1.0, -1.0, 1.0], [2.0, 2.0, 2.0]),
    ]
}

#[test]
fn both_providers_conform() {
    for provider in [
        &ScalarHiddenLines::new() as &dyn MeshHiddenLines,
        &ScanHiddenLines,
    ] {
        let report = CutLineConformanceSuite::run(provider);
        assert!(report.claimed && report.is_success(), "{report}");
    }
}

#[test]
fn a_post_through_a_slab_crosses_it_in_two_squares() {
    // From the front the post hides the back of the upper square and the slab
    // the lower one. The image is (x, z), so the sides along y are points.
    let meshes = post_through_slab();
    let front = common::frame(Vec3::X, Vec3::Z, Vec3::NEG_Y, Point3::ZERO);
    let outcome = cut(&solids(&meshes), View::new(front));
    let evidence = outcome.evidence;
    assert_eq!(evidence.cap_outlines, 0);
    // The front side (y = 0) of either square lies in the slab's faces seen
    // edge-on, behind the slab's own front face at y = -1.
    assert!(length(&outcome, Visibility::Hidden) > 0.0);
    assert_eq!(length(&outcome, Visibility::Visible), 0.0);
    assert!(evidence.point_lines > 0);

    // From above the upper square lies under the post's top.
    let outcome = cut(&solids(&meshes), View::new(plan_frame()));
    assert!((length(&outcome, Visibility::Hidden) - 8.0).abs() < 1e-12);
    // Cut open just over the slab, it is in sight, and so is nothing else.
    let outcome = cut(&solids(&meshes), View::new(plan_frame()).with_near(2.5));
    let (crossings, caps): (Vec<&CutLine>, Vec<&CutLine>) = outcome
        .lines
        .iter()
        .partition(|line| matches!(line.source, CutLineSource::Intersection { .. }));
    assert_eq!(outcome.evidence.cap_outlines, 8);
    assert!(caps
        .iter()
        .all(|line| line.visibility == Visibility::Visible));
    let around: f64 = caps.iter().map(|line| line.start.distance(line.end)).sum();
    assert!((around - 4.0).abs() < 1e-12);
    // The cap is opaque and over the crossings.
    assert!(crossings
        .iter()
        .all(|line| line.visibility == Visibility::Hidden));
}

#[test]
fn a_ramp_through_a_sheet_meets_it_in_one_line_in_sight() {
    // z = (y - 2) / 2 over [1, 3] x [0, 4], through z = 0 along y = 2.
    let ramp = TriMesh::new(
        vec![
            Point3::new(1.0, 0.0, -1.0),
            Point3::new(3.0, 0.0, -1.0),
            Point3::new(3.0, 4.0, 1.0),
            Point3::new(1.0, 4.0, 1.0),
        ],
        vec![0, 1, 2, 0, 2, 3],
    );
    let floor = common_sheet(0.0, 4.0, 0.0);
    let meshes = [
        HiddenLineMesh::new(MeshId(7), MeshRole::Sheet, &floor),
        HiddenLineMesh::new(MeshId(3), MeshRole::Sheet, &ramp),
    ];
    let outcome = cut(&meshes, View::new(plan_frame()));
    // Split at (2, 2), where both diagonals cross it.
    let mut ends: Vec<(f64, f64)> = outcome
        .lines
        .iter()
        .flat_map(|line| [line.start, line.end])
        .map(|p| (p.x, p.y))
        .collect();
    ends.sort_by(|a, b| a.partial_cmp(b).unwrap());
    ends.dedup();
    assert_eq!(ends, [(1.0, 2.0), (2.0, 2.0), (3.0, 2.0)]);
    assert_eq!(length(&outcome, Visibility::Visible), 2.0);
    for line in &outcome.lines {
        assert!(line.start.x < line.end.x);
        let CutLineSource::Intersection { first, second } = line.source else {
            panic!("{line:?}")
        };
        // The first is the one of the mesh that comes first in the request.
        assert_eq!((first.mesh, second.mesh), (MeshId(7), MeshId(3)));
        assert!(first.triangle < 2 && second.triangle < 2);
    }
    // Neither kind asked for, nothing listed.
    let none = CutLineSelection::all()
        .with_intersections(false)
        .with_caps(false);
    let provider = ScalarHiddenLines::new();
    let view = View::new(plan_frame());
    let outcome = try_cut(&provider, &meshes, view, none, LIMITS, &options()).expect("nothing");
    assert!(outcome.lines.is_empty());
}

fn common_sheet(low: f64, high: f64, z: f64) -> TriMesh {
    TriMesh::new(
        vec![
            Point3::new(low, low, z),
            Point3::new(high, low, z),
            Point3::new(high, high, z),
            Point3::new(low, high, z),
        ],
        vec![0, 1, 2, 0, 2, 3],
    )
}

/// A prism along `y` over `[0, 2]` with the convex cross-section `ring` in
/// `(x, z)`, counter-clockwise seen from `-y`.
fn prism(ring: &[(f64, f64)]) -> TriMesh {
    let n = ring.len() as u32;
    let at = |y: f64| ring.iter().map(move |&(x, z)| Point3::new(x, y, z));
    let positions: Vec<Point3> = at(0.0).chain(at(2.0)).collect();
    let mut indices = Vec::new();
    for i in 1..n - 1 {
        indices.extend([0, i, i + 1, n, n + i + 1, n + i]);
    }
    for i in 0..n {
        let j = (i + 1) % n;
        indices.extend([i, n + j, j, i, n + i, n + j]);
    }
    TriMesh::new(positions, indices)
}

#[test]
fn a_line_along_an_edge_is_a_crossing_only_where_the_surface_goes_through() {
    let view = View::new(looking_along(Vec3::new(1.0, 2.0, 3.0), Point3::ZERO));
    // A post whose faces are divided at height 1, by an edge all round.
    let divided = prism(&[
        (1.0, 1.0),
        (1.0, 2.0),
        (0.0, 2.0),
        (0.0, 1.0),
        (0.0, 0.0),
        (1.0, 0.0),
    ]);
    let count = |other: TriMesh| {
        let meshes = [divided.clone(), other];
        let outcome = cut(&solids(&meshes), view);
        let evidence = outcome.evidence;
        let whole = |line: &&CutLine| line.start != line.end;
        assert!(outcome.lines.iter().filter(whole).count() == outcome.lines.len());
        evidence.intersections
    };
    // A slab whose top is at that height: the post stands in it. The edges
    // along y are divided by the slab's diagonal, the ends by nothing.
    let slab = |top: f64| box_mesh([-1.0, -1.0, top - 0.5], [3.0, 3.0, top]);
    assert!(count(slab(1.0)) >= 4);
    // One the post only stands on.
    assert_eq!(count(box_mesh([-1.0, -1.0, -1.0], [3.0, 3.0, 0.0])), 0);
    // A bar whose own edge lies on the post's: through it, and beside it.
    let through = prism(&[(0.0, 1.0), (-1.0, 0.5), (0.5, 0.5)]);
    let beside = prism(&[(0.0, 1.0), (-1.0, 1.5), (-1.0, 0.5)]);
    let with_edge = |mesh: TriMesh| {
        let meshes = [divided.clone(), mesh];
        let outcome = cut(&solids(&meshes), view);
        // The lines along the common edge, x = 0 and z = 1.
        let frame = view.frame;
        let at = |y: f64| {
            let p = Point3::new(0.0, y, 1.0);
            Point2::new(p.dot(frame.x), p.dot(frame.y))
        };
        let (from, to) = (at(0.0), at(2.0));
        outcome
            .lines
            .iter()
            .filter(|line| {
                [line.start, line.end]
                    .iter()
                    .all(|p| (*p - from).perp_dot(to - from).abs() < 1e-12)
            })
            .map(|line| line.start.distance(line.end))
            .sum::<f64>()
            / from.distance(to)
    };
    assert!((with_edge(through) - 1.0).abs() < 1e-12);
    assert_eq!(with_edge(beside), 0.0);
}

#[test]
fn surfaces_that_touch_do_not_cross() {
    let view = View::new(isometric_frame(Point3::ZERO));
    let cube = box_mesh([0.0; 3], [1.0; 3]);
    for (name, other) in [
        ("face to face", box_mesh([1.0, 0.0, 0.0], [2.0, 1.0, 1.0])),
        (
            "part of a face",
            box_mesh([0.25, 0.25, 1.0], [0.75, 0.75, 2.0]),
        ),
        ("edge to edge", box_mesh([1.0, 1.0, 0.0], [2.0, 2.0, 1.0])),
        ("corner to corner", box_mesh([1.0; 3], [2.0; 3])),
        (
            "inside, on a face",
            box_mesh([0.25, 0.25, 0.0], [0.75, 0.75, 0.5]),
        ),
        ("the same", cube.clone()),
    ] {
        let meshes = [cube.clone(), other];
        let outcome = cut(&solids(&meshes), view);
        assert_eq!(outcome.evidence.intersections, 0, "{name}");
        assert!(outcome.lines.is_empty(), "{name}");
    }
}

#[test]
fn a_cap_is_outlined_and_a_groove_that_ends_on_the_plane_is_not() {
    let view = View::new(plan_frame()).with_near(1.0);
    let around = |mesh: &TriMesh| {
        let meshes = std::slice::from_ref(mesh);
        length(&cut(&solids(meshes), view), Visibility::Visible)
    };
    // A box through the plane, one that ends on it, and one that stands on it:
    // that is cut just beyond the plane, as its cap says.
    let through = box_mesh([0.0; 3], [2.0, 1.0, 2.0]);
    let below = box_mesh([0.0; 3], [2.0, 1.0, 1.0]);
    let on_it = box_mesh([0.0, 0.0, 1.0], [2.0, 1.0, 2.0]);
    for (mesh, expected) in [(&through, 6.0), (&below, 0.0), (&on_it, 6.0)] {
        assert!((around(mesh) - expected).abs() < 1e-12, "{mesh:?}");
        let regions = common::faces(
            &ScalarVisibleFaces::new(),
            &solids(std::slice::from_ref(mesh)),
            view,
        )
        .regions;
        let capped = regions.iter().any(|r| r.source == FaceSource::Cap);
        assert_eq!(capped, expected > 0.0, "{mesh:?}");
    }
    // A groove down to the plane parts the solid above it: 2 x 2 in plan, and
    // the groove's bottom, at x = 1, is no outline of what is below.
    let grooved = TriMesh::new(
        [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (1.0, 1.0), (0.0, 2.0)]
            .iter()
            .flat_map(|&(x, z)| [Point3::new(x, 0.0, z), Point3::new(x, 2.0, z)])
            .collect(),
        vec![
            0, 2, 6, 2, 4, 6, 0, 6, 8, // y = 0
            1, 7, 3, 3, 7, 5, 1, 9, 7, // y = 2
            0, 3, 2, 0, 1, 3, 2, 5, 4, 2, 3, 5, 4, 7, 6, 4, 5, 7, 6, 9, 8, 6, 7, 9, 8, 1, 0, 8, 9,
            1,
        ],
    );
    assert!((around(&grooved) - 8.0).abs() < 1e-12);
    // A sheet has no cross-section to outline.
    let sheet = box_mesh([0.0; 3], [2.0, 1.0, 2.0]);
    let meshes = [HiddenLineMesh::new(MeshId(1), MeshRole::Sheet, &sheet)];
    assert!(cut(&meshes, view).lines.is_empty());
}

#[test]
fn a_ledge_at_the_near_plane_beside_a_cut_part_is_not_outlined() {
    // An L whose foot ends on the plane, z = 1, and whose post goes through it:
    // the post's outline alone, 1 x 2 in plan.
    let ledge = prism(&[
        (1.0, 1.0),
        (1.0, 2.0),
        (0.0, 2.0),
        (0.0, 0.0),
        (3.0, 0.0),
        (3.0, 1.0),
    ]);
    let meshes = [ledge];
    let outcome = cut(&solids(&meshes), View::new(plan_frame()).with_near(1.0));
    assert!((length(&outcome, Visibility::Visible) - 6.0).abs() < 1e-12);
    assert!(outcome.lines.iter().all(|line| line.end.x <= 1.0));
}

#[test]
fn lines_come_in_the_order_of_their_triangles() {
    // One fold along (1,1,0)-(3,1,0), and a mesh of three triangles: the first
    // goes on flat from the fold's first triangle, so that pair is passed over
    // and the crossing is found from the third; the second crosses elsewhere,
    // in between.
    let sheet = |points: &[[f64; 3]], indices: &[u32]| {
        let positions = points.iter().map(|&p| Point3::from_array(p)).collect();
        TriMesh::new(positions, indices.to_vec())
    };
    let fold = sheet(
        &[
            [1.0, 1.0, 0.0],
            [3.0, 1.0, 0.0],
            [2.0, 3.0, 0.0],
            [2.0, 3.0, -2.0],
        ],
        &[0, 1, 2, 1, 0, 3],
    );
    let other = sheet(
        &[
            [1.0, 1.0, 0.0],
            [3.0, 1.0, 0.0],
            [2.0, -1.0, 0.0],
            [2.0, 3.0, -1.0],
            [1.9, 2.0, -1.0],
            [2.1, 2.0, -1.0],
            [2.0, 2.0, 1.0],
        ],
        &[1, 0, 2, 4, 5, 6, 0, 1, 3],
    );
    let meshes = [
        HiddenLineMesh::new(MeshId(1), MeshRole::Sheet, &fold),
        HiddenLineMesh::new(MeshId(2), MeshRole::Sheet, &other),
    ];
    let outcome = cut(&meshes, View::new(plan_frame()));
    let sources: Vec<CutLineSource> = outcome.lines.iter().map(|line| line.source).collect();
    assert!(sources.len() > 1);
    let mut sorted = sources.clone();
    sorted.sort_unstable();
    assert_eq!(sources, sorted, "{sources:?}");
}

#[test]
fn a_perspective_view_finds_the_same_lines() {
    // From an eye at height 10 over a post through a slab, cut at depth -7.5,
    // height 2.5: the cap's outline is the unit square times 1 / 7.5.
    let meshes = post_through_slab();
    let mut frame = plan_frame();
    frame.origin = Point3::new(0.0, 0.0, 10.0);
    let view = View::perspective(frame, -7.5).expect("a view");
    let outcome = cut(&solids(&meshes), view);
    assert_eq!(outcome.evidence.cap_outlines, 8);
    assert!((length(&outcome, Visibility::Visible) - 4.0 / 7.5).abs() < 1e-12);
    // The crossings at heights 2 and 1, eight and nine under the eye.
    let hidden = length(&outcome, Visibility::Hidden);
    assert!((hidden - 4.0 / 8.0 - 4.0 / 9.0).abs() < 1e-12, "{hidden}");
    // The same number of crossings as in parallel.
    let parallel = cut(&solids(&meshes), View::new(plan_frame()).with_near(2.5));
    assert_eq!(
        parallel.evidence.intersections,
        outcome.evidence.intersections
    );
}

/// A small seeded generator; the scenes need spread, not quality.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    /// An outward-wound tetrahedron in `[0, size]^3`, of coordinates that are
    /// whole when `grid`.
    fn tetrahedron(&mut self, size: f64, grid: bool) -> TriMesh {
        loop {
            let points: Vec<Point3> = (0..4)
                .map(|_| {
                    let p = Point3::new(self.next(), self.next(), self.next()) * size;
                    if grid {
                        p.round()
                    } else {
                        p
                    }
                })
                .collect();
            let [a, b, c, d] = points[..] else {
                unreachable!()
            };
            let volume = (b - a).cross(c - a).dot(d - a);
            if volume.abs() < 0.05 * size.powi(3) {
                continue;
            }
            let indices = vec![0, 2, 1, 0, 1, 3, 1, 2, 3, 2, 0, 3];
            let mesh = TriMesh::new(points, indices);
            return if volume > 0.0 { mesh } else { reversed(&mesh) };
        }
    }
}

/// Whether some face of one lies in the plane of a face of the other.
fn coplanar(a: &TriMesh, b: &TriMesh) -> bool {
    let planes = |mesh: &TriMesh| -> Vec<(Vec3, f64)> {
        mesh.indices
            .as_chunks::<3>()
            .0
            .iter()
            .map(|t| {
                let [p, q, r] = t.map(|i| mesh.positions[i as usize]);
                let n = (q - p).cross(r - p);
                (n, n.dot(p))
            })
            .collect()
    };
    planes(a).iter().any(|(n, d)| {
        planes(b).iter().any(|(m, e)| {
            n.cross(*m) == Vec3::ZERO && (*n * *e - *m * *d).length() < 1e-9 * n.length()
        })
    })
}

/// Where one closed surface goes through another it goes in and out again:
/// at every point of the crossings an even number of them end, bit for bit.
/// On whole coordinates they run through corners and along edges all the time.
#[test]
fn the_crossings_of_two_closed_surfaces_are_closed_curves() {
    let mut rng = Lcg(0x474);
    let view = View::new(looking_along(Vec3::new(0.3, 0.5, 0.9), Point3::ZERO));
    let (mut crossed, mut along_edges) = (0, 0);
    for case in 0..1500 {
        let grid = case % 3 != 0;
        let size = if grid { 4.0 } else { 1.0 };
        let meshes = [rng.tetrahedron(size, grid), rng.tetrahedron(size, grid)];
        if coplanar(&meshes[0], &meshes[1]) {
            continue;
        }
        let outcome = cut(&solids(&meshes), view);
        let mut ends = BTreeMap::<[u64; 2], usize>::new();
        let bits = |p: Point2| [p.x + 0.0, p.y + 0.0].map(f64::to_bits);
        for line in &outcome.lines {
            for end in [line.start, line.end] {
                *ends.entry(bits(end)).or_default() += 1;
            }
        }
        // Where a line passes behind something its pieces join, two ends each.
        let odd: Vec<_> = ends.values().filter(|&&count| count % 2 != 0).collect();
        assert!(odd.is_empty(), "case {case}: {odd:?} of {meshes:?}");
        crossed += usize::from(!outcome.lines.is_empty());
        along_edges += usize::from(grid && !outcome.lines.is_empty());

        // The same however the triangles are wound, and by a linear scan.
        let flipped = meshes.each_ref().map(reversed);
        let other = cut(&solids(&flipped), view);
        assert_eq!(outcome.lines, other.lines, "case {case}");
        let all = CutLineSelection::all();
        let scan = try_cut(
            &ScanHiddenLines,
            &solids(&meshes),
            view,
            all,
            LIMITS,
            &options(),
        );
        assert_eq!(outcome, scan.expect("drawn"), "case {case}");
    }
    assert!(
        crossed > 500 && along_edges > 300,
        "{crossed} {along_edges}"
    );
}

/// The part of `line` that no segment of `by` covers, all in the image.
fn uncovered(line: (Point2, Point2), by: &[(Point2, Point2)]) -> f64 {
    const NEAR: f64 = 1e-9;
    let (from, to) = line;
    let along = (to - from).normalize();
    let whole = from.distance(to);
    let mut spans: Vec<(f64, f64)> = by
        .iter()
        .filter(|(a, b)| {
            [a, b]
                .iter()
                .all(|p| (**p - from).perp_dot(along).abs() < NEAR)
        })
        .map(|(a, b)| {
            let (s, t) = ((*a - from).dot(along), (*b - from).dot(along));
            (s.min(t).max(0.0), s.max(t).min(whole))
        })
        .filter(|(s, t)| s < t)
        .collect();
    spans.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let (mut at, mut missing) = (0.0, 0.0);
    for (s, t) in spans {
        missing += f64::max(s - at, 0.0);
        at = at.max(t);
    }
    missing + f64::max(whole - at, 0.0)
}

/// The outlines of the visible regions of planar groups and the visible lines
/// of the drawing are the same set (#474).
fn outlines_agree(name: &str, meshes: &[HiddenLineMesh<'_>], view: View) {
    let edges = EdgeSelection::new(Some(0.999_999)).with_hidden(false);
    let request = HiddenLineRequest::new(meshes, view, edges, LIMITS);
    let provider = ScalarHiddenLines::new();
    let drawing = provider.hidden_lines(&request, &options()).expect("drawn");
    let cuts = provider
        .cut_lines(&request, CutLineSelection::all(), &options())
        .expect("cut");
    assert!(cuts
        .lines
        .iter()
        .all(|l| l.visibility == Visibility::Visible));
    assert!(!cuts.lines.is_empty(), "{name}");
    let mut drawn: Vec<(Point2, Point2)> =
        drawing.segments.iter().map(|s| (s.start, s.end)).collect();
    let edges_only = drawn.clone();
    drawn.extend(cuts.lines.iter().map(|l| (l.start, l.end)));

    let regions = common::faces(&ScalarVisibleFaces::new(), meshes, view).regions;
    let outlines: Vec<(Point2, Point2)> = regions
        .iter()
        .flat_map(|region| std::iter::once(&region.outer).chain(&region.holes))
        .flat_map(|ring| (0..ring.len()).map(|i| (ring[i], ring[(i + 1) % ring.len()])))
        .collect();
    let mut without = 0.0;
    for &line in &outlines {
        assert!(uncovered(line, &drawn) < 1e-8, "{name}: {line:?} not drawn");
        without += uncovered(line, &edges_only);
    }
    for &line in &drawn {
        assert!(
            uncovered(line, &outlines) < 1e-8,
            "{name}: {line:?} no outline"
        );
    }
    // And the mesh edges alone leave a gap.
    assert!(without > 1e-3, "{name}: {without}");
}

#[test]
fn region_outlines_and_drawn_lines_agree() {
    let with_ids = |meshes: &[TriMesh], view: View, name: &str| {
        let scene: Vec<HiddenLineMesh<'_>> = solids(meshes)
            .into_iter()
            .map(HiddenLineMesh::with_planar_groups)
            .collect();
        outlines_agree(name, &scene, view);
    };
    let iso = View::new(isometric_frame(Point3::ZERO));
    let oblique = View::new(looking_along(Vec3::new(0.3, 0.5, 0.9), Point3::ZERO));
    let cubes = [
        box_mesh([0.0; 3], [2.0; 3]),
        box_mesh([1.0, 0.5, 1.25], [3.0, 1.5, 3.0]),
    ];
    for (name, view) in [("isometric", iso), ("oblique", oblique)] {
        with_ids(&cubes, view, &format!("interpenetrating cubes, {name}"));
        with_ids(&post_through_slab(), view, &format!("a post, {name}"));
        let one = &cubes[..1];
        with_ids(one, view.with_near(2.0), &format!("a clipped cube, {name}"));
        let both = format!("clipped cubes, {name}");
        with_ids(&cubes, view.with_near(2.25), &both);
    }
    let mut rng = Lcg(0x4741);
    let mut compared = 0;
    for case in 0..200 {
        let meshes = [rng.tetrahedron(1.0, false), rng.tetrahedron(1.0, false)];
        let seen = cut(&solids(&meshes), oblique);
        if length(&seen, Visibility::Visible) > 0.05 {
            with_ids(&meshes, oblique, &format!("tetrahedra {case}"));
            compared += 1;
        }
    }
    assert!(compared > 40, "{compared}");
}

#[test]
fn a_line_is_hidden_and_seen_through_like_an_edge() {
    use axiolid_mesh_hidden_lines_contract::{Occlusion, TriangleOcclusion};
    let floor = common_sheet(0.0, 4.0, 0.0);
    let wall = box_mesh([1.0, 1.0, -1.0], [3.0, 3.0, 0.5]);
    // Over the crossing's half with x < 2: a lid or a pane.
    let lid = TriMesh::new(
        vec![
            Point3::new(-1.0, -1.0, 2.0),
            Point3::new(2.0, -1.0, 2.0),
            Point3::new(2.0, 5.0, 2.0),
            Point3::new(-1.0, 5.0, 2.0),
        ],
        vec![0, 1, 2, 0, 2, 3],
    );
    let glass = [Occlusion::SeeThrough; 2];
    let open = [Occlusion::SeeThrough; 12];
    let scene = |pane: bool| {
        let over = HiddenLineMesh::new(MeshId(3), MeshRole::Sheet, &lid);
        let meshes = [
            HiddenLineMesh::new(MeshId(1), MeshRole::Sheet, &floor),
            // See-through too, so that its top does not hide the crossing.
            HiddenLineMesh::new(MeshId(2), MeshRole::Solid, &wall).with_occlusion(&open),
            if pane {
                over.with_occlusion(&glass)
            } else {
                over
            },
        ];
        cut(&meshes, View::new(plan_frame()))
    };
    assert!(matches!(
        HiddenLineMesh::new(MeshId(1), MeshRole::Sheet, &floor).occlusion,
        TriangleOcclusion::AllOpaque
    ));
    // The crossing is the square [1, 3]^2 at height 0, half of it under the lid.
    let covered = scene(false);
    assert!((length(&covered, Visibility::Hidden) - 4.0).abs() < 1e-12);
    assert!((length(&covered, Visibility::Visible) - 4.0).abs() < 1e-12);
    let glazed = scene(true);
    assert_eq!(length(&glazed, Visibility::Hidden), 0.0);
    let through = |n: u32| -> f64 {
        glazed
            .lines
            .iter()
            .filter(|line| line.seen_through == n)
            .map(|line| line.start.distance(line.end))
            .sum()
    };
    assert!((through(0) + through(1) + through(2) - 8.0).abs() < 1e-12);
    assert!(through(1) > 0.0 && through(2) > 0.0);
}

#[test]
fn the_limits_bound_the_search_and_the_output() {
    let meshes = post_through_slab();
    let scene = solids(&meshes);
    let view = View::new(plan_frame());
    let run = |limits: HiddenLineLimits, options: &ExecutionOptions| {
        let all = CutLineSelection::all();
        try_cut(
            &ScalarHiddenLines::new(),
            &scene,
            view,
            all,
            limits,
            options,
        )
    };
    let done = run(LIMITS, &options()).expect("drawn");
    let (pairs, lines) = (done.evidence.candidate_pairs, done.lines.len());
    assert!(pairs > 0 && lines > 1);
    let with = |pairs: usize, lines: usize| HiddenLineLimits::new(64, 4096, 4096, pairs, lines);
    assert_eq!(run(with(pairs, lines), &options()).expect("enough"), done);
    for (limits, resource) in [
        (with(pairs - 1, lines), "hidden-line candidate pairs"),
        (with(pairs, lines - 1), "hidden-line output segments"),
        (with(0, lines), "hidden-line candidate pairs"),
    ] {
        let error = run(limits, &options()).expect_err("one short");
        assert_eq!(error.error, GeomError::BudgetExceeded { resource });
    }
    // The search alone counts, where no line comes of it.
    let apart = [
        box_mesh([0.0; 3], [1.0; 3]),
        box_mesh([1.0, 0.0, 0.0], [2.0, 1.0, 1.0]),
    ];
    let beside = solids(&apart);
    let search = |pairs: usize| {
        let all = CutLineSelection::all();
        let limits = with(pairs, 10);
        try_cut(
            &ScalarHiddenLines::new(),
            &beside,
            view,
            all,
            limits,
            &options(),
        )
    };
    let done = search(100_000).expect("no line");
    assert!(done.lines.is_empty() && done.evidence.candidate_pairs > 0);
    assert!(search(done.evidence.candidate_pairs - 1).is_err());
    let error = run(LIMITS, &options().with_memory_budget(1)).expect_err("no memory");
    assert_eq!(
        error.error,
        GeomError::BudgetExceeded { resource: "memory" }
    );
}

/// Boxes about a grid, some through each other: declared, none of them asks for its own pairs, and
/// the lines are the same (#546).
#[test]
fn meshes_that_do_not_cross_themselves_are_not_searched() {
    let mut state = 546_u64;
    let mut below = |n: u64| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((state >> 33) % n) as f64
    };
    let boxes: Vec<TriMesh> = (0..40)
        .map(|_| {
            let lo = Point3::new(below(12), below(12), below(12)) * 0.5;
            let hi = lo + Vec3::new(1.0 + below(5), 1.0 + below(5), 1.0 + below(5)) * 0.35;
            box_mesh(lo.to_array(), hi.to_array())
        })
        .collect();
    let plain = solids(&boxes);
    let declared: Vec<_> = plain
        .iter()
        .map(|mesh| mesh.not_crossing_itself())
        .collect();
    // Every other one, so that a mesh that asks and one that does not meet both ways.
    let mixed: Vec<_> = plain
        .iter()
        .enumerate()
        .map(|(k, mesh)| {
            if k % 2 == 0 {
                *mesh
            } else {
                mesh.not_crossing_itself()
            }
        })
        .collect();
    for frame in [plan_frame(), isometric_frame(Point3::ZERO)] {
        let view = View::new(frame);
        let all = cut(&plain, view);
        assert!(all.lines.len() > 20, "{}", all.lines.len());
        for meshes in [&declared, &mixed] {
            let found = cut(meshes, view);
            assert_eq!(found.lines, all.lines);
            assert!(found.evidence.candidate_pairs < all.evidence.candidate_pairs);
        }
    }

    // Apart, they cost nothing at all.
    let apart: Vec<TriMesh> = (0..9)
        .map(|k| {
            let x = f64::from(k) * 2.0;
            box_mesh([x, 0.0, 0.0], [x + 1.0, 1.0, 1.0])
        })
        .collect();
    let apart: Vec<_> = solids(&apart)
        .iter()
        .map(|mesh| mesh.not_crossing_itself())
        .collect();
    let none = CutLineSelection::all().with_caps(false);
    let mut limits = LIMITS;
    limits.max_candidate_pairs = 0;
    let found = try_cut(
        &ScalarHiddenLines::new(),
        &apart,
        View::new(plan_frame()),
        none,
        limits,
        &options(),
    );
    let found = found.expect("no pair to examine");
    assert_eq!((found.lines.len(), found.evidence.candidate_pairs), (0, 0));
}

/// A mesh that crosses itself: listed as before, left out when it is declared not to, and its
/// crossings with another mesh stay.
#[test]
fn a_declared_mesh_keeps_its_crossings_with_others() {
    let [post, slab] = post_through_slab();
    let mut both = post.clone();
    let from = both.positions.len() as u32;
    both.positions.extend(&slab.positions);
    both.indices.extend(slab.indices.iter().map(|k| k + from));
    let sheet = TriMesh::new(
        [[-9.0, -9.0, 0.3], [9.0, -9.0, 0.4], [0.0, 9.0, 0.5]]
            .map(Point3::from)
            .to_vec(),
        vec![0, 1, 2],
    );
    let own = HiddenLineMesh::new(MeshId(1), MeshRole::Solid, &both);
    let other = HiddenLineMesh::new(MeshId(2), MeshRole::Sheet, &sheet);
    let view = View::new(plan_frame());
    let within = |outcome: &CutLineOutcome| {
        let same = |line: &&CutLine| match line.source {
            CutLineSource::Intersection { first, second } => first.mesh == second.mesh,
            _ => false,
        };
        let count = outcome.lines.iter().filter(same).count();
        (count, outcome.lines.len() - count)
    };
    let all = within(&cut(&[own, other], view));
    assert!(all.0 > 0 && all.1 > 0, "{all:?}");
    assert_eq!(
        within(&cut(&[own.not_crossing_itself(), other], view)),
        (0, all.1)
    );
}
