//! Conformance checks for providers that cut by a [`ClipPlane`](crate::ClipPlane)
//! (#476).
//!
//! The claim is inferred from `supports_clip`, never from probing: a provider
//! that answers `false` must refuse a view with a clip plane with
//! `Unsupported` or `UnsupportedInput`, so that a registry can fall back past
//! it. One that answers `true` draws the fixtures, whose results follow by
//! hand: an edge that runs through a cut cube, solid and as a surface, on
//! either side of the plane; an edge under a wall seen edge-on, from afar and,
//! when it claims perspective, from an eye; the outline of the cube's cap; and the
//! edge it shares with a cap at the near depth.
//!
//! One whose `max_clip_planes` is two or more also draws the cube, solid and as
//! a surface, and the wall between two planes that both face the viewer, and
//! the line their caps share (#566).

use core::fmt;

use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{Frame3, Point2, Point3, Tolerance, Vec3};
use axiolid_mesh::TriMesh;

use crate::{
    ClipPlane, CutLineSelection, CutLineSource, EdgeSelection, FaceSource, HiddenLineError,
    HiddenLineLimits, HiddenLineMesh, HiddenLineRequest, MeshHiddenLines, MeshId, MeshRole,
    MeshVisibleFaces, View, ViewProjection, Visibility, VisibleFaceLimits, VisibleFaceOutcome,
    VisibleFaceRequest,
};

/// One failure of the clip-plane suite.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ClipConformanceFailure {
    /// The provider does not claim clip planes but drew a view with one.
    UnclaimedButDrawn,
    /// It does not claim them and refused with something a registry would not
    /// fall back past.
    UnclaimedWrongRefusal {
        /// The refusal.
        error: HiddenLineError,
    },
    /// It claims them and refused a fixture.
    ReturnedError {
        /// The fixture.
        case: &'static str,
        /// The refusal.
        error: HiddenLineError,
    },
    /// The pieces of the fixture's edge differ from the expected ones.
    WrongPieces {
        /// The fixture.
        case: &'static str,
        /// `(visible, from, to)` along the image's first axis.
        expected: Vec<(bool, f64, f64)>,
        /// The pieces returned.
        actual: Vec<(bool, f64, f64)>,
    },
    /// The visible outline of a cap in the clip plane has another length.
    WrongOutline {
        /// Its length in the image.
        expected: f64,
        /// The length returned.
        actual: f64,
    },
    /// The edge shared by the caps in the near plane and the clip plane has
    /// another visible length.
    WrongCapEdge {
        /// Its length in the image.
        expected: f64,
        /// The length returned.
        actual: f64,
    },
    /// The regions of a fixture cover other areas.
    WrongAreas {
        /// The fixture.
        case: &'static str,
        /// Of the cube's triangles, its cap at the near depth and its cap in
        /// the clip plane.
        expected: [f64; 3],
        /// The areas returned.
        actual: [f64; 3],
    },
}

/// Result of [`ClipConformanceSuite`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct ClipConformanceReport {
    /// Every failure found.
    pub failures: Vec<ClipConformanceFailure>,
    /// What `supports_clip` says.
    pub claimed: bool,
}

impl ClipConformanceReport {
    /// Whether the provider is as it says.
    #[must_use]
    pub fn is_success(&self) -> bool {
        self.failures.is_empty()
    }
}

impl fmt::Display for ClipConformanceReport {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "claimed={} failures={:?}", self.claimed, self.failures)
    }
}

/// The clip-plane fixtures; see the [module documentation](self).
#[derive(Debug, Clone, Copy, Default)]
pub struct ClipConformanceSuite;

/// A mesh over an edge from `x = -1` to `x = 4`, and what is seen of the edge.
struct Case {
    name: &'static str,
    over: TriMesh,
    role: MeshRole,
    /// The edge's `y` and `z`.
    edge: [f64; 2],
    view: View,
    pieces: Vec<(bool, f64, f64)>,
}

const LENGTH: f64 = 1e-9;

fn cube() -> TriMesh {
    let corner = |i: u32| {
        let bit = |k: u32| f64::from(i >> k & 1) * 2.0;
        Point3::new(bit(0), bit(1), bit(2))
    };
    let sides = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let indices = sides
        .iter()
        .flat_map(|[a, b, c, d]| [*a, *b, *c, *a, *c, *d]);
    TriMesh::new((0..8).map(corner).collect(), indices.collect())
}

/// In the plane `y = 0`, over `x` from 0 to 4, `z` from 1 to 3.
fn wall() -> TriMesh {
    let corners = [(0.0, 1.0), (4.0, 1.0), (4.0, 3.0), (0.0, 3.0)];
    let corners = corners.map(|(x, z)| Point3::new(x, 0.0, z));
    TriMesh::new(corners.to_vec(), vec![0, 1, 2, 0, 2, 3])
}

fn from(origin: Point3) -> Frame3 {
    let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
    Frame3 { origin, x, y, z }
}

/// What is left between two planes.
fn cases_between() -> Vec<Case> {
    let plan = View::new(from(Point3::ZERO));
    // z <= right - x and z <= left + x.
    let between = |right: f64, left: f64| {
        let plane = |x: f64, z: f64, across: f64| ClipPlane {
            point: Point3::new(x, 0.0, z),
            normal: Vec3::new(across, 0.0, 1.0),
        };
        let planes = [plane(right, 0.0, 1.0), plane(-left, 0.0, -1.0)];
        plan.with_clips(&planes).expect("two planes")
    };
    vec![
        Case {
            // Under a cap up to x = 0.5, the top up to x = 1, and the other cap.
            name: "an edge in a cube cut by two planes",
            over: cube(),
            role: MeshRole::Solid,
            edge: [0.75, 0.5],
            view: between(3.0, 1.5),
            pieces: vec![(true, -1.0, 0.0), (false, 0.0, 2.0), (true, 2.0, 2.5)],
        },
        Case {
            name: "an edge in a surface cut by two planes",
            over: cube(),
            role: MeshRole::Sheet,
            edge: [0.75, 0.5],
            view: between(3.0, 1.5),
            pieces: vec![(true, -1.0, 0.5), (false, 0.5, 1.0), (true, 1.0, 2.5)],
        },
        Case {
            // Its foot at z = 1 is left over x from 0.5 to 1.5.
            name: "a wall seen edge-on cut by two planes",
            over: wall(),
            role: MeshRole::Sheet,
            edge: [0.0, 0.0],
            view: between(2.5, 0.5),
            pieces: vec![(true, -0.5, 0.5), (false, 0.5, 1.5), (true, 1.5, 2.5)],
        },
    ]
}

fn cases() -> Vec<Case> {
    let plan = View::new(from(Point3::ZERO));
    let slope = Vec3::new(1.0, 0.0, 1.0);
    let at = |x: f64| Point3::new(x, 0.0, 0.0);
    // Seen from an eye over the wall's middle, ten high.
    let eye = View::perspective(from(Point3::new(2.0, 0.0, 10.0)), -1.0).expect("a depth below 0");
    let image = |x: f64| (x - 2.0) / 10.0;
    vec![
        Case {
            // Under the top up to x = 1, then under the cap down to x = 2.
            name: "an edge in a cut cube",
            over: cube(),
            role: MeshRole::Solid,
            edge: [0.75, 0.5],
            view: plan.with_clip(at(3.0), slope),
            pieces: vec![(true, -1.0, 0.0), (false, 0.0, 2.0), (true, 2.0, 2.5)],
        },
        Case {
            name: "an edge in a cut surface",
            over: cube(),
            role: MeshRole::Sheet,
            edge: [0.75, 0.5],
            view: plan.with_clip(at(3.0), slope),
            pieces: vec![(true, -1.0, 0.0), (false, 0.0, 1.0), (true, 1.0, 2.5)],
        },
        Case {
            // Of the cube the far corner is left, over x from 1 to 2.
            name: "the other side of a cut cube",
            over: cube(),
            role: MeshRole::Solid,
            edge: [0.75, 1.5],
            view: plan.with_clip(at(3.0), -slope),
            pieces: vec![(false, 1.5, 2.0), (true, 2.0, 4.0)],
        },
        Case {
            // The wall is left up to z = 2.5 - x: none past x = 1.5.
            name: "a cut wall seen edge-on",
            over: wall(),
            role: MeshRole::Sheet,
            edge: [0.0, 0.0],
            view: plan.with_clip(at(2.5), slope),
            pieces: vec![(true, -1.0, 0.0), (false, 0.0, 1.5), (true, 1.5, 2.5)],
        },
        Case {
            // The ray from (x, 0) to the eye enters the wall at z = 1, a
            // tenth of the way: kept for 0.9 x + 0.2 + 1 <= 2.5. The
            // wall's end x = 0 is left up to z = 2.5, a quarter of the way:
            // the ray passes under that from 0.75 x + 0.5 = 0 on.
            name: "a cut wall seen edge-on from an eye",
            over: wall(),
            role: MeshRole::Sheet,
            edge: [0.0, 0.0],
            view: eye.with_clip(at(2.5), slope),
            pieces: vec![
                (true, image(-1.0), image(-2.0 / 3.0)),
                (false, image(-2.0 / 3.0), image(13.0 / 9.0)),
                (true, image(13.0 / 9.0), image(2.5)),
            ],
        },
        Case {
            // The plane x = 1 is along the way the view looks, and the eye at
            // x = 2 is on its removed side: the cap faces it. The ray from
            // (x, 0.75, 0.5) leaves the cut cube by the top up to x = 13 / 16,
            // by the cap from there on; it passes through it from x = -3 / 8.
            name: "a cap along the way an eye looks",
            over: cube(),
            role: MeshRole::Solid,
            edge: [0.75, 0.5],
            view: eye.with_clip(at(1.0), Vec3::X),
            pieces: vec![
                (true, -3.0 / 9.5, -2.375 / 9.5),
                (false, -2.375 / 9.5, -1.0 / 9.5),
            ],
        },
        Case {
            // The same as a surface, without a cap: the top is removed there.
            name: "a removed top along the way an eye looks",
            over: cube(),
            role: MeshRole::Sheet,
            edge: [0.75, 0.5],
            view: eye.with_clip(at(1.0), Vec3::X),
            pieces: vec![
                (true, -3.0 / 9.5, -2.375 / 9.5),
                (false, -2.375 / 9.5, -1.1875 / 9.5),
                (true, -1.1875 / 9.5, -1.0 / 9.5),
            ],
        },
    ]
}

/// A strip whose first edge is the case's.
fn strip([y, z]: [f64; 2]) -> TriMesh {
    let corners = [(-1.0, y), (4.0, y), (4.0, y + 0.5), (-1.0, y + 0.5)];
    let corners = corners.map(|(x, y)| Point3::new(x, y, z));
    TriMesh::new(corners.to_vec(), vec![0, 1, 2, 0, 2, 3])
}

fn with_request<R>(case: &Case, run: impl FnOnce(&HiddenLineRequest<'_>) -> R) -> R {
    let strip = strip(case.edge);
    let meshes = [
        HiddenLineMesh::new(MeshId(1), MeshRole::Sheet, &strip),
        HiddenLineMesh::new(MeshId(2), case.role, &case.over),
    ];
    let limits = HiddenLineLimits::new(8, 1024, 1024, 100_000, 10_000);
    run(&HiddenLineRequest::new(
        &meshes,
        case.view,
        EdgeSelection::new(Some(0.5)),
        limits,
    ))
}

fn close(a: &[(bool, f64, f64)], b: &[(bool, f64, f64)]) -> bool {
    let one = |(x, y): (&(bool, f64, f64), &(bool, f64, f64))| {
        x.0 == y.0 && (x.1 - y.1).abs() <= LENGTH && (x.2 - y.2).abs() <= LENGTH
    };
    a.len() == b.len() && a.iter().zip(b).all(one)
}

impl ClipConformanceSuite {
    /// Run the suite; the provider is called directly.
    #[must_use]
    pub fn run(provider: &dyn MeshHiddenLines) -> ClipConformanceReport {
        let options = ExecutionOptions::new(Tolerance::METRE);
        let claimed = provider.supports_clip();
        let mut failures = Vec::new();
        let mut cases = cases();
        if !claimed {
            match with_request(&cases[0], |r| provider.hidden_lines(r, &options)) {
                Ok(_) => failures.push(ClipConformanceFailure::UnclaimedButDrawn),
                Err(error)
                    if matches!(
                        error.error,
                        GeomError::Unsupported { .. } | GeomError::UnsupportedInput { .. }
                    ) => {}
                Err(error) => {
                    failures.push(ClipConformanceFailure::UnclaimedWrongRefusal { error });
                }
            }
            return ClipConformanceReport { failures, claimed };
        }
        let several = provider.max_clip_planes() >= 2;
        if several {
            cases.extend(cases_between());
        }
        for case in &cases {
            let perspective = case.view.projection == ViewProjection::Perspective;
            if perspective && !provider.supports_projection(case.view.projection) {
                continue;
            }
            let name = case.name;
            match with_request(case, |r| provider.hidden_lines(r, &options)) {
                Ok(outcome) => {
                    let of_edge = outcome
                        .segments
                        .iter()
                        .filter(|s| s.source.mesh == MeshId(1) && s.source.vertices == [0, 1]);
                    let actual: Vec<_> = of_edge
                        .map(|s| (s.visibility == Visibility::Visible, s.start.x, s.end.x))
                        .collect();
                    if !close(&actual, &case.pieces) {
                        let expected = case.pieces.clone();
                        failures.push(ClipConformanceFailure::WrongPieces {
                            case: name,
                            expected,
                            actual,
                        });
                    }
                }
                Err(error) => {
                    failures.push(ClipConformanceFailure::ReturnedError { case: name, error });
                }
            }
        }
        // The cap over x from 1 to 2 and y from 0 to 2, all of it seen.
        let selection = CutLineSelection::all().with_intersections(false);
        let lines = with_request(&cases[0], |r| provider.cut_lines(r, selection, &options));
        match lines {
            Ok(outcome) => {
                let caps = outcome.lines.iter().filter(|line| {
                    matches!(line.source, CutLineSource::ClipCap { .. })
                        && line.visibility == Visibility::Visible
                });
                let actual: f64 = caps.map(|line| line.start.distance(line.end)).sum();
                if (actual - 6.0).abs() > LENGTH {
                    let expected = 6.0;
                    failures.push(ClipConformanceFailure::WrongOutline { expected, actual });
                }
            }
            // Listing lines is another claim, which the provider may not make.
            Err(error)
                if matches!(
                    error.error,
                    GeomError::Unsupported { .. } | GeomError::UnsupportedInput { .. }
                ) => {}
            Err(error) => {
                let case = "the outline of a cap";
                failures.push(ClipConformanceFailure::ReturnedError { case, error });
            }
        }
        // Cut at depth 1 as well: the caps share the line x = 1.5 there. Two
        // slanted planes share the line x = 0.75 over the same y.
        let mut both = cases.swap_remove(0);
        let slope = Vec3::new(1.0, 0.0, 1.0);
        let view = both.view.with_clip(Point3::new(2.5, 0.0, 0.0), slope);
        let mut views = vec![view.with_near(1.0)];
        if several {
            let planes = [2.5, -1.0].map(|x: f64| ClipPlane {
                point: Point3::new(x, 0.0, 0.0),
                normal: Vec3::new(x.signum(), 0.0, 1.0),
            });
            views.push(
                View::new(view.frame)
                    .with_clips(&planes)
                    .expect("two planes"),
            );
        }
        for view in views {
            both.view = view;
            match with_request(&both, |r| provider.cut_lines(r, selection, &options)) {
                Ok(outcome) => {
                    let edges = outcome.lines.iter().filter(|line| {
                        line.source == CutLineSource::CapEdge { mesh: MeshId(2) }
                            && line.visibility == Visibility::Visible
                    });
                    let actual: f64 = edges.map(|line| line.start.distance(line.end)).sum();
                    if (actual - 2.0).abs() > LENGTH {
                        let expected = 2.0;
                        failures.push(ClipConformanceFailure::WrongCapEdge { expected, actual });
                    }
                }
                Err(error)
                    if matches!(
                        error.error,
                        GeomError::Unsupported { .. } | GeomError::UnsupportedInput { .. }
                    ) => {}
                Err(error) => {
                    let case = "the edge two caps share";
                    failures.push(ClipConformanceFailure::ReturnedError { case, error });
                }
            }
        }
        ClipConformanceReport { failures, claimed }
    }

    /// Run the suite on a provider of visible faces: what is left of the cube,
    /// as areas of its regions, on either side of a slanted plane, with a near
    /// depth besides, and for a plane along the way the view looks.
    #[must_use]
    pub fn run_faces(provider: &dyn MeshVisibleFaces) -> ClipConformanceReport {
        let options = ExecutionOptions::new(Tolerance::METRE);
        let claimed = provider.supports_clip();
        let mut failures = Vec::new();
        let plan = View::new(from(Point3::ZERO));
        let slope = Vec3::new(1.0, 0.0, 1.0);
        let at = |x: f64| Point3::new(x, 0.0, 0.0);
        let cube = cube();
        let meshes = [HiddenLineMesh::new(MeshId(1), MeshRole::Solid, &cube)];
        let limits = VisibleFaceLimits::new(8, 1024, 1024, 100_000, 1000, 10_000);
        let run = |view: View| {
            provider.visible_faces(&VisibleFaceRequest::new(&meshes, view, limits), &options)
        };
        let plane = |normal: Vec3| ClipPlane {
            point: Point3::new(0.0, 0.0, 3.0),
            normal,
        };
        let planes = [plane(slope), plane(Vec3::new(0.0, 1.0, 1.0))];
        let mut cases = vec![
            // The top up to x = 1, then the cap down to x = 2.
            (
                "faces of a cut cube",
                plan.with_clip(at(3.0), slope),
                [2.0, 0.0, 2.0],
            ),
            // The far corner is left, its cap below it.
            (
                "faces beyond the plane",
                plan.with_clip(at(3.0), -slope),
                [2.0, 0.0, 0.0],
            ),
            // The two caps meet over x = 1.5.
            (
                "faces of a cube cut twice",
                plan.with_near(1.0).with_clip(at(2.5), slope),
                [0.0, 3.0, 1.0],
            ),
            (
                "faces beside a plane seen edge-on",
                plan.with_clip(at(1.5), Vec3::X),
                [3.0, 0.0, 0.0],
            ),
        ];
        if provider.max_clip_planes() >= 2 {
            // The top up to x = 1 and y = 1, and two caps that meet over x = y.
            cases.push((
                "faces of a cube cut by two planes",
                plan.with_clips(&planes).expect("two planes"),
                [1.0, 0.0, 3.0],
            ));
        }
        if !claimed {
            match run(cases[0].1) {
                Ok(_) => failures.push(ClipConformanceFailure::UnclaimedButDrawn),
                Err(error)
                    if matches!(
                        error.error,
                        GeomError::Unsupported { .. } | GeomError::UnsupportedInput { .. }
                    ) => {}
                Err(error) => {
                    failures.push(ClipConformanceFailure::UnclaimedWrongRefusal { error });
                }
            }
            return ClipConformanceReport { failures, claimed };
        }
        for (case, view, expected) in cases {
            match run(view) {
                Ok(outcome) => {
                    let actual = areas(&outcome);
                    let same = |(a, b): (&f64, &f64)| (a - b).abs() <= LENGTH;
                    if !actual.iter().zip(&expected).all(same) {
                        failures.push(ClipConformanceFailure::WrongAreas {
                            case,
                            expected,
                            actual,
                        });
                    }
                }
                Err(error) => {
                    failures.push(ClipConformanceFailure::ReturnedError { case, error });
                }
            }
        }
        ClipConformanceReport { failures, claimed }
    }
}

/// The areas of an outcome's regions: of triangles, caps at the near depth and
/// caps in clip planes.
pub(super) fn areas(outcome: &VisibleFaceOutcome) -> [f64; 3] {
    let mut areas = [0.0; 3];
    for region in &outcome.regions {
        let kind = match region.source {
            FaceSource::Group(_) => 0,
            FaceSource::Cap => 1,
            FaceSource::ClipCap | FaceSource::FurtherClipCap(_) => 2,
        };
        let holes: f64 = region.holes.iter().map(|hole| area(hole)).sum();
        // An outer ring turns one way, its holes the other.
        areas[kind] += (area(&region.outer) + holes).abs();
    }
    areas
}

/// The signed area of a ring.
fn area(ring: &[Point2]) -> f64 {
    let next = ring.iter().cycle().skip(1);
    ring.iter()
        .zip(next)
        .map(|(a, b)| a.perp_dot(*b))
        .sum::<f64>()
        / 2.0
}
