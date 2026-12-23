//! Conformance checks for providers of
//! [`MeshHiddenLines::cut_lines`](crate::MeshHiddenLines::cut_lines) (#474).
//!
//! The scenes are triangles whose lines are worked out by hand beside them:
//! one through another, one only standing on it, folds that go through a plane
//! or bend back from it along an edge, two folds along one edge, and a corner
//! cut by a near plane. Each runs twice and with every triangle reversed. A
//! provider whose first case returns `Unsupported` does not claim the operation:
//! the report passes with `claimed == false`. One that also draws perspective
//! views is asked for the cut corner from an eye.

use core::fmt;

use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{Point2, Point3, Tolerance};
use axiolid_mesh::TriMesh;

use crate::fixtures::{limits, plan_frame, reversed, tetrahedron, LENGTH_TOLERANCE};
use crate::{
    CutLineOutcome, CutLineSelection, CutLineSource, EdgeSelection, HiddenLineError,
    HiddenLineMesh, HiddenLineRequest, MeshHiddenLines, MeshId, MeshRole, SourceTriangle, View,
    ViewProjection, Visibility,
};

/// One failure of the cut-line suite.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CutLineConformanceFailure {
    /// The provider refused a request it must answer.
    ReturnedError {
        /// The scene.
        case: &'static str,
        /// The refusal.
        error: HiddenLineError,
    },
    /// The lines, their sources, order, visibility or ends are not the expected ones.
    WrongLines {
        /// The scene.
        case: &'static str,
        /// What was returned.
        actual: String,
    },
    /// The evidence disagrees with the scene or the lines.
    IncorrectEvidence {
        /// The scene.
        case: &'static str,
    },
    /// Two identical requests returned different outcomes.
    NonDeterministic {
        /// The scene.
        case: &'static str,
    },
    /// Reversing every triangle changed the lines.
    OrientationDependent {
        /// The scene.
        case: &'static str,
    },
}

/// Result of [`CutLineConformanceSuite::run`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct CutLineConformanceReport {
    /// Every failure found.
    pub failures: Vec<CutLineConformanceFailure>,
    /// Whether the provider implements `cut_lines`. When `false` the suite ran
    /// nothing else and passes.
    pub claimed: bool,
}

impl CutLineConformanceReport {
    /// Whether no case failed.
    pub fn is_success(&self) -> bool {
        self.failures.is_empty()
    }
}

impl fmt::Display for CutLineConformanceReport {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match (self.claimed, self.is_success()) {
            (false, _) => write!(f, "not claimed"),
            (true, true) => write!(f, "conformant"),
            (true, false) => write!(f, "{:?}", self.failures),
        }
    }
}

/// An expected line: its source, visibility and ends.
type Line = (CutLineSource, Visibility, [f64; 2], [f64; 2]);

struct Scene {
    name: &'static str,
    meshes: Vec<(MeshRole, TriMesh)>,
    view: View,
    hidden: bool,
    lines: Vec<Line>,
    /// Crossings and cap outlines found, listed or not.
    found: (usize, usize),
}

/// A sheet of triangles over `points`.
fn sheet(points: &[[f64; 3]], indices: &[u32]) -> (MeshRole, TriMesh) {
    let positions = points.iter().map(|&p| Point3::from_array(p)).collect();
    (MeshRole::Sheet, TriMesh::new(positions, indices.to_vec()))
}

fn between(first: (u64, u32), second: (u64, u32)) -> CutLineSource {
    let triangle = |(mesh, triangle)| SourceTriangle {
        mesh: MeshId(mesh),
        triangle,
    };
    CutLineSource::Intersection {
        first: triangle(first),
        second: triangle(second),
    }
}

/// The floor every sheet stands on or goes through: a triangle at height 0.
fn floor() -> (MeshRole, TriMesh) {
    sheet(
        &[[0.0, 0.0, 0.0], [8.0, 0.0, 0.0], [0.0, 8.0, 0.0]],
        &[0, 1, 2],
    )
}

/// Two triangles that share the edge from `(1, 1, 0)` to `(3, 1, 0)`, with
/// the given third corners.
fn fold(first: [f64; 3], second: [f64; 3]) -> (MeshRole, TriMesh) {
    let points = [[1.0, 1.0, 0.0], [3.0, 1.0, 0.0], first, second];
    sheet(&points, &[0, 1, 2, 1, 0, 3])
}

fn scenes(perspective: bool) -> Vec<Scene> {
    let plan = View::new(plan_frame());
    let scene = |name, meshes, lines: Vec<Line>| Scene {
        name,
        meshes,
        view: plan,
        hidden: true,
        found: (lines.len(), 0),
        lines,
    };
    let visible = Visibility::Visible;
    // Height `y / 2 - 1` over the triangle (1,0), (3,0), (2,4): 0 at y = 2,
    // where the triangle is 1 wide.
    let ramp = || {
        sheet(
            &[[1.0, 0.0, -1.0], [3.0, 0.0, -1.0], [2.0, 4.0, 1.0]],
            &[0, 1, 2],
        )
    };
    // Upright at y = 1, seen edge-on: it stands over the line in the floor,
    // [1.5, 2.5], and hides it.
    let upright = || {
        sheet(
            &[[1.0, 1.0, -1.0], [3.0, 1.0, -1.0], [2.0, 1.0, 1.0]],
            &[0, 1, 2],
        )
    };
    let foot = (
        between((1, 0), (2, 0)),
        Visibility::Hidden,
        [1.5, 1.0],
        [2.5, 1.0],
    );
    let along = |visibility| (between((1, 0), (2, 0)), visibility, [1.0, 1.0], [3.0, 1.0]);
    // The corner x, y, z >= 0, x + y + z <= 4, cut at height 2 in the triangle
    // (0,0), (2,0), (0,2). Its faces: 0 is z = 0, 1 is y = 0, 2 is x = 0,
    // 3 the slant (see `tetrahedron`).
    let corner = || {
        let points = [[0.0; 3], [4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]];
        (MeshRole::Solid, tetrahedron(points.map(Point3::from_array)))
    };
    let cap = |triangle| CutLineSource::Cap {
        triangle: SourceTriangle {
            mesh: MeshId(1),
            triangle,
        },
    };
    let outline = |scale: f64| -> Vec<Line> {
        vec![
            (cap(1), visible, [0.0, 0.0], [2.0 * scale, 0.0]),
            (cap(2), visible, [0.0, 0.0], [0.0, 2.0 * scale]),
            (cap(3), visible, [0.0, 2.0 * scale], [2.0 * scale, 0.0]),
        ]
    };
    let mut scenes = vec![
        scene(
            "a triangle through another",
            vec![floor(), ramp()],
            vec![(between((1, 0), (2, 0)), visible, [1.5, 2.0], [2.5, 2.0])],
        ),
        scene(
            "an upright triangle over its foot",
            vec![floor(), upright()],
            vec![foot],
        ),
        Scene {
            hidden: false,
            found: (1, 0),
            ..scene("the hidden foot left out", vec![floor(), upright()], vec![])
        },
        scene(
            "a triangle standing on another",
            vec![
                floor(),
                sheet(
                    &[[1.0, 1.0, 0.0], [3.0, 1.0, 0.0], [2.0, 3.0, 1.0]],
                    &[0, 1, 2],
                ),
            ],
            vec![],
        ),
        scene(
            "a fold that goes through along its edge",
            vec![floor(), fold([2.0, 3.0, 1.0], [2.0, 0.5, -1.0])],
            vec![along(visible)],
        ),
        scene(
            "a fold that bends back from its edge",
            vec![floor(), fold([2.0, 3.0, 1.0], [2.0, 0.5, 1.0])],
            vec![],
        ),
        scene(
            "two folds through each other along one edge",
            vec![
                fold([2.0, 3.0, 1.0], [2.0, -1.0, -1.0]),
                fold([2.0, 3.0, -1.0], [2.0, -1.0, 1.0]),
            ],
            vec![along(visible)],
        ),
        scene(
            "two folds that meet at one edge",
            vec![
                fold([2.0, 3.0, 1.0], [2.0, 3.0, 2.0]),
                fold([2.0, -1.0, 1.0], [2.0, -1.0, 2.0]),
            ],
            vec![],
        ),
        Scene {
            view: plan.with_near(2.0),
            found: (0, 3),
            ..scene(
                "a corner cut by the near plane",
                vec![corner()],
                outline(1.0),
            )
        },
        Scene {
            view: plan.with_near(4.0),
            ..scene(
                "a corner that ends on the near plane",
                vec![corner()],
                vec![],
            )
        },
    ];
    if perspective {
        // From an eye at height 6 the cut is 4 below.
        let mut frame = plan_frame();
        frame.origin = Point3::new(0.0, 0.0, 6.0);
        if let Ok(view) = View::perspective(frame, -4.0) {
            scenes.push(Scene {
                view,
                found: (0, 3),
                ..scene("a cut corner from an eye", vec![corner()], outline(0.25))
            });
        }
    }
    scenes
}

fn answer(
    provider: &dyn MeshHiddenLines,
    scene: &Scene,
    flipped: bool,
) -> Result<CutLineOutcome, HiddenLineError> {
    let turned: Vec<(MeshRole, TriMesh)> = scene
        .meshes
        .iter()
        .map(|(role, mesh)| {
            let mesh = if flipped {
                reversed(mesh)
            } else {
                mesh.clone()
            };
            (*role, mesh)
        })
        .collect();
    let meshes: Vec<HiddenLineMesh<'_>> = turned
        .iter()
        .enumerate()
        .map(|(index, (role, mesh))| HiddenLineMesh::new(MeshId(index as u64 + 1), *role, mesh))
        .collect();
    let edges = EdgeSelection::new(None).with_hidden(scene.hidden);
    let request = HiddenLineRequest::new(&meshes, scene.view, edges, limits());
    let options = ExecutionOptions::new(Tolerance::new(1e-9, 1e-9).expect("valid tolerance"));
    provider.cut_lines(&request, CutLineSelection::all(), &options)
}

fn matches(scene: &Scene, outcome: &CutLineOutcome) -> bool {
    let near = |a: Point2, b: [f64; 2]| a.distance(Point2::from_array(b)) <= LENGTH_TOLERANCE;
    outcome.lines.len() == scene.lines.len()
        && outcome.lines.iter().zip(&scene.lines).all(
            |(line, &(source, visibility, start, end))| {
                line.source == source
                    && line.visibility == visibility
                    && line.seen_through == 0
                    && near(line.start, start)
                    && near(line.end, end)
            },
        )
}

fn evidence_matches(scene: &Scene, outcome: &CutLineOutcome) -> bool {
    let evidence = outcome.evidence;
    let count = |visibility| {
        let of = |line: &&crate::CutLine| line.visibility == visibility;
        outcome.lines.iter().filter(of).count()
    };
    let triangles: usize = scene.meshes.iter().map(|(_, m)| m.triangle_count()).sum();
    outcome.view == scene.view
        && evidence.source_meshes == scene.meshes.len()
        && evidence.source_triangles == triangles
        && (evidence.intersections, evidence.cap_outlines) == scene.found
        && (evidence.point_lines, evidence.clipped_lines) == (0, 0)
        && evidence.visible_lines == count(Visibility::Visible)
        && evidence.hidden_lines == count(Visibility::Hidden)
}

/// The conformance suite for `cut_lines`.
pub struct CutLineConformanceSuite;

impl CutLineConformanceSuite {
    /// Run every scene against `provider`.
    pub fn run(provider: &dyn MeshHiddenLines) -> CutLineConformanceReport {
        let mut report = CutLineConformanceReport {
            failures: Vec::new(),
            claimed: true,
        };
        let perspective = provider.supports_projection(ViewProjection::Perspective);
        for (index, scene) in scenes(perspective).iter().enumerate() {
            let case = scene.name;
            let first = match answer(provider, scene, false) {
                Err(error)
                    if index == 0 && matches!(error.error, GeomError::Unsupported { .. }) =>
                {
                    report.claimed = false;
                    return report;
                }
                Err(error) => {
                    let failure = CutLineConformanceFailure::ReturnedError { case, error };
                    report.failures.push(failure);
                    continue;
                }
                Ok(outcome) => outcome,
            };
            if !matches(scene, &first) {
                report.failures.push(CutLineConformanceFailure::WrongLines {
                    case,
                    actual: format!("{:?}", first.lines),
                });
            }
            if !evidence_matches(scene, &first) {
                let failure = CutLineConformanceFailure::IncorrectEvidence { case };
                report.failures.push(failure);
            }
            if answer(provider, scene, false).as_ref() != Ok(&first) {
                let failure = CutLineConformanceFailure::NonDeterministic { case };
                report.failures.push(failure);
            }
            if !answer(provider, scene, true).is_ok_and(|turned| turned.lines == first.lines) {
                let failure = CutLineConformanceFailure::OrientationDependent { case };
                report.failures.push(failure);
            }
        }
        report
    }
}
