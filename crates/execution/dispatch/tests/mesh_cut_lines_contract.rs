//! The registry's part of `cut_lines` (#474): routing past a provider that
//! does not implement it, and every way an answer can break the contract.

#![cfg(feature = "mesh-hidden-lines")]

use axiolid_contracts::{
    Backend, BackendDescriptor, BackendId, ExecutionOptions, ExecutionTarget, GeomError,
};
use axiolid_core::{Frame3, Point2, Tolerance, Vec3};
use axiolid_dispatch::MeshHiddenLinesRegistry;
use axiolid_mesh::TriMesh;
use axiolid_mesh_hidden_lines_contract::{
    ClipPlane, CutLine, CutLineEvidence, CutLineOutcome, CutLineSelection, CutLineSource,
    EdgeSelection, HiddenLineError, HiddenLineLimits, HiddenLineMesh, HiddenLineOutcome,
    HiddenLineRequest, MeshHiddenLines, MeshId, MeshRole, SourceTriangle, View, Visibility,
};

fn triangle(mesh: u64, triangle: u32) -> SourceTriangle {
    SourceTriangle {
        mesh: MeshId(mesh),
        triangle,
    }
}

fn line(source: CutLineSource) -> CutLine {
    let (start, end) = (Point2::new(0.0, 0.0), Point2::new(1.0, 0.0));
    CutLine::new(source, Visibility::Visible, start, end)
}

fn crossing(first: SourceTriangle, second: SourceTriangle) -> CutLine {
    line(CutLineSource::Intersection { first, second })
}

fn cap(of: SourceTriangle) -> CutLine {
    line(CutLineSource::Cap { triangle: of })
}

type Break = fn(&mut CutLineOutcome);

/// Answers with two crossings and a cap outline, changed by `0`.
#[derive(Debug)]
struct Fixed(Break);

impl Backend for Fixed {
    fn descriptor(&self) -> BackendDescriptor {
        BackendDescriptor::new(BackendId::new("fixed"), ExecutionTarget::PortableCpu)
    }
}

impl MeshHiddenLines for Fixed {
    fn supports_clip(&self) -> bool {
        true
    }

    fn max_clip_planes(&self) -> usize {
        3
    }

    fn hidden_lines(
        &self,
        _: &HiddenLineRequest<'_>,
        _: &ExecutionOptions,
    ) -> Result<HiddenLineOutcome, HiddenLineError> {
        panic!("not asked for")
    }

    fn cut_lines(
        &self,
        request: &HiddenLineRequest<'_>,
        _: CutLineSelection,
        _: &ExecutionOptions,
    ) -> Result<CutLineOutcome, HiddenLineError> {
        // Mesh 9 comes before mesh 2 in the request.
        let mut lines = vec![
            crossing(triangle(9, 0), triangle(9, 1)),
            crossing(triangle(9, 1), triangle(2, 0)),
            cap(triangle(9, 0)),
        ];
        lines[1].visibility = Visibility::Hidden;
        let mut evidence = CutLineEvidence::input_mesh(2, 4);
        evidence.visible_lines = 2;
        evidence.hidden_lines = 1;
        let mut outcome = CutLineOutcome::new(request.view, std::mem::take(&mut lines), evidence);
        (self.0)(&mut outcome);
        Ok(outcome)
    }
}

/// A provider from before the operation existed.
#[derive(Debug)]
struct Old;

impl Backend for Old {
    fn descriptor(&self) -> BackendDescriptor {
        BackendDescriptor::new(BackendId::new("old"), ExecutionTarget::PortableCpu)
    }
}

impl MeshHiddenLines for Old {
    fn hidden_lines(
        &self,
        _: &HiddenLineRequest<'_>,
        _: &ExecutionOptions,
    ) -> Result<HiddenLineOutcome, HiddenLineError> {
        panic!("not asked for")
    }
}

fn ask(
    registry: &MeshHiddenLinesRegistry,
    selection: CutLineSelection,
    hidden: bool,
    max_lines: usize,
) -> Result<CutLineOutcome, HiddenLineError> {
    ask_cut(registry, selection, hidden, max_lines, 0)
}

/// [`ask`] of a view cut by so many clip planes.
fn ask_cut(
    registry: &MeshHiddenLinesRegistry,
    selection: CutLineSelection,
    hidden: bool,
    max_lines: usize,
    planes: usize,
) -> Result<CutLineOutcome, HiddenLineError> {
    let quad = TriMesh::new(
        vec![Vec3::ZERO, Vec3::X, Vec3::new(1.0, 1.0, 0.0), Vec3::Y],
        vec![0, 1, 2, 0, 2, 3],
    );
    let meshes = [9, 2].map(|id| HiddenLineMesh::new(MeshId(id), MeshRole::Sheet, &quad));
    let view = View::new(Frame3 {
        origin: Vec3::ZERO,
        x: Vec3::X,
        y: Vec3::Y,
        z: Vec3::Z,
    });
    let plane = ClipPlane {
        point: Vec3::ZERO,
        normal: Vec3::X,
    };
    let view = view.with_clips(&vec![plane; planes]).expect("few enough");
    let edges = EdgeSelection::new(None).with_hidden(hidden);
    let limits = HiddenLineLimits::new(8, 100, 100, 1000, max_lines);
    let request = HiddenLineRequest::new(&meshes, view, edges, limits);
    registry.cut_lines(
        &request,
        selection,
        &ExecutionOptions::new(Tolerance::METRE),
    )
}

fn fixed(change: Break) -> MeshHiddenLinesRegistry {
    let mut registry = MeshHiddenLinesRegistry::new();
    registry.register(0, Fixed(change));
    registry
}

#[test]
fn a_provider_without_the_operation_is_passed_over() {
    let all = CutLineSelection::all();
    let mut registry = fixed(|_| {});
    registry.register(5, Old);
    let outcome = ask(&registry, all, true, 10).expect("the second answers");
    assert_eq!(outcome.lines.len(), 3);

    let mut registry = MeshHiddenLinesRegistry::new();
    registry.register(0, Old);
    let error = ask(&registry, all, true, 10).expect_err("none answers");
    assert!(matches!(error.error, GeomError::Unsupported { .. }));
}

#[test]
fn an_answer_that_breaks_the_contract_is_refused() {
    let broken: [(&str, Break); 12] = [
        ("another view", |o| o.view.near = Some(1.0)),
        ("an unknown mesh", |o| {
            o.lines[2] = cap(triangle(3, 0));
        }),
        ("an unknown triangle", |o| {
            o.lines[2] = cap(triangle(9, 2));
        }),
        ("triangles against the request's order", |o| {
            o.lines[1] = crossing(triangle(2, 0), triangle(9, 1));
        }),
        ("one triangle crossing itself", |o| {
            o.lines[0] = crossing(triangle(9, 0), triangle(9, 0));
        }),
        ("lines out of order", |o| o.lines.swap(0, 1)),
        ("a cap before a crossing", |o| o.lines.swap(1, 2)),
        ("no length", |o| o.lines[0].end = o.lines[0].start),
        ("a point that is not finite", |o| {
            o.lines[0].end.x = f64::NAN;
        }),
        ("seen through nothing", |o| o.lines[0].seen_through = 1),
        ("miscounted pieces", |o| o.evidence.visible_lines = 3),
        ("miscounted triangles", |o| o.evidence.source_triangles = 5),
    ];
    let all = CutLineSelection::all();
    assert!(ask(&fixed(|_| {}), all, true, 3).is_ok());
    for (name, change) in broken {
        let error = ask(&fixed(change), all, true, 3).expect_err(name);
        assert!(
            matches!(error.error, GeomError::BackendContractViolation { .. }),
            "{name}: {error}"
        );
    }
    // What was not asked for, and more than allowed.
    let refused = |selection, hidden| ask(&fixed(|_| {}), selection, hidden, 3);
    for (selection, hidden) in [
        (all.with_caps(false), true),
        (all.with_intersections(false), true),
        (all, false),
    ] {
        let error = refused(selection, hidden).expect_err("not selected");
        assert!(matches!(
            error.error,
            GeomError::BackendContractViolation { .. }
        ));
    }
    let error = ask(&fixed(|_| {}), all, true, 2).expect_err("over the limit");
    let resource = "hidden-line output segments";
    assert_eq!(error.error, GeomError::BudgetExceeded { resource });
}

/// Lines on caps are named by planes the view has, in the planes' order, and
/// caps share an edge only where two planes cut.
#[test]
fn lines_on_caps_name_planes_of_the_view() {
    fn further(plane: u32) -> CutLine {
        let triangle = triangle(9, 0);
        line(CutLineSource::FurtherClipCap { plane, triangle })
    }
    fn first() -> CutLine {
        let triangle = triangle(9, 1);
        line(CutLineSource::ClipCap { triangle })
    }
    fn shared() -> CutLine {
        line(CutLineSource::CapEdge { mesh: MeshId(9) })
    }
    fn set(o: &mut CutLineOutcome, lines: [CutLine; 3]) {
        o.lines = lines.to_vec();
        o.evidence.visible_lines = 3;
        o.evidence.hidden_lines = 0;
    }
    let cases: [(&str, usize, bool, Break); 7] = [
        ("two caps and their edge", 2, true, |o| {
            set(o, [first(), further(1), shared()]);
        }),
        ("three planes", 3, true, |o| {
            set(o, [first(), further(1), further(2)]);
        }),
        ("a plane past the last", 2, false, |o| {
            set(o, [first(), further(1), further(2)]);
        }),
        ("the first plane as a further one", 2, false, |o| {
            set(o, [first(), further(0), further(1)]);
        }),
        ("planes out of order", 3, false, |o| {
            set(o, [first(), further(2), further(1)]);
        }),
        ("a shared edge before a cap", 2, false, |o| {
            set(o, [first(), shared(), further(1)]);
        }),
        ("a shared edge of one plane", 1, false, |o| {
            set(o, [first(), first(), shared()]);
        }),
    ];
    for (name, planes, sound, change) in cases {
        let answer = ask_cut(&fixed(change), CutLineSelection::all(), true, 3, planes);
        assert_eq!(answer.is_ok(), sound, "{name}: {answer:?}");
    }
}
