//! Wall-clock cost of a curved face whose edges carry no pcurves (#497).
//!
//! A quarter arc of radius 1 or 10 ruled to one of radius 0.03, a unit apart: near the small rim
//! the ruling pivots about it, and the two straight edges need samples a hundred times as close
//! there as at the other end. Sampled so all along (before #497), the first took 5.6 s and 49,366
//! triangles, and the second ran out of the face's vertices after 220 s.
//!
//! Each case is validated before it is timed: certified within the chord budget.

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{Frame3, Interval, Point3, Tolerance, Vec3};
use axiolid_curve::{Circle3, Curve3};
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::ReferenceMeshCompiler;
use axiolid_model::{
    GeometryGraph, GeometryGraphBuilder, GeometryNode, NodeId, RuledSide, SurfaceRelation,
};
use axiolid_topology::{BRep, Edge, EdgeUse, Face, FaceBound, Loop, Orientation, Shell, Vertex};
use core::f64::consts::FRAC_PI_2;
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};
use std::hint::black_box;

const BUDGET: f64 = 1e-3;

fn arc(radius: f64, z: f64) -> Curve3 {
    Curve3::Circle(Circle3 {
        frame: Frame3 {
            origin: Point3::new(0.0, 0.0, z),
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        },
        radius,
    })
}

fn pivoting(big: f64, small: f64) -> (GeometryGraph, NodeId) {
    let mut graph = GeometryGraphBuilder::new();
    let mut brep: BRep<NodeId> = BRep::default();
    let rims = [arc(big, 0.0), arc(small, 1.0)]
        .map(|curve| graph.push(GeometryNode::Curve3(curve)).expect("an arc"));
    let side = |curve| RuledSide::Curve {
        curve,
        interval: Interval::new(0.0, FRAC_PI_2),
    };
    let surface = graph
        .push(GeometryNode::SurfaceRelation(SurfaceRelation::Ruled {
            first: side(rims[0]),
            second: side(rims[1]),
        }))
        .expect("a ruled surface");
    let corners = [
        Point3::new(big, 0.0, 0.0),
        Point3::new(0.0, big, 0.0),
        Point3::new(0.0, small, 1.0),
        Point3::new(small, 0.0, 1.0),
    ]
    .map(|position| brep.add_vertex(Vertex { position }));
    let edges = [
        (0, 1, Some(rims[0]), Orientation::Forward),
        (1, 2, None, Orientation::Forward),
        (3, 2, Some(rims[1]), Orientation::Reversed),
        (3, 0, None, Orientation::Forward),
    ]
    .map(|(start, end, curve, orientation)| EdgeUse {
        edge: brep.add_edge(Edge {
            start: corners[start],
            end: corners[end],
            curve,
        }),
        orientation,
        pcurve: None,
    });
    let loop_id = brep.add_loop(Loop {
        edges: edges.to_vec(),
    });
    let face = brep.add_face(Face {
        surface: Some(surface),
        bounds: vec![FaceBound {
            loop_id,
            orientation: Orientation::Forward,
            outer: true,
        }],
        orientation: Orientation::Forward,
    });
    brep.add_shell(Shell {
        faces: vec![(face, Orientation::Forward)],
        closed: false,
    });
    let root = graph.push(GeometryNode::BRep(brep)).expect("a B-rep");
    (graph.finish(vec![root]).expect("a graph"), root)
}

fn inverted_edges(c: &mut Criterion) {
    let mut group = c.benchmark_group("mesh_compile/inverted_edges");
    group.sample_size(10);
    let options = ExecutionOptions::new(Tolerance::new(BUDGET, 1e-9).expect("a tolerance"))
        .with_chord_error(BUDGET)
        .expect("a budget");
    let compiler = ReferenceMeshCompiler::new(BoolmeshBoolean::new());
    for big in [1.0, 10.0] {
        let (graph, root) = pivoting(big, 0.03);
        let compile = || compiler.compile_mesh_with_deviation(&graph, root, &options);
        let (outcome, report) = compile().expect("a certified face");
        assert!(report.meets_requested(), "{big}: {report:?}");
        let triangles = outcome.mesh.triangle_count();
        assert!(triangles < 120_000, "{big}: {triangles}");
        group.bench_function(BenchmarkId::from_parameter(format!("{big}:0.03")), |b| {
            b.iter(|| black_box(compile()));
        });
    }
    group.finish();
}

criterion_group!(benches, inverted_edges);
criterion_main!(benches);
