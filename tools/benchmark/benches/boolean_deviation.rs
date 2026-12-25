//! Wall-clock cost of a boolean's measured deviation report (#314).
//!
//! Two walls at a 1 mm request, each compiled with and without its
//! deviation report, so the difference is the cost of measuring the mesh
//! against the exact result:
//!
//! - **planar**: the wall `3.65 x 0.25 x 3.67` less two door openings
//!   `1.01 x 2.26` (#312, #314). Every face is a plane, so the search runs
//!   to the measured distance, near rounding.
//! - **curved**: a wall `6 x 0.3 x 3` less a round window of radius `0.4`
//!   under a building placement (#235). Its cylinder faces keep the rule
//!   that stops once the bound is within the request.
//! - **oblique**: a box `0.4 x 0.5 x 6` intersected with a quarter-turn
//!   bent tube of radius `0.1` that meets the box's face at 27 degrees at
//!   the least (#378, #380), so the tube is meshed at 0.457 of the chord.
//! - **warped**: a wall `4.1 x 0.3 x 2.7` with one top corner lifted by 0.02 mm less an
//!   opening that ends in its sides (#526) or stands out of them by 0.03 mm (#525), as
//!   meshes. Mesh and exact faces are all but coplanar, which once took a search to its cap.
//! - **ruled** and **round**: a block of 2 m less a cylinder of 0.4 m through it, and less a
//!   sphere of 0.5 m through its face (#563): long facets, and facets that bend both ways.
//! - **crossing**: two cylinders of 0.5 m joined at 60 degrees (#563): trims that run across
//!   the facets.
//!
//! Each case is validated before it is timed: the report must be one
//! certified boolean bound within the request, beside its mesh-to-exact one
//! (#329, #348), the planar one and the opening that stands out within `1e-10`, and the
//! flush one within its readings, 0.016 mm.

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{BooleanOperator, Point3, Tolerance, Transform2, Transform3, Vec2, Vec3};
use axiolid_mesh::TriMesh;
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::deviation::{
    BOOLEAN_ROUNDING_FLOOR, COINCIDENT_OPERANDS, MESH_TO_EXACT, TOLERANCE_READINGS,
};
use axiolid_mesh_compile::{DeviationBound, DeviationPath, ReferenceMeshCompiler};
use axiolid_mesh_compile_contract::MeshCompiler;
use axiolid_model::{
    GeometryGraph, GeometryGraphBuilder, GeometryNode, Instance, NodeId, SolidOperation,
};
use axiolid_primitive::Primitive;
use axiolid_profile::{CircleProfile, Profile, RectangleProfile};
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};
use std::hint::black_box;

const REQUEST: f64 = 1e-3;

fn rectangle(x: f64, y: f64) -> Profile {
    Profile::Rectangle(RectangleProfile {
        x,
        y,
        thickness: None,
        outer_radius: None,
        inner_radius: None,
    })
}

struct Graph(GeometryGraphBuilder);

impl Graph {
    fn push(&mut self, node: GeometryNode) -> NodeId {
        self.0.push(node).expect("a valid node")
    }

    fn extrusion(&mut self, profile: Profile, depth: f64) -> NodeId {
        let profile = self.push(GeometryNode::Profile(profile));
        self.push(GeometryNode::SolidOperation(SolidOperation::Extrusion {
            profile,
            direction: Vec3::Z,
            depth,
        }))
    }

    fn place(&mut self, source: NodeId, transform: Transform3) -> NodeId {
        self.push(GeometryNode::Instance(Instance { source, transform }))
    }

    fn difference(&mut self, left: NodeId, right: NodeId) -> NodeId {
        self.boolean(left, right, BooleanOperator::Difference)
    }

    fn boolean(&mut self, left: NodeId, right: NodeId, operator: BooleanOperator) -> NodeId {
        self.push(GeometryNode::SolidOperation(SolidOperation::Boolean {
            left,
            right,
            operator,
        }))
    }

    fn finish(self, root: NodeId) -> (GeometryGraph, NodeId) {
        (self.0.finish(vec![root]).expect("a valid graph"), root)
    }
}

/// The wall less two doors, as #312 builds it.
fn planar() -> (GeometryGraph, NodeId) {
    let mut g = Graph(GeometryGraphBuilder::new());
    let derived = |x: f64, y: f64, transform: Transform2| Profile::Derived {
        basis: Box::new(rectangle(x, y)),
        transform,
    };
    let wall = derived(
        3.65,
        0.25,
        Transform2::from_cols(Vec2::NEG_X, Vec2::NEG_Y, Vec2::new(1.825, 0.0)),
    );
    let mut net = g.extrusion(wall, 3.67);
    for x in [3.325, 1.35] {
        let door = derived(
            1.01,
            2.26,
            Transform2::from_cols(Vec2::Y, Vec2::NEG_X, Vec2::new(1.13, 0.505)),
        );
        let door = g.extrusion(door, 0.25);
        let door = g.place(
            door,
            Transform3::from_cols(Vec3::Z, Vec3::NEG_X, Vec3::NEG_Y, Vec3::new(x, 0.125, 0.2)),
        );
        net = g.difference(net, door);
    }
    g.finish(net)
}

/// A block less a primitive.
fn block_less(tool: Primitive, at: Vec3) -> (GeometryGraph, NodeId) {
    let mut g = Graph(GeometryGraphBuilder::new());
    let (x, y, z) = (2.0, 2.0, 2.0);
    let block = g.push(GeometryNode::Primitive(Primitive::Block { x, y, z }));
    let tool = g.push(GeometryNode::Primitive(tool));
    let tool = g.place(tool, Transform3::from_translation(at));
    let cut = g.difference(block, tool);
    g.finish(cut)
}

/// Two cylinders whose axes cross at 60 degrees, as one.
fn crossing() -> (GeometryGraph, NodeId) {
    let mut g = Graph(GeometryGraphBuilder::new());
    let (radius, height) = (0.5, 4.0);
    let centred = Transform3::from_translation(Vec3::Z * -0.5 * height);
    let mut pipe = |by: Transform3| {
        let pipe = g.push(GeometryNode::Primitive(Primitive::Cylinder {
            radius,
            height,
        }));
        g.place(pipe, by * centred)
    };
    let upright = pipe(Transform3::IDENTITY);
    let leaning = pipe(Transform3::from_rotation_x(std::f64::consts::FRAC_PI_3));
    let joined = g.boolean(upright, leaning, BooleanOperator::Union);
    g.finish(joined)
}

/// The wall with a round window, under a building placement.
fn curved() -> (GeometryGraph, NodeId) {
    let building =
        Transform3::from_translation(Vec3::new(12.5, -4.0, 3.2)) * Transform3::from_rotation_z(0.6);
    let mut g = Graph(GeometryGraphBuilder::new());
    let wall = g.extrusion(rectangle(6.0, 0.3), 3.0);
    let wall = g.place(wall, building);
    let window = g.extrusion(
        Profile::Circle(CircleProfile {
            radius: 0.4,
            thickness: None,
        }),
        1.0,
    );
    let across = Transform3::from_translation(Vec3::new(0.8, 0.5, 1.5))
        * Transform3::from_rotation_x(std::f64::consts::FRAC_PI_2);
    let window = g.place(window, building * across);
    let cut = g.difference(wall, window);
    g.finish(cut)
}

/// The box and the bent tube of #378, intersected: the tube meets the
/// box's face obliquely.
fn oblique() -> (GeometryGraph, NodeId) {
    let mut g = Graph(GeometryGraphBuilder::new());
    let block = g.extrusion(rectangle(0.4, 0.5), 6.0);
    let profile = g.push(GeometryNode::Profile(Profile::Circle(CircleProfile {
        radius: 0.1,
        thickness: None,
    })));
    let tube = g.push(GeometryNode::SolidOperation(SolidOperation::Revolution {
        profile,
        axis_origin: Point3::new(-1.0, 0.0, 0.0),
        axis_direction: Vec3::NEG_Y,
        angle: std::f64::consts::FRAC_PI_2,
    }));
    let cut = g.boolean(block, tube, BooleanOperator::Intersection);
    g.finish(cut)
}

/// The wall with a lifted corner less an opening `out` past its sides, both meshes.
fn warped(out: f64) -> (GeometryGraph, NodeId) {
    let mut g = Graph(GeometryGraphBuilder::new());
    let mut block = |low: [f64; 3], high: [f64; 3], lift: f64| {
        let quads = [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ];
        let corner = |k: usize| {
            let at = |axis: usize| [low, high][k >> axis & 1][axis];
            Point3::new(at(0), at(1), at(2) + if k == 7 { lift } else { 0.0 })
        };
        let indices = quads
            .iter()
            .flat_map(|q| [q[0], q[1], q[2], q[0], q[2], q[3]]);
        g.push(GeometryNode::TriMesh(TriMesh::new(
            (0..8).map(corner).collect(),
            indices.collect(),
        )))
    };
    let wall = block([0.0; 3], [4.1, 0.3, 2.7], 2e-5);
    let opening = block([1.1, -out, 0.9], [2.3, 0.3 + out, 2.1], 0.0);
    let cut = g.difference(wall, opening);
    g.finish(cut)
}

fn deviation_report(c: &mut Criterion) {
    let mut group = c.benchmark_group("deviation/boolean");
    group.sample_size(10);
    let options = ExecutionOptions::new(Tolerance::new(REQUEST, 1e-9).expect("a tolerance"))
        .with_chord_error(REQUEST)
        .expect("a chord error");
    let compiler = ReferenceMeshCompiler::new(BoolmeshBoolean::new());
    let (radius, height) = (0.4, 4.0);
    let through = Primitive::Cylinder { radius, height };
    let ball = Primitive::Sphere { radius: 0.5 };
    for (name, (graph, root), ceiling) in [
        ("planar", planar(), 1e-10),
        ("curved", curved(), REQUEST),
        ("oblique", oblique(), REQUEST),
        (
            "ruled",
            block_less(through, Vec3::new(0.1, 0.2, -2.0)),
            REQUEST,
        ),
        ("round", block_less(ball, Vec3::X * 1.05), REQUEST),
        ("crossing", crossing(), REQUEST),
        ("warped_flush", warped(0.0), 1.6e-5),
        ("warped_out", warped(3e-5), 1e-10),
    ] {
        let (_, report) = compiler
            .compile_mesh_with_deviation(&graph, root, &options)
            .expect("the boolean compiles");
        // Besides the measurement, at most how far faces read as one
        // surface within tolerance moved an operand (#324), and the readings
        // and rounding floor that widen it (#421).
        let measured: Vec<_> = report
            .contributions
            .iter()
            .filter(|c| {
                ![
                    COINCIDENT_OPERANDS,
                    TOLERANCE_READINGS,
                    BOOLEAN_ROUNDING_FLOOR,
                    MESH_TO_EXACT,
                ]
                .contains(&c.detail)
            })
            .collect();
        let [contribution] = measured.as_slice() else {
            panic!("{name}: one measured contribution expected, got {report:?}");
        };
        assert_eq!(contribution.path, DeviationPath::Boolean, "{name}");
        let DeviationBound::Certified(bound) = contribution.bound else {
            panic!("{name}: a certified bound expected, got {report:?}");
        };
        assert!(
            bound <= ceiling,
            "{name}: bound {bound:e} above {ceiling:e}"
        );
        // Each result is also measured from the mesh to it (#329, #348).
        let reverse: Vec<_> = report
            .contributions
            .iter()
            .filter(|c| c.detail == MESH_TO_EXACT)
            .collect();
        match reverse.as_slice() {
            [c] => assert!(
                matches!(c.bound, DeviationBound::Certified(r) if r <= ceiling),
                "{name}: {report:?}"
            ),
            _ => panic!("{name}: mesh to exact contributions {reverse:?}"),
        }
        eprintln!("{name}: bound {bound:e}");
        group.bench_with_input(BenchmarkId::new("mesh", name), &root, |b, &root| {
            b.iter(|| {
                black_box(
                    compiler
                        .compile_mesh_reported(black_box(&graph), root, &options)
                        .expect("a mesh"),
                )
            })
        });
        group.bench_with_input(
            BenchmarkId::new("mesh_and_report", name),
            &root,
            |b, &root| {
                b.iter(|| {
                    black_box(
                        compiler
                            .compile_mesh_with_deviation(black_box(&graph), root, &options)
                            .expect("a mesh and its report"),
                    )
                })
            },
        );
    }
    group.finish();
}

criterion_group!(benches, deviation_report);
criterion_main!(benches);
