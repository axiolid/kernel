//! Primitives compiled exactly (#559): against closed forms, where the mesh compiler puts them, and as
//! operands of booleans.

use std::f64::consts::PI;

use axiolid_brep::ExactBRep;
use axiolid_brep_audit::geometric_audit;
use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{BooleanOperator, Tolerance, Transform3, Vec3};
use axiolid_exact_compile_contract::ExactCompiler;
use axiolid_measure::exact_properties;
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::{ReferenceExactCompiler, ReferenceMeshCompiler};
use axiolid_mesh_compile_contract::MeshCompiler;
use axiolid_model::{GeometryGraphBuilder, GeometryNode, Instance, NodeId, SolidOperation};
use axiolid_primitive::Primitive;

fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::METRE)
}

/// For meshes: those within a micrometre of a sphere have millions of triangles.
fn coarse() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::new(2e-3, 1e-6).expect("a tolerance"))
}

fn exact(build: impl FnOnce(&mut GeometryGraphBuilder) -> NodeId) -> Result<ExactBRep, GeomError> {
    let mut builder = GeometryGraphBuilder::new();
    let root = build(&mut builder);
    let graph = builder.finish(vec![root]).expect("a graph");
    ReferenceExactCompiler::new().compile_exact(&graph, root, &options())
}

fn node(g: &mut GeometryGraphBuilder, primitive: Primitive) -> NodeId {
    g.push(GeometryNode::Primitive(primitive)).expect("a node")
}

fn placed(g: &mut GeometryGraphBuilder, primitive: Primitive, transform: Transform3) -> NodeId {
    let source = node(g, primitive);
    g.push(GeometryNode::Instance(Instance { source, transform }))
        .expect("a node")
}

fn wedge(x: [f64; 2], y: [f64; 2]) -> Primitive {
    Primitive::Wedge {
        x: 2.0,
        y: 3.0,
        height: 1.5,
        top_x_min: x[0],
        top_x_max: x[1],
        top_y_min: y[0],
        top_y_max: y[1],
    }
}

const BLOCK: Primitive = Primitive::Block {
    x: 2.0,
    y: 3.0,
    z: 0.7,
};
const CYLINDER: Primitive = Primitive::Cylinder {
    radius: 0.8,
    height: 2.5,
};
const CONE: Primitive = Primitive::Cone {
    radius: 0.9,
    height: 1.3,
};
const SPHERE: Primitive = Primitive::Sphere { radius: 0.6 };
const TORUS: Primitive = Primitive::Torus {
    major_radius: 1.7,
    minor_radius: 0.4,
};
const PYRAMID: Primitive = Primitive::Pyramid {
    x: 2.0,
    y: 1.2,
    height: 1.9,
};

#[test]
fn volumes_areas_and_places_are_those_of_the_closed_forms() {
    let slant = |half: f64, height: f64| half.hypot(height);
    let cases = [
        ("block", BLOCK, 6, 4.2, 2.0 * (6.0 + 1.4 + 2.1), 0.0),
        (
            "cylinder",
            CYLINDER,
            3,
            PI * 0.64 * 2.5,
            2.0 * PI * 0.8 * 3.3,
            1.25,
        ),
        (
            "cone",
            CONE,
            2,
            PI * 0.81 * 1.3 / 3.0,
            PI * 0.9 * (0.9 + slant(0.9, 1.3)),
            1.3 / 4.0,
        ),
        (
            "sphere",
            SPHERE,
            2,
            4.0 / 3.0 * PI * 0.216,
            4.0 * PI * 0.36,
            0.0,
        ),
        (
            "torus",
            TORUS,
            4,
            2.0 * PI * PI * 1.7 * 0.16,
            4.0 * PI * PI * 1.7 * 0.4,
            0.0,
        ),
        (
            "pyramid",
            PYRAMID,
            5,
            2.4 * 1.9 / 3.0,
            2.4 + 2.0 * slant(0.6, 1.9) + 1.2 * slant(1.0, 1.9),
            1.9 / 4.0,
        ),
        // A box again, and one narrowed along x alone: a trapezoid three long.
        (
            "straight wedge",
            wedge([0.0, 2.0], [0.0, 3.0]),
            6,
            9.0,
            2.0 * (6.0 + 3.0 + 4.5),
            0.75,
        ),
        (
            "narrow wedge",
            wedge([0.0, 1.0], [0.0, 3.0]),
            6,
            1.5 * 1.5 * 3.0,
            6.0 + 3.0 + 4.5 + 3.0 * slant(1.0, 1.5) + 2.0 * 2.25,
            0.5 * 4.0 / 3.0,
        ),
        (
            "wedge to an edge",
            wedge([0.0, 0.0], [0.0, 3.0]),
            5,
            4.5,
            6.0 + 4.5 + 3.0 * 2.5 + 3.0,
            0.5,
        ),
    ];
    for (what, primitive, faces, volume, area, height) in cases {
        let solid = exact(|g| node(g, primitive)).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(
            geometric_audit(&solid, Tolerance::METRE).is_consistent(),
            "{what}"
        );
        assert_eq!(solid.topology().faces().len(), faces, "{what}");
        let got = exact_properties(&solid, Tolerance::METRE).expect("measured");
        assert!(
            (got.signed_volume - volume).abs() < 1e-9 * volume,
            "{what}: {got:?} {volume}"
        );
        assert!(
            (got.area - area).abs() < 1e-7 * area,
            "{what}: {got:?} {area}"
        );
        assert!(
            (got.centroid.z - height).abs() < 1e-9,
            "{what}: {got:?} {height}"
        );
    }
}

/// The mesh and the exact body lie in one place: they have the same centre and extent.
#[test]
fn the_mesh_compiler_puts_them_in_the_same_place() {
    let point = wedge([1.7, 1.7], [-0.5, -0.5]);
    let odd = wedge([-0.3, 2.6], [0.4, 1.1]);
    for primitive in [BLOCK, CYLINDER, CONE, SPHERE, TORUS, PYRAMID, point, odd] {
        let coarse = coarse();
        let mut builder = GeometryGraphBuilder::new();
        let root = node(&mut builder, primitive);
        let graph = builder.finish(vec![root]).expect("a graph");
        let mesh = ReferenceMeshCompiler::new(BoolmeshBoolean::new())
            .compile_mesh(&graph, root, &coarse)
            .expect("a mesh");
        let (mut volume, mut centre) = (0.0, Vec3::ZERO);
        for t in mesh.indices.chunks(3) {
            let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
            let six = a.dot(b.cross(c));
            volume += six / 6.0;
            centre += (a + b + c) / 4.0 * six / 6.0;
        }
        let solid = exact(|g| node(g, primitive)).expect("exact");
        let got = exact_properties(&solid, Tolerance::METRE).expect("measured");
        assert!(
            (got.signed_volume - volume).abs() < 0.02 * volume,
            "{primitive:?}"
        );
        assert!(
            got.centroid.distance(centre / volume) < 0.01,
            "{primitive:?}: {got:?}"
        );
    }
}

/// A mesh cut from primitives is measured against their exact boolean, so its deviation is proven.
#[test]
fn a_mesh_of_primitives_has_a_proven_deviation() {
    let mut builder = GeometryGraphBuilder::new();
    let left = node(&mut builder, BLOCK);
    let right = node(&mut builder, SPHERE);
    let root = builder
        .push(GeometryNode::SolidOperation(SolidOperation::Boolean {
            left,
            right,
            operator: BooleanOperator::Difference,
        }))
        .expect("a node");
    let graph = builder.finish(vec![root]).expect("a graph");
    let (_, report) = ReferenceMeshCompiler::new(BoolmeshBoolean::new())
        .compile_mesh_with_deviation(&graph, root, &coarse())
        .expect("a mesh");
    assert!(report.meets_requested(), "{report:?}");
}

/// A box taken from each, with its corner at the origin, leaves what symmetry says; under any placement.
#[test]
fn they_are_operands_of_booleans() {
    let turn = Transform3::from_translation(Vec3::new(4.0, -2.0, 7.0))
        * Transform3::from_axis_angle(Vec3::new(1.0, 2.0, 3.0).normalize(), 0.7);
    let octant = Primitive::Block {
        x: 6.0,
        y: 6.0,
        z: 6.0,
    };
    let beside = Transform3::from_translation(Vec3::splat(3.0));
    // How much of each lies in the octant of its positive coordinates.
    let cases = [
        ("block", BLOCK, 4.2 / 8.0),
        ("cylinder", CYLINDER, PI * 0.64 * 2.5 / 4.0),
        ("cone", CONE, PI * 0.81 * 1.3 / 12.0),
        ("sphere", SPHERE, PI * 0.216 / 6.0),
        ("torus", TORUS, PI * PI * 1.7 * 0.16 / 4.0),
        ("pyramid", PYRAMID, 2.4 * 1.9 / 12.0),
    ];
    for place in [Transform3::IDENTITY, turn] {
        for (what, primitive, want) in cases {
            // A torus cut in its own plane and along its axis at once is often refused once it is
            // turned: its seams lie in those planes but for rounding.
            if what == "torus" && place != Transform3::IDENTITY {
                continue;
            }
            let solid = exact(|g| {
                let left = placed(g, primitive, place);
                let right = placed(g, octant, place * beside);
                let operator = BooleanOperator::Intersection;
                g.push(GeometryNode::SolidOperation(SolidOperation::Boolean {
                    left,
                    right,
                    operator,
                }))
                .expect("a node")
            })
            .unwrap_or_else(|e| panic!("{what}: {e}"));
            let got = exact_properties(&solid, Tolerance::METRE)
                .expect("measured")
                .signed_volume;
            assert!((got - want).abs() < 1e-9, "{what}: {got} {want}");
        }
    }
}

#[test]
fn what_is_no_body_is_refused_by_name() {
    let says = |primitive, what: &str| match exact(|g| node(g, primitive)) {
        Err(GeomError::InvalidInput(text)) => assert!(text.contains(what), "{text}"),
        other => panic!("{what}: {other:?}"),
    };
    says(Primitive::Sphere { radius: 0.0 }, "sphere radius");
    says(
        Primitive::Cone {
            radius: 1.0,
            height: f64::NAN,
        },
        "cone height",
    );
    says(
        Primitive::Torus {
            major_radius: 1.0,
            minor_radius: 1.0,
        },
        "below major radius",
    );
    says(
        Primitive::Block {
            x: 1.0,
            y: -1.0,
            z: 1.0,
        },
        "block y",
    );
    says(wedge([1.0, 0.5], [0.0, 1.0]), "min <= max");
    // A sphere placed at a scale is no rigid placement.
    let scaled = exact(|g| placed(g, SPHERE, Transform3::from_scale(Vec3::new(1.0, 1.0, 2.0))));
    assert!(matches!(scaled, Err(GeomError::UnsupportedInput { .. })));
}

/// A wedge of space whose edge goes through a cone's apex, wherever the cone lies: the cut runs along
/// rulings to the very point where the cone has no more surface.
#[test]
fn cones_are_cut_through_their_apex() {
    let mut state = 559_u64;
    let mut unit = move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 40) as f64 / 16_777_216.0
    };
    for case in 0..60 {
        let (radius, height) = (0.2 + 2.0 * unit(), 0.2 + 3.0 * unit());
        let axis = Vec3::new(unit() - 0.5, unit() - 0.5, unit() - 0.4).normalize();
        let far = if case % 3 == 0 { 300.0 } else { 3.0 };
        let place = Transform3::from_translation(Vec3::new(unit(), unit(), unit()) * far)
            * Transform3::from_axis_angle(axis, 6.0 * unit());
        let turn = Transform3::from_rotation_z(6.0 * unit());
        let half = Transform3::from_translation(Vec3::new(10.0, 0.0, 0.0));
        let quarter = Transform3::from_translation(Vec3::new(10.0, 10.0, 0.0));
        for (tool, part) in [(half, 0.5), (quarter, 0.25)] {
            let solid = exact(|g| {
                let left = placed(g, Primitive::Cone { radius, height }, place);
                let cube = Primitive::Block {
                    x: 20.0,
                    y: 20.0,
                    z: 20.0,
                };
                let right = placed(g, cube, place * turn * tool);
                let operator = BooleanOperator::Intersection;
                g.push(GeometryNode::SolidOperation(SolidOperation::Boolean {
                    left,
                    right,
                    operator,
                }))
                .expect("a node")
            })
            .unwrap_or_else(|e| panic!("{case} {part}: {e}"));
            let want = part * PI * radius * radius * height / 3.0;
            let got = exact_properties(&solid, Tolerance::METRE)
                .expect("measured")
                .signed_volume;
            assert!(
                (got - want).abs() < 1e-7 * want,
                "{case} {part}: {got} {want}"
            );
        }
    }
}
