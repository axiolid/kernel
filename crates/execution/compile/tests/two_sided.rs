//! `DeviationReport::two_sided` bounds both directions, or is `None` (#492).
//!
//! The other tests sample the exact surface against the mesh; here points
//! of the mesh are measured against the exact shape in closed form, and none
//! may lie further from it than `two_sided` says. A path that certifies one
//! direction only (a branch and bound over the exact surface, a boolean
//! with a curved exact result) must say `None`, whatever `bound` is.

use std::f64::consts::{FRAC_PI_2, TAU};

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{BooleanOperator, Point2, Point3, Scalar, Tolerance, Transform3, Vec3};
use axiolid_curve::{Curve3, Ellipse3, Polyline3};
use axiolid_mesh::TriMesh;
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::{DeviationReport, ReferenceMeshCompiler};
use axiolid_model::{GeometryGraphBuilder, GeometryNode, Instance, NodeId, SolidOperation};
use axiolid_primitive::Primitive;
use axiolid_profile::{CircleProfile, Profile, RectangleProfile};

fn compile(build: impl FnOnce(&mut GeometryGraphBuilder) -> NodeId) -> (TriMesh, DeviationReport) {
    let options = ExecutionOptions::new(Tolerance::new(1e-6, 1e-9).unwrap())
        .with_chord_error(1e-3)
        .unwrap();
    let mut builder = GeometryGraphBuilder::new();
    let root = build(&mut builder);
    let graph = builder.finish(vec![root]).expect("a valid graph");
    let (outcome, report) = ReferenceMeshCompiler::new(BoolmeshBoolean::new())
        .compile_mesh_with_deviation(&graph, root, &options)
        .expect("the body compiles");
    (outcome.mesh, report)
}

fn push(g: &mut GeometryGraphBuilder, node: GeometryNode) -> NodeId {
    g.push(node).expect("a valid node")
}

fn circle(radius: Scalar) -> Profile {
    Profile::Circle(CircleProfile {
        radius,
        thickness: None,
    })
}

fn rectangle(x: Scalar, y: Scalar) -> Profile {
    Profile::Rectangle(RectangleProfile {
        x,
        y,
        thickness: None,
        outer_radius: None,
        inner_radius: None,
    })
}

fn extrusion(g: &mut GeometryGraphBuilder, profile: Profile, depth: Scalar) -> NodeId {
    let profile = push(g, GeometryNode::Profile(profile));
    push(
        g,
        GeometryNode::SolidOperation(SolidOperation::Extrusion {
            profile,
            direction: Vec3::Z,
            depth,
        }),
    )
}

fn difference(g: &mut GeometryGraphBuilder, left: NodeId, right: NodeId) -> NodeId {
    push(
        g,
        GeometryNode::SolidOperation(SolidOperation::Boolean {
            left,
            right,
            operator: BooleanOperator::Difference,
        }),
    )
}

fn swept(g: &mut GeometryGraphBuilder, curve: Curve3, range: Option<(Scalar, Scalar)>) -> NodeId {
    let directrix = push(g, GeometryNode::Curve3(curve));
    push(
        g,
        GeometryNode::SolidOperation(SolidOperation::SweptDisk {
            directrix,
            radius: 0.1,
            inner_radius: None,
            parameter_range: range,
            fillet_radius: None,
        }),
    )
}

/// The largest distance `to` finds over a lattice on every triangle.
fn furthest(mesh: &TriMesh, to: impl Fn(Point3) -> Scalar) -> Scalar {
    const N: usize = 8;
    let mut worst: Scalar = 0.0;
    for t in mesh.indices.as_chunks::<3>().0 {
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        for i in 0..=N {
            for j in 0..=N - i {
                let (u, v) = (i as Scalar / N as Scalar, j as Scalar / N as Scalar);
                worst = worst.max(to(a + (b - a) * u + (c - a) * v));
            }
        }
    }
    worst
}

/// The mesh is within `two_sided` of the exact shape, and that is not
/// slack: the measured distance is at least a quarter of it.
fn assert_enclosed(
    name: &str,
    (mesh, report): &(TriMesh, DeviationReport),
    to: impl Fn(Point3) -> Scalar,
) {
    let two_sided = report
        .two_sided
        .unwrap_or_else(|| panic!("{name}: {report:?}"));
    assert_eq!(report.two_sided, report.bound, "{name}: {report:?}");
    let worst = furthest(mesh, to);
    eprintln!("{name}: two-sided {two_sided:e}, measured {worst:e}");
    assert!(worst <= two_sided, "{name}: {worst:e} above {two_sided:e}");
    assert!(worst >= 0.25 * two_sided, "{name}: {worst:e}");
}

/// The distance of `(rho, z)` from the boundary of the box `[0, r] x [z0, z1]`,
/// the half section of a cylinder.
fn cylinder(p: Point3, r: Scalar, (z0, z1): (Scalar, Scalar)) -> Scalar {
    let q = Point2::new(
        p.x.hypot(p.y) - r,
        (p.z - 0.5 * (z0 + z1)).abs() - 0.5 * (z1 - z0),
    );
    (q.max(Point2::ZERO).length() + q.x.max(q.y).min(0.0)).abs()
}

fn torus(p: Point3, major: Scalar, minor: Scalar) -> Scalar {
    ((p.x.hypot(p.y) - major).hypot(p.z) - minor).abs()
}

#[test]
fn a_curved_extrusion_is_bounded_both_ways() {
    let built = compile(|g| extrusion(g, circle(0.4), 1.5));
    assert_enclosed("extrusion", &built, |p| cylinder(p, 0.4, (0.0, 1.5)));

    // A placement grows both directions by its stretch and its rounding.
    let placed = compile(|g| {
        let source = extrusion(g, circle(0.2), 0.75);
        push(
            g,
            GeometryNode::Instance(Instance {
                source,
                transform: Transform3::from_translation(Vec3::new(0.0, 0.0, 3.0))
                    * Transform3::from_scale(Vec3::splat(2.0)),
            }),
        )
    });
    assert_enclosed("placed extrusion", &placed, |p| {
        cylinder(p, 0.4, (3.0, 4.5))
    });
}

#[test]
fn a_revolution_is_bounded_both_ways() {
    let built = compile(|g| {
        let profile = push(
            g,
            GeometryNode::Profile(Profile::Derived {
                basis: Box::new(circle(0.25)),
                transform: axiolid_core::Transform2::from_translation(Point2::new(1.0, 0.0)),
            }),
        );
        push(
            g,
            GeometryNode::SolidOperation(SolidOperation::Revolution {
                profile,
                axis_origin: Point3::ZERO,
                axis_direction: Vec3::Y,
                angle: TAU,
            }),
        )
    });
    assert_enclosed("revolution", &built, |p| {
        torus(Point3::new(p.x, p.z, p.y), 1.0, 0.25)
    });
}

#[test]
fn round_primitives_are_bounded_both_ways() {
    let primitive = |p: Primitive| compile(|g| push(g, GeometryNode::Primitive(p)));
    assert_enclosed(
        "sphere",
        &primitive(Primitive::Sphere { radius: 0.6 }),
        |p| (p.length() - 0.6).abs(),
    );
    assert_enclosed(
        "torus",
        &primitive(Primitive::Torus {
            major_radius: 1.0,
            minor_radius: 0.25,
        }),
        |p| torus(p, 1.0, 0.25),
    );
    assert_enclosed(
        "cylinder",
        &primitive(Primitive::Cylinder {
            radius: 0.3,
            height: 0.5,
        }),
        |p| cylinder(p, 0.3, (0.0, 0.5)),
    );
}

/// A pipe round a right-angled corner: both exact tubes are cut by the mitre
/// plane `x + y = 1`, so a wall point is off the tube on its own side.
#[test]
fn a_mitred_pipe_is_bounded_both_ways() {
    let built = compile(|g| {
        let corner = Curve3::Polyline(Polyline3 {
            points: vec![
                Point3::ZERO,
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
            ],
            closed: false,
        });
        swept(g, corner, None)
    });
    assert_enclosed("mitred pipe", &built, |p| {
        let (along, off) = if (p.x - 1.0) + p.y <= 0.0 {
            (p.x, p.y.hypot(p.z))
        } else {
            (1.0 - p.y, (p.x - 1.0).hypot(p.z))
        };
        // The end disks are planar: a point of one is in it but for the rim.
        if along.abs() < 1e-12 {
            (off - 0.1).max(0.0)
        } else {
            (off - 0.1).abs()
        }
    });
}

#[test]
fn a_tube_certified_by_branch_and_bound_is_one_sided() {
    let (_, report) = compile(|g| {
        let ellipse = Curve3::Ellipse(Ellipse3 {
            frame: axiolid_core::Frame3 {
                origin: Point3::ZERO,
                x: Vec3::X,
                y: Vec3::Y,
                z: Vec3::Z,
            },
            semi_axis_x: 1.0,
            semi_axis_y: 0.6,
        });
        swept(g, ellipse, Some((0.3, 1.8)))
    });
    assert!(report.meets_requested(), "{report:?}");
    assert_eq!(report.two_sided, None, "{report:?}");
}

#[test]
fn a_boolean_is_two_sided_where_its_exact_result_has_closed_form_feet() {
    let wall_less = |tool: Profile| {
        compile(move |g| {
            let wall = extrusion(g, rectangle(4.0, 0.3), 3.0);
            let tool = extrusion(g, tool, 1.0);
            let tool = push(
                g,
                GeometryNode::Instance(Instance {
                    source: tool,
                    transform: Transform3::from_translation(Vec3::new(0.0, 0.5, 1.5))
                        * Transform3::from_rotation_x(FRAC_PI_2),
                }),
            );
            difference(g, wall, tool)
        })
    };
    let (_, planar) = wall_less(rectangle(1.0, 1.2));
    assert!(planar.bound.is_some(), "{planar:?}");
    assert_eq!(planar.two_sided, planar.bound, "{planar:?}");
    // A round window is a cylinder (#348).
    let (_, curved) = wall_less(circle(0.4));
    assert!(curved.two_sided.is_some(), "{curved:?}");
    assert_eq!(curved.two_sided, curved.bound, "{curved:?}");
    assert!(curved.meets_requested(), "{curved:?}");
}

#[test]
fn an_unbounded_part_leaves_neither_bound() {
    let (_, report) = compile(|g| {
        let block = push(
            g,
            GeometryNode::Primitive(Primitive::Block {
                x: 1.0,
                y: 1.0,
                z: 1.0,
            }),
        );
        let ball = push(
            g,
            GeometryNode::Primitive(Primitive::Sphere { radius: 0.3 }),
        );
        // No exact boundary is placed at a scale.
        let ball = push(
            g,
            GeometryNode::Instance(Instance {
                source: ball,
                transform: Transform3::from_scale(Vec3::splat(2.0)),
            }),
        );
        difference(g, block, ball)
    });
    assert_eq!((report.bound, report.two_sided), (None, None));
}
