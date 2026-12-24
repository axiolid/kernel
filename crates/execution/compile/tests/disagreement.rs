//! `DeviationReport::disagreement`: the mesh and the exact solid disagree about
//! no point further than it from the operands' surfaces (#513).
//!
//! Every shape here has a closed form for "inside" and for the distance to its
//! operands' surfaces. Points are sampled about those surfaces, where the two
//! can differ, and the volumes compared with the closed ones.

use std::f64::consts::{FRAC_PI_2, PI};

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{BooleanOperator, Plane3, Point3, Scalar, Tolerance, Transform3, Vec3};
use axiolid_curve::{Curve3, Ellipse3};
use axiolid_inspect::contains;
use axiolid_mesh::TriMesh;
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::{DeviationReport, ReferenceMeshCompiler};
use axiolid_model::{GeometryGraphBuilder, GeometryNode, Instance, NodeId, SolidOperation};
use axiolid_primitive::{HalfSpace, Primitive};
use axiolid_profile::{CircleProfile, Profile, RectangleProfile};
use BooleanOperator::{Difference, Intersection, Union};

const BUDGET: Scalar = 1e-3;

fn compile(build: impl FnOnce(&mut GeometryGraphBuilder) -> NodeId) -> (TriMesh, DeviationReport) {
    let options = ExecutionOptions::new(Tolerance::new(1e-6, 1e-9).unwrap())
        .with_chord_error(BUDGET)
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

fn rod(g: &mut GeometryGraphBuilder, radius: Scalar, depth: Scalar) -> NodeId {
    let circle = Profile::Circle(CircleProfile {
        radius,
        thickness: None,
    });
    extrusion(g, circle, depth)
}

fn slab(g: &mut GeometryGraphBuilder, x: Scalar, y: Scalar, depth: Scalar) -> NodeId {
    let rectangle = Profile::Rectangle(RectangleProfile {
        x,
        y,
        thickness: None,
        outer_radius: None,
        inner_radius: None,
    });
    extrusion(g, rectangle, depth)
}

fn place(g: &mut GeometryGraphBuilder, source: NodeId, transform: Transform3) -> NodeId {
    push(g, GeometryNode::Instance(Instance { source, transform }))
}

fn boolean(
    g: &mut GeometryGraphBuilder,
    left: NodeId,
    right: NodeId,
    operator: BooleanOperator,
) -> NodeId {
    push(
        g,
        GeometryNode::SolidOperation(SolidOperation::Boolean {
            left,
            right,
            operator,
        }),
    )
}

/// The signed distance of an axis-aligned box about `centre`, negative inside;
/// of the right sign everywhere.
fn cuboid(p: Point3, centre: Point3, half: Vec3) -> Scalar {
    let q = (p - centre).abs() - half;
    q.max(Vec3::ZERO).length() + q.max_element().min(0.0)
}

/// The same for a cylinder about the axis through `centre` along unit `axis`.
fn cylinder(p: Point3, centre: Point3, axis: Vec3, radius: Scalar, half: Scalar) -> Scalar {
    let d = p - centre;
    let along = d.dot(axis);
    let q = ((d - axis * along).length() - radius, along.abs() - half);
    q.0.max(0.0).hypot(q.1.max(0.0)) + q.0.max(q.1).min(0.0)
}

struct Random(u64);

impl Random {
    fn next(&mut self) -> Scalar {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as Scalar / (1_u64 << 53) as Scalar
    }
}

/// Samples points about the operands' surfaces (signed distances `operands`),
/// and holds every one the mesh and `inside` disagree about to the report.
/// Returns the number of those and how far the furthest was.
fn assert_near(
    name: &str,
    (mesh, report): &(TriMesh, DeviationReport),
    operands: &[&dyn Fn(Point3) -> Scalar],
    inside: impl Fn(&[bool]) -> bool,
) -> (usize, Scalar) {
    let bound = report
        .disagreement
        .unwrap_or_else(|| panic!("{name}: {report:?}"));
    let (lo, hi) = mesh
        .positions
        .iter()
        .fold((mesh.positions[0], mesh.positions[0]), |(lo, hi), p| {
            (lo.min(*p), hi.max(*p))
        });
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    let (mut differ, mut worst, mut tried) = (0, 0.0_f64, 0);
    while tried < 3000 {
        let mut p = lo
            + (hi - lo + Vec3::splat(0.2)) * Vec3::new(random.next(), random.next(), random.next())
            - Vec3::splat(0.1);
        // Onto one operand's surface along its gradient, then a little off it.
        let to = operands[(random.next() * operands.len() as Scalar) as usize];
        for _ in 0..4 {
            let h = 1e-6;
            let gradient = Vec3::new(
                to(p + Vec3::X * h) - to(p - Vec3::X * h),
                to(p + Vec3::Y * h) - to(p - Vec3::Y * h),
                to(p + Vec3::Z * h) - to(p - Vec3::Z * h),
            )
            .normalize_or_zero();
            p -= gradient * to(p);
            if to(p).abs() < 1e-12 {
                p += gradient * (2.0 * bound * (random.next() - 0.5));
                break;
            }
        }
        tried += 1;
        let distances: Vec<Scalar> = operands.iter().map(|f| f(p)).collect();
        let near = distances.iter().map(|d| d.abs()).fold(1e9, Scalar::min);
        if near < 1e-9 {
            continue;
        }
        let sides: Vec<bool> = distances.iter().map(|d| *d < 0.0).collect();
        let Some(meshed) = contains(mesh, p) else {
            continue;
        };
        if meshed != inside(&sides) {
            assert!(near <= bound, "{name}: {p:?} is {near:e} off, {bound:e}");
            differ += 1;
            worst = worst.max(near);
        }
    }
    eprintln!("{name}: {bound:e}, {differ} differ, up to {worst:e}");
    (differ, worst)
}

fn volume(mesh: &TriMesh) -> Scalar {
    mesh.indices
        .as_chunks::<3>()
        .0
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize] - mesh.positions[0]);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

fn across(x: Scalar, z: Scalar) -> Transform3 {
    Transform3::from_translation(Vec3::new(x, 0.5, z)) * Transform3::from_rotation_x(FRAC_PI_2)
}

/// A wall with a round window: just above a chord budget, as the window's
/// tessellation is all there is to disagree about, and enough to bound the
/// volume.
#[test]
fn a_wall_with_a_round_window() {
    let built = compile(|g| {
        let wall = slab(g, 4.0, 0.3, 3.0);
        let window = rod(g, 0.4, 1.0);
        let window = place(g, window, across(0.3, 1.5));
        boolean(g, wall, window, Difference)
    });
    let wall = |p| cuboid(p, Point3::new(0.0, 0.0, 1.5), Vec3::new(2.0, 0.15, 1.5));
    let window = |p| cylinder(p, Point3::new(0.3, 0.0, 1.5), Vec3::Y, 0.4, 0.5);
    let (differ, worst) = assert_near("wall", &built, &[&wall, &window], |s| s[0] && !s[1]);
    assert!(differ > 20 && worst > 0.3 * BUDGET, "{differ}, {worst:e}");
    let bound = built.1.disagreement.unwrap();
    assert!((0.9 * BUDGET..1.1 * BUDGET).contains(&bound), "{bound:e}");
    let exact = 4.0 * 0.3 * 3.0 - PI * 0.16 * 0.3;
    let area = 2.0 * (4.0 * 0.3 + 4.0 * 3.0 + 0.3 * 3.0) + 2.0 * PI * 0.4 * 0.3;
    let off = (volume(&built.0) - exact).abs();
    assert!(off > 0.0 && off <= 1.1 * area * bound, "{off:e}");
}

/// A round column drilled across, a chain of cuts, a union: curved against
/// curved, which nothing measured both ways before.
#[test]
fn chains_and_curved_operands() {
    let built = compile(|g| {
        let column = rod(g, 0.5, 2.0);
        let hole = rod(g, 0.2, 1.0);
        let mut left = column;
        for z in [0.5, 1.4] {
            let hole = place(g, hole, across(0.05, z));
            left = boolean(g, left, hole, Difference);
        }
        let collar = rod(g, 0.6, 0.2);
        let collar = place(
            g,
            collar,
            Transform3::from_translation(Vec3::new(0.0, 0.0, 0.85)),
        );
        boolean(g, left, collar, Union)
    });
    let column = |p| cylinder(p, Point3::Z, Vec3::Z, 0.5, 1.0);
    let hole = |z: Scalar| move |p| cylinder(p, Point3::new(0.05, 0.0, z), Vec3::Y, 0.2, 0.5);
    let collar = |p| cylinder(p, Point3::new(0.0, 0.0, 0.95), Vec3::Z, 0.6, 0.1);
    // The holes end inside the column's round: their caps are operands' faces
    // too.
    let (differ, _) = assert_near(
        "column",
        &built,
        &[&column, &hole(0.5), &hole(1.4), &collar],
        |s| (s[0] && !s[1] && !s[2]) || s[3],
    );
    assert!(differ > 50, "{differ}");
    assert!(built.1.disagreement.unwrap() < 1.2 * BUDGET);
}

/// A boolean the exact compiler refuses has this bound and no other; so has one
/// placed, at its scale and at a site.
#[test]
fn a_boolean_with_no_exact_result() {
    let build = |g: &mut GeometryGraphBuilder| {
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
        let ball = place(g, ball, Transform3::from_scale(Vec3::splat(2.0)));
        boolean(g, block, ball, Difference)
    };
    let built = compile(build);
    assert_eq!((built.1.bound, built.1.two_sided), (None, None));
    let block = |p| cuboid(p, Point3::splat(0.5), Vec3::splat(0.5));
    let ball = |p: Point3| p.length() - 0.6;
    let (differ, _) = assert_near("block", &built, &[&block, &ball], |s| s[0] && !s[1]);
    assert!(differ > 20, "{differ}");

    let site = Vec3::new(600_300.0, 5_600_700.0, 40.0);
    let placed = compile(|g| {
        let source = build(g);
        place(
            g,
            source,
            Transform3::from_translation(site) * Transform3::from_scale(Vec3::splat(2.0)),
        )
    });
    let back = move |p: Point3| (p - site) / 2.0;
    let block = |p| 2.0 * cuboid(back(p), Point3::splat(0.5), Vec3::splat(0.5));
    let ball = |p| 2.0 * (back(p).length() - 0.6);
    assert_near("placed", &placed, &[&block, &ball], |s| s[0] && !s[1]);
    // The ball is meshed to half the budget and placed at twice its size.
    let bound = placed.1.disagreement.unwrap();
    assert!((0.9 * BUDGET..1.2 * BUDGET).contains(&bound), "{bound:e}");
}

/// A placed boolean as an operand: its own operands are placed with it, turned
/// over and at its scale.
#[test]
fn a_placed_boolean_is_cut_again() {
    let mirror = Vec3::new(-3.0, 3.0, 3.0);
    let built = compile(|g| {
        let block = slab(g, 1.0, 1.0, 1.0);
        let ball = push(
            g,
            GeometryNode::Primitive(Primitive::Sphere { radius: 0.4 }),
        );
        let ball = place(
            g,
            ball,
            Transform3::from_translation(Vec3::new(0.4, 0.3, 0.9)),
        );
        let scooped = boolean(g, block, ball, Difference);
        let scooped = place(g, scooped, Transform3::from_scale(mirror));
        let pin = slab(g, 0.4, 0.3, 4.0);
        boolean(g, scooped, pin, Difference)
    });
    let back = move |p: Point3| p / mirror;
    let block = |p| 3.0 * cuboid(back(p), Point3::new(0.0, 0.0, 0.5), Vec3::splat(0.5));
    let ball = |p| 3.0 * (back(p).distance(Point3::new(0.4, 0.3, 0.9)) - 0.4);
    let pin = |p| cuboid(p, Point3::new(0.0, 0.0, 2.0), Vec3::new(0.2, 0.15, 2.0));
    let (differ, _) = assert_near("cut again", &built, &[&block, &ball, &pin], |s| {
        s[0] && !s[1] && !s[2]
    });
    assert!(differ > 20, "{differ}");
    // The ball is meshed to a third of the budget and placed at three times; it is
    // all that is not flat.
    let bound = built.1.disagreement.unwrap();
    assert!((0.9 * BUDGET..1.2 * BUDGET).contains(&bound), "{bound:e}");
}

/// Clips keep the side the half-space says, from either operand's place, and
/// through a mirroring placement.
#[test]
fn clips_by_half_spaces() {
    let plane = |x: Scalar, agreement: bool| {
        GeometryNode::HalfSpace(HalfSpace {
            boundary: Plane3 {
                origin: Point3::new(x, 0.0, 0.0),
                normal: Vec3::new(0.6, 0.0, 0.8),
            },
            agreement,
        })
    };
    let rod_at = |p| cylinder(p, Point3::Z, Vec3::Z, 0.5, 1.0);
    let above =
        |x: Scalar| move |p: Point3| -(p - Point3::new(x, 0.0, 0.0)).dot(Vec3::new(0.6, 0.0, 0.8));
    for agreement in [true, false] {
        let kept = compile(|g| {
            let rod = rod(g, 0.5, 2.0);
            let half = push(g, plane(1.0, agreement));
            boolean(g, half, rod, Intersection)
        });
        assert_near("kept", &kept, &[&rod_at, &above(1.0)], |s| {
            s[0] && s[1] == agreement
        });
        let taken = compile(|g| {
            let rod = rod(g, 0.5, 2.0);
            let half = push(g, plane(1.0, agreement));
            let cut = boolean(g, rod, half, Difference);
            place(g, cut, Transform3::from_scale(Vec3::new(-1.0, 1.0, 1.0)))
        });
        let mirrored = |p: Point3| Point3::new(-p.x, p.y, p.z);
        let rod_there = |p| rod_at(mirrored(p));
        let above_there = |p| above(1.0)(mirrored(p));
        assert_near("mirrored", &taken, &[&rod_there, &above_there], |s| {
            s[0] && s[1] != agreement
        });
    }
    // A slot between two planes is one region.
    let slot = compile(|g| {
        let rod = rod(g, 0.5, 2.0);
        let low = push(g, plane(0.8, true));
        let high = push(g, plane(1.4, false));
        let between = boolean(g, low, high, Intersection);
        boolean(g, rod, between, Difference)
    });
    assert_near("slot", &slot, &[&rod_at, &above(0.8), &above(1.4)], |s| {
        s[0] && !(s[1] && !s[2])
    });
}

/// Solids that are no booleans carry their own displacement, a collection the
/// worst of its members'; a tube certified one way only has none, nor has a
/// boolean with it.
#[test]
fn what_an_operand_lacks_the_boolean_lacks() {
    let (_, report) = compile(|g| rod(g, 0.4, 1.0));
    assert_eq!(report.disagreement, report.two_sided);
    assert!(report.disagreement.is_some());
    let tube = |g: &mut GeometryGraphBuilder| {
        let directrix = push(
            g,
            GeometryNode::Curve3(Curve3::Ellipse(Ellipse3 {
                frame: axiolid_core::Frame3 {
                    origin: Point3::ZERO,
                    x: Vec3::X,
                    y: Vec3::Y,
                    z: Vec3::Z,
                },
                semi_axis_x: 1.0,
                semi_axis_y: 0.6,
            })),
        );
        push(
            g,
            GeometryNode::SolidOperation(SolidOperation::SweptDisk {
                directrix,
                radius: 0.1,
                inner_radius: None,
                parameter_range: Some((0.3, 1.8)),
                fillet_radius: None,
            }),
        )
    };
    let (_, report) = compile(tube);
    assert_eq!(report.disagreement, None, "{report:?}");
    let (_, report) = compile(|g| {
        let wall = slab(g, 4.0, 0.3, 3.0);
        let tube = tube(g);
        boolean(g, wall, tube, Difference)
    });
    assert_eq!(report.disagreement, None, "{report:?}");
    let both = compile(|g| {
        let wall = slab(g, 4.0, 0.3, 3.0);
        let window = rod(g, 0.4, 1.0);
        let window = place(g, window, across(0.3, 1.5));
        let cut = boolean(g, wall, window, Difference);
        let post = rod(g, 0.2, 1.0);
        push(g, GeometryNode::Collection(vec![cut, post]))
    });
    assert!(both
        .1
        .disagreement
        .is_some_and(|d| d > BUDGET && d < 1.1 * BUDGET));
}
