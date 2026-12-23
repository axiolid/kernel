//! Booleans met in building models, as reported: a faceted operand with decimal
//! corners (#519), a flush opening along arcs given by three points (#520) and a
//! niche its wall's roof takes away whole (#523).

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, TAU};

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{
    BooleanOperator, Frame2, Frame3, Interval, Plane3, Point2, Point3, Scalar, Tolerance,
    Transform3, Vec2, Vec3,
};
use axiolid_curve::{Circle2, Curve2, Line2};
use axiolid_mesh::TriMesh;
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::{DeviationReport, ReferenceMeshCompiler};
use axiolid_model::{GeometryGraphBuilder, GeometryNode, Instance, NodeId, SolidOperation};
use axiolid_primitive::HalfSpace;
use axiolid_profile::{
    CircleProfile, Contour, ContourProfile, Profile, ProfileSegment, RectangleProfile,
};
use axiolid_surface::{Plane, Surface};
use axiolid_topology::{
    BRep, Edge, EdgeUse, Face, FaceBound, Loop, Orientation, Shell, Solid, Vertex,
};

fn compile(build: impl FnOnce(&mut GeometryGraphBuilder) -> NodeId) -> (TriMesh, DeviationReport) {
    let options = ExecutionOptions::new(Tolerance::new(1e-3, 1e-9).unwrap());
    let mut graph = GeometryGraphBuilder::new();
    let root = build(&mut graph);
    let graph = graph.finish(vec![root]).unwrap();
    let (outcome, report) = ReferenceMeshCompiler::new(BoolmeshBoolean::new())
        .compile_mesh_with_deviation(&graph, root, &options)
        .unwrap();
    (outcome.mesh, report)
}

fn extrusion(graph: &mut GeometryGraphBuilder, profile: Profile, depth: Scalar) -> NodeId {
    let profile = graph.push(GeometryNode::Profile(profile)).unwrap();
    graph
        .push(GeometryNode::SolidOperation(SolidOperation::Extrusion {
            profile,
            direction: Vec3::Z,
            depth,
        }))
        .unwrap()
}

fn moved(graph: &mut GeometryGraphBuilder, source: NodeId, by: Vec3) -> NodeId {
    let transform = Transform3::from_translation(by);
    graph
        .push(GeometryNode::Instance(Instance { source, transform }))
        .unwrap()
}

fn less(graph: &mut GeometryGraphBuilder, left: NodeId, right: NodeId) -> NodeId {
    graph
        .push(GeometryNode::SolidOperation(SolidOperation::Boolean {
            left,
            right,
            operator: BooleanOperator::Difference,
        }))
        .unwrap()
}

/// Six faces of straight edges, turned by `turn` about `z`, each naming the plane of
/// its first three corners where a graph to hold it is given.
fn faceted_box(
    low: [Scalar; 3],
    high: [Scalar; 3],
    turn: Scalar,
    mut named: Option<&mut GeometryGraphBuilder>,
) -> BRep<NodeId> {
    let turned = |p: Point3| Transform3::from_rotation_z(turn).transform_point3(p);
    let mut brep = BRep::default();
    let vertices: Vec<_> = (0..8)
        .map(|corner: usize| {
            let at = |axis: usize| {
                if corner >> axis & 1 == 0 {
                    low[axis]
                } else {
                    high[axis]
                }
            };
            brep.add_vertex(Vertex {
                position: turned(Point3::new(at(0), at(1), at(2))),
            })
        })
        .collect();
    let faces = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let mut edges = HashMap::new();
    let mut shell = Vec::new();
    for face in faces {
        let uses = (0..4)
            .map(|index| {
                let (from, to) = (face[index], face[(index + 1) % 4]);
                let edge = *edges
                    .entry((from.min(to), from.max(to)))
                    .or_insert_with(|| {
                        brep.add_edge(Edge {
                            start: vertices[from.min(to)],
                            end: vertices[from.max(to)],
                            curve: None,
                        })
                    });
                EdgeUse {
                    edge,
                    orientation: if from < to {
                        Orientation::Forward
                    } else {
                        Orientation::Reversed
                    },
                    pcurve: None,
                }
            })
            .collect();
        let loop_id = brep.add_loop(Loop { edges: uses });
        let surface = named.as_deref_mut().map(|graph| {
            let [a, b, c] = [0, 1, 2].map(|k| brep.vertices()[vertices[face[k]].index()].position);
            let x = (b - a).normalize();
            let z = x.cross(c - a).normalize();
            let frame = Frame3 {
                origin: a,
                x,
                y: z.cross(x),
                z,
            };
            graph
                .push(GeometryNode::Surface(Surface::Plane(Plane { frame })))
                .unwrap()
        });
        let face = brep.add_face(Face {
            surface,
            bounds: vec![FaceBound {
                loop_id,
                orientation: Orientation::Forward,
                outer: true,
            }],
            orientation: Orientation::Forward,
        });
        shell.push((face, Orientation::Forward));
    }
    let outer = brep.add_shell(Shell {
        faces: shell,
        closed: true,
    });
    brep.add_solid(Solid {
        outer,
        voids: Vec::new(),
    });
    brep
}

/// A box of plane faces is the polyhedron it says whatever its corners are: exact
/// alone, and less a round hole within the budget.
#[test]
fn a_faceted_box_with_decimal_corners_is_measured() {
    for (low, high) in [
        ([-1.0, -0.5, 0.0], [1.0, 0.5, 2.0]),
        ([-0.8, -0.1, 0.0], [1.6, 0.3, 2.0]),
        ([-0.7, -0.3, 0.1], [1.1, 0.7, 2.3]),
    ] {
        let (_, alone) = compile(|g| {
            g.push(GeometryNode::BRep(faceted_box(low, high, 0.0, None)))
                .unwrap()
        });
        assert_eq!(alone.bound, Some(0.0), "{low:?}: {alone:?}");
        let (_, cut) = compile(|g| {
            let left = g
                .push(GeometryNode::BRep(faceted_box(low, high, 0.0, None)))
                .unwrap();
            let hole = Profile::Circle(CircleProfile {
                radius: 0.05,
                thickness: None,
            });
            let hole = extrusion(g, hole, 3.0);
            less(g, left, hole)
        });
        assert!(cut.meets_requested(), "{low:?}: {cut:?}");
        assert!(cut.two_sided.is_some(), "{low:?}: {cut:?}");
    }
}

/// A box turned off the axes whose faces name their planes: a corner is off its
/// plane by rounding, which is a slab's width like a warped face's and no reason to
/// call the operand curved.
#[test]
fn a_box_a_rounding_off_its_named_planes_is_measured() {
    let mut off = 0;
    for turn in [0.3, 0.7, 1.1] {
        let make = |g: &mut GeometryGraphBuilder| {
            let brep = faceted_box([-0.8, -0.1, 0.0], [1.6, 0.3, 2.0], turn, Some(g));
            g.push(GeometryNode::BRep(brep)).unwrap()
        };
        let (_, alone) = compile(make);
        off += usize::from(alone.bound.is_some_and(|b| b > 0.0));
        let (_, cut) = compile(|g| {
            let left = make(g);
            let hole = Profile::Circle(CircleProfile {
                radius: 0.05,
                thickness: None,
            });
            let hole = extrusion(g, hole, 3.0);
            less(g, left, hole)
        });
        assert!(cut.meets_requested(), "{turn}: {cut:?}");
    }
    assert!(off > 0, "every corner on its plane to the bit");
}

fn at(radius: Scalar, angle: Scalar) -> Point2 {
    Point2::new(radius * angle.cos(), radius * angle.sin())
}

fn line(origin: Point2, to: Point2) -> ProfileSegment {
    ProfileSegment {
        curve: Curve2::Line(Line2 {
            origin,
            direction: to - origin,
        }),
        domain: Interval::UNIT,
        same_sense: true,
    }
}

/// The arc through three points about the centre computed from them.
fn arc(start: Point2, middle: Point2, end: Point2) -> ProfileSegment {
    let (chord, u) = (end - start, middle - start);
    let turn = u.perp_dot(chord);
    let centre = start
        + Vec2::new(
            chord.y * u.length_squared() - u.y * chord.length_squared(),
            u.x * chord.length_squared() - chord.x * u.length_squared(),
        ) / (2.0 * turn);
    let angle = |point: Point2| (point - centre).to_angle().rem_euclid(TAU);
    let (from, to) = (angle(start), angle(end));
    ProfileSegment {
        curve: Curve2::Circle(Circle2 {
            frame: Frame2 {
                origin: centre,
                x: Vec2::X,
                y: Vec2::Y,
            },
            radius: start.distance(centre),
        }),
        domain: Interval::new(from.min(to), from.max(to)),
        same_sense: turn > 0.0,
    }
}

fn sector(
    graph: &mut GeometryGraphBuilder,
    (outer, inner): (Scalar, Scalar),
    (from, to): (Scalar, Scalar),
    depth: Scalar,
) -> NodeId {
    let middle = 0.5 * (from + to);
    let contour = Contour::new(vec![
        arc(at(outer, from), at(outer, middle), at(outer, to)),
        line(at(outer, to), at(inner, to)),
        arc(at(inner, to), at(inner, middle), at(inner, from)),
        line(at(inner, from), at(outer, from)),
    ]);
    let profile = Profile::Contour(ContourProfile {
        outer: contour,
        holes: Vec::new(),
    });
    extrusion(graph, profile, depth)
}

/// An opening between a ring wall's own radii, every arc about a centre computed
/// from three points of it: nothing is left in the opening, at any size of wall and
/// place of opening.
#[test]
fn a_flush_opening_along_three_point_arcs_is_clear() {
    for (outer, inner) in [(5.0, 4.8), (7.3, 7.05), (31.7, 31.3)] {
        for middle in [45.0_f64, 23.0] {
            let half = 1.5 / outer;
            let (from, to) = (middle.to_radians() - half, middle.to_radians() + half);
            let (mesh, report) = compile(|g| {
                let wall = sector(g, (outer, inner), (0.0, FRAC_PI_2), 3.0);
                let opening = sector(g, (outer, inner), (from, to), 1.0);
                let opening = moved(g, opening, Vec3::Z);
                less(g, wall, opening)
            });
            let name = format!("{outer} at {middle}");
            assert!(report.bound.is_some_and(|b| b < 2e-3), "{name}: {report:?}");
            let mut within = 0.0;
            for t in mesh.indices.as_chunks::<3>().0 {
                let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
                let p = (a + b + c) / 3.0;
                let angle = p.y.atan2(p.x);
                let across = (b - a).cross(c - a);
                if angle > from + 0.002
                    && angle < to - 0.002
                    && p.z > 1.001
                    && p.z < 1.999
                    && across.z.abs() < 0.5 * across.length()
                {
                    within += 0.5 * across.length();
                }
            }
            assert_eq!(within, 0.0, "{name}: a skin across the opening");
        }
    }
}

/// A niche and a roof through its lower inner edge: the roof takes the niche away
/// whole, and what is left is measured to rounding whichever is cut first. With the
/// niche first the slope's loop runs out along the niche's vanished edge and back.
#[test]
fn a_roof_that_takes_a_niche_away_is_measured_in_either_order() {
    for thickness in [0.4, 0.8] {
        for niche_first in [false, true] {
            let (mesh, report) = compile(|g| {
                let mut block = |low: Vec3, size: Vec3| {
                    let profile = Profile::Rectangle(RectangleProfile {
                        x: size.x,
                        y: size.y,
                        thickness: None,
                        outer_radius: None,
                        inner_radius: None,
                    });
                    let source = extrusion(g, profile, size.z);
                    moved(g, source, low + Vec3::new(0.5 * size.x, 0.5 * size.y, 0.0))
                };
                let wall = block(Vec3::ZERO, Vec3::new(4.0, thickness, 3.0));
                let niche = block(
                    Vec3::new(2.0, 0.0, 1.0),
                    Vec3::new(2.0, 0.5 * thickness, 1.5),
                );
                let above = g
                    .push(GeometryNode::HalfSpace(HalfSpace {
                        boundary: Plane3 {
                            origin: Point3::new(2.0, 0.0, 1.0),
                            normal: Vec3::new(0.5, 0.0, 1.0),
                        },
                        agreement: true,
                    }))
                    .unwrap();
                let tools = if niche_first {
                    [niche, above]
                } else {
                    [above, niche]
                };
                tools
                    .into_iter()
                    .fold(wall, |left, tool| less(g, left, tool))
            });
            let name = format!("{thickness}, niche first {niche_first}");
            let volume: Scalar = mesh
                .indices
                .as_chunks::<3>()
                .0
                .iter()
                .map(|t| {
                    let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
                    a.dot(b.cross(c)) / 6.0
                })
                .sum();
            assert!((volume - 4.0 * thickness).abs() < 1e-9, "{name}: {volume}");
            assert!(report.bound.is_some_and(|b| b < 1e-9), "{name}: {report:?}");
        }
    }
}
