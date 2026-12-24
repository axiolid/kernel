//! B-spline faces whose trim closes across a collapsed edge of their surface (#499).
//!
//! The first scene is an octant of a ball: its round face is the rational patch a revolved arc
//! gives, whose control points at the pole are one point, and its three flat faces are quarter
//! discs. The second is a sail, a polynomial patch whose meridians cross its parallels askew.
//! Each is read with the collapsed edge along `v` and along `u`, with pcurves and without.

mod common;

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use axiolid_core::{Frame3, Point2, Point3, Scalar, Vec3};
use axiolid_curve::{BSplineCurve2, BSplineCurve3, Circle3, Curve2, Curve3, KnotSpec};
use axiolid_mesh_compile_contract::MeshClosure;
use axiolid_model::{GeometryGraphBuilder, GeometryNode, NodeId};
use axiolid_surface::{BSplineSurface, Plane, Surface};
use axiolid_topology::{
    BRep, Edge, EdgeUse, Face, FaceBound, Loop, Orientation, Shell, Solid, Vertex,
};

use common::*;

/// A patch of one Bezier span each way, `net[i][j]` at the `i`th of `u` and the `j`th of `v`.
fn patch(net: Vec<Vec<Point3>>, weights: Option<Vec<Vec<Scalar>>>) -> BSplineSurface {
    let (p, q) = (net.len() - 1, net[0].len() - 1);
    BSplineSurface {
        u_degree: p as u16,
        v_degree: q as u16,
        control_points: net,
        u_knots: vec![0.0, 1.0],
        u_multiplicities: vec![p as u32 + 1; 2],
        v_knots: vec![0.0, 1.0],
        v_multiplicities: vec![q as u32 + 1; 2],
        weights,
        knot_spec: KnotSpec::Unspecified,
        u_closed: false,
        v_closed: false,
        self_intersect: None,
    }
}

fn exchanged(s: &BSplineSurface) -> BSplineSurface {
    fn turned<T: Copy>(net: &[Vec<T>]) -> Vec<Vec<T>> {
        (0..net[0].len())
            .map(|j| net.iter().map(|row| row[j]).collect())
            .collect()
    }
    patch(
        turned(&s.control_points),
        s.weights.as_ref().map(|w| turned(w)),
    )
}

/// The octant `x, y, z >= 0` of the unit sphere, `u` the longitude and `v` up to the pole.
fn octant() -> BSplineSurface {
    let w = FRAC_1_SQRT_2;
    let turn = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let rise = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let net = turn.map(|(x, y)| rise.map(|(r, z)| Point3::new(r * x, r * y, z)).to_vec());
    let weights = [1.0, w, 1.0].map(|a| [1.0, w, 1.0].map(|b| a * b).to_vec());
    patch(net.to_vec(), Some(weights.to_vec()))
}

/// The triangle's three corners in the patch's parameters, the pole last, with the edge from
/// each to the next: along the rim, up the far meridian, down the near one.
#[derive(Clone, Copy)]
struct Reading {
    /// The collapsed edge runs along `v`, at the end of `u`.
    along_v: bool,
    pcurves: bool,
    /// The face lies on the back of the surface.
    back: bool,
}

const READINGS: [Reading; 4] = [
    Reading {
        along_v: false,
        pcurves: true,
        back: false,
    },
    Reading {
        along_v: false,
        pcurves: false,
        back: false,
    },
    Reading {
        along_v: true,
        pcurves: true,
        back: false,
    },
    Reading {
        along_v: true,
        pcurves: false,
        back: false,
    },
];

/// The face over `surface`, whose three edges are given, seen from the side of `S_u x S_v` as
/// `surface` states it. Read exchanged, that is the back of the surface.
fn triangle(
    builder: &mut GeometryGraphBuilder,
    brep: &mut BRep<NodeId>,
    surface: &BSplineSurface,
    edges: [(axiolid_topology::EdgeId, Orientation); 3],
    reading: Reading,
) -> axiolid_topology::FaceId {
    let lines = [
        ((0.0, 0.0), (1.0, 0.0)),
        ((1.0, 0.0), (1.0, 1.0)),
        ((0.0, 1.0), (0.0, 0.0)),
    ];
    let read = if reading.along_v {
        exchanged(surface)
    } else {
        surface.clone()
    };
    let support = atomic(builder, Surface::BSpline(read));
    let uses = lines
        .into_iter()
        .zip(edges)
        .map(|((a, b), (edge, orientation))| {
            let place = |(u, v): (Scalar, Scalar)| {
                if reading.along_v {
                    Point2::new(v, u)
                } else {
                    Point2::new(u, v)
                }
            };
            let line = Curve2::Polyline(axiolid_curve::Polyline2 {
                points: vec![place(a), place(b)],
                closed: false,
            });
            EdgeUse {
                edge,
                orientation,
                pcurve: reading
                    .pcurves
                    .then(|| builder.push(GeometryNode::Curve2(line)).unwrap()),
            }
        })
        .collect();
    let loop_id = brep.add_loop(Loop { edges: uses });
    brep.add_face(Face {
        surface: Some(support),
        bounds: vec![FaceBound {
            loop_id,
            orientation: Orientation::Forward,
            outer: true,
        }],
        orientation: if reading.along_v != reading.back {
            Orientation::Reversed
        } else {
            Orientation::Forward
        },
    })
}

/// The octant of the unit ball.
fn ball_octant(reading: Reading) -> axiolid_contracts::GeomResult<Compiled> {
    let mut b = GeometryGraphBuilder::new();
    let mut brep: BRep<NodeId> = BRep::default();
    let corners = [Vec3::X, Vec3::Y, Vec3::Z];
    let centre = brep.add_vertex(Vertex {
        position: Point3::ZERO,
    });
    let vertices = corners.map(|position| brep.add_vertex(Vertex { position }));
    let arcs: Vec<_> = (0..3)
        .map(|k| {
            let (x, y) = (corners[k], corners[(k + 1) % 3]);
            let frame = Frame3 {
                origin: Point3::ZERO,
                x,
                y,
                z: x.cross(y),
            };
            let arc = Curve3::Circle(Circle3 { frame, radius: 1.0 });
            let curve = Some(b.push(GeometryNode::Curve3(arc)).unwrap());
            brep.add_edge(Edge {
                start: vertices[k],
                end: vertices[(k + 1) % 3],
                curve,
            })
        })
        .collect();
    let spokes = vertices.map(|end| {
        brep.add_edge(Edge {
            start: centre,
            end,
            curve: None,
        })
    });
    let forward = Orientation::Forward;
    let round = triangle(
        &mut b,
        &mut brep,
        &octant(),
        [(arcs[0], forward), (arcs[1], forward), (arcs[2], forward)],
        reading,
    );
    let mut faces = vec![round];
    for k in 0..3 {
        // The quarter disc under arc `k`, seen from outside: from the centre out along the
        // arc's end, back along the arc and in.
        let (x, y) = (corners[k], corners[(k + 1) % 3]);
        let frame = Frame3 {
            origin: Point3::ZERO,
            x: y,
            y: x,
            z: y.cross(x),
        };
        let plane = atomic(&mut b, Surface::Plane(Plane { frame }));
        let turn = |points: [(Scalar, Scalar); 3], w: Scalar| {
            Curve2::BSpline(BSplineCurve2 {
                degree: 2,
                control_points: points.map(Point2::from).to_vec(),
                knots: vec![0.0, 1.0],
                multiplicities: vec![3, 3],
                weights: Some(vec![1.0, w, 1.0]),
                knot_spec: KnotSpec::Unspecified,
                closed: false,
                self_intersect: None,
            })
        };
        let uses = [
            (
                spokes[(k + 1) % 3],
                forward,
                polyline(&[(0.0, 0.0), (1.0, 0.0)]),
            ),
            (
                arcs[k],
                Orientation::Reversed,
                turn([(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)], FRAC_1_SQRT_2),
            ),
            (
                spokes[k],
                Orientation::Reversed,
                polyline(&[(0.0, 1.0), (0.0, 0.0)]),
            ),
        ];
        let edges = uses
            .into_iter()
            .map(|(edge, orientation, pcurve)| EdgeUse {
                edge,
                orientation,
                pcurve: reading
                    .pcurves
                    .then(|| b.push(GeometryNode::Curve2(pcurve)).unwrap()),
            })
            .collect();
        let loop_id = brep.add_loop(Loop { edges });
        faces.push(brep.add_face(Face {
            surface: Some(plane),
            bounds: vec![FaceBound {
                loop_id,
                orientation: forward,
                outer: true,
            }],
            orientation: forward,
        }));
    }
    let shell = brep.add_shell(Shell {
        faces: faces.into_iter().map(|face| (face, forward)).collect(),
        closed: true,
    });
    brep.add_solid(Solid {
        outer: shell,
        voids: Vec::new(),
    });
    compile(b, brep)
}

/// The reported bound, no more than `most`, with every point of `samples` within it.
fn held(name: &str, compiled: &Compiled, samples: &[Point3], most: Scalar) -> Scalar {
    let (mesh, _, report) = compiled;
    let bound = certified_bound(name, report, "B-spline surface");
    let worst = farthest(mesh, samples);
    println!(
        "{name}: {} triangles, certified {bound:e}, measured {worst:e}",
        mesh.indices.len() / 3
    );
    assert!(bound <= most, "{name}: {bound:e}");
    assert!(
        worst <= bound * (1.0 + 1e-9),
        "{name}: {worst:e} above {bound:e}"
    );
    bound
}

fn dense(point: &dyn Fn(Scalar, Scalar) -> Point3) -> Vec<Point3> {
    let at = |k: u32| Scalar::from(k) / 60.0;
    (0..=60 * 61 + 60)
        .map(|k| point(at(k % 61), at(k / 61)))
        .collect()
}

#[test]
fn an_octant_of_a_ball_closes_at_its_patch_s_pole() {
    let volume = PI / 6.0;
    let round = dense(&|s, t| sphere_point(1.0, FRAC_PI_2 * s, FRAC_PI_2 * t));
    for reading in READINGS {
        let name = format!(
            "octant along v {} pcurves {}",
            reading.along_v, reading.pcurves
        );
        let compiled = ball_octant(reading).unwrap_or_else(|e| panic!("{name}: {e}"));
        let (mesh, closure, _) = &compiled;
        assert_eq!(*closure, MeshClosure::Solid, "{name}");
        assert_watertight(&name, mesh);
        let bound = held(&name, &compiled, &round, BUDGET);
        // Every vertex of the round face is on the sphere, so the mesh is inside.
        let off = volume - signed_volume(mesh);
        assert!(
            off > 0.0 && off <= bound * (FRAC_PI_2 + 3.0 * PI / 4.0),
            "{name}: {off:e}"
        );
        assert!(mesh.indices.len() / 3 < 40_000, "{name}");
    }
}

/// A sail over the triangle `(0, 0), (2, 0), (0.4, 1.6)`: its foot is a parabola, its two sides
/// curve in, and its meridians leave the head at speeds from 0.9 to 1.6 and cross its parallels
/// askew.
fn sail() -> BSplineSurface {
    let head = Point3::new(0.4, 1.6, 0.3);
    patch(
        vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.4, 0.8, 0.2), head],
            vec![
                Point3::new(1.0, -0.2, 0.5),
                Point3::new(0.9, 0.7, 0.9),
                head,
            ],
            vec![Point3::new(2.0, 0.0, 0.0), Point3::new(1.0, 1.1, 0.1), head],
        ],
        None,
    )
}

fn value(s: &BSplineSurface, u: Scalar, v: Scalar) -> Point3 {
    let b = |t: Scalar| [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
    let (bu, bv) = (b(u), b(v));
    (0..9)
        .map(|k| s.control_points[k / 3][k % 3] * (bu[k / 3] * bv[k % 3]))
        .sum()
}

/// The sail as an open sheet. The edges are the patch's own sides.
fn sail_sheet(
    surface: &BSplineSurface,
    reading: Reading,
) -> axiolid_contracts::GeomResult<Compiled> {
    let mut b = GeometryGraphBuilder::new();
    let mut brep: BRep<NodeId> = BRep::default();
    let net = &surface.control_points;
    let vertices =
        [net[0][0], net[2][0], net[0][2]].map(|position| brep.add_vertex(Vertex { position }));
    let sides = [
        [net[0][0], net[1][0], net[2][0]],
        [net[2][0], net[2][1], net[2][2]],
        [net[0][2], net[0][1], net[0][0]],
    ];
    let edges: Vec<_> = (0..3)
        .map(|k| {
            let curve = Curve3::BSpline(BSplineCurve3 {
                degree: 2,
                control_points: sides[k].to_vec(),
                knots: vec![0.0, 1.0],
                multiplicities: vec![3, 3],
                weights: None,
                knot_spec: KnotSpec::Unspecified,
                closed: false,
                self_intersect: None,
            });
            let curve = Some(b.push(GeometryNode::Curve3(curve)).unwrap());
            brep.add_edge(Edge {
                start: vertices[k],
                end: vertices[(k + 1) % 3],
                curve,
            })
        })
        .collect();
    let forward = Orientation::Forward;
    let uses = [0, 1, 2].map(|k| (edges[k], forward));
    let face = triangle(&mut b, &mut brep, surface, uses, reading);
    brep.add_shell(Shell {
        faces: vec![(face, forward)],
        closed: false,
    });
    compile(b, brep)
}

#[test]
fn a_sail_with_askew_meridians_is_certified_at_its_head() {
    let surface = sail();
    let samples = dense(&|u, v| value(&surface, u, v));
    let mut areas = Vec::new();
    let backs = READINGS.map(|reading| Reading {
        back: true,
        ..reading
    });
    for reading in READINGS.into_iter().chain(backs) {
        let name = format!(
            "sail along v {} pcurves {}",
            reading.along_v, reading.pcurves
        );
        let compiled = sail_sheet(&surface, reading).unwrap_or_else(|e| panic!("{name}: {e}"));
        held(&name, &compiled, &samples, 2.0 * BUDGET);
        // Seen from its own side whichever way it is read.
        let mesh = &compiled.0;
        let area: Vec3 = mesh
            .triangles()
            .map(|t| {
                let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
                0.5 * (b - a).cross(c - a)
            })
            .sum();
        areas.push(if reading.back { -area } else { area });
    }
    // The vector area is the boundary's alone: `1/2 oint r x dr` over the three parabolas.
    let net = &surface.control_points;
    let side = |a: Point3, b: Point3, c: Point3| (a.cross(b) + b.cross(c) + 0.5 * a.cross(c)) / 3.0;
    let exact = side(net[0][0], net[1][0], net[2][0])
        + side(net[2][0], net[2][1], net[2][2])
        + side(net[0][2], net[0][1], net[0][0]);
    for area in areas {
        assert!((area - exact).length() < 6.0 * BUDGET, "{area} {exact}");
    }
}

/// Where the surface ends in the same point along `u` as well, the trim leaves the pole line: the
/// face is a half of the patch no row of samples along one `v` closes.
#[test]
fn a_surface_ending_in_a_point_both_ways_is_refused() {
    let mut surface = sail();
    let head = surface.control_points[0][2];
    for j in 0..3 {
        surface.control_points[2][j] = head;
    }
    for along_v in [false, true] {
        let reading = Reading {
            along_v,
            pcurves: true,
            back: false,
        };
        let error = both_ways(&surface, reading).expect_err("refused");
        let text = error.to_string();
        assert!(
            text.contains("also ends in a point along its other"),
            "{text}"
        );
    }
}

/// The face over the whole of `surface`, bounded by its foot and its near side.
fn both_ways(
    surface: &BSplineSurface,
    reading: Reading,
) -> axiolid_contracts::GeomResult<Compiled> {
    let mut b = GeometryGraphBuilder::new();
    let mut brep: BRep<NodeId> = BRep::default();
    let net = &surface.control_points;
    let start = brep.add_vertex(Vertex {
        position: net[0][0],
    });
    let end = brep.add_vertex(Vertex {
        position: net[0][2],
    });
    let read = if reading.along_v {
        exchanged(surface)
    } else {
        surface.clone()
    };
    let support = atomic(&mut b, Surface::BSpline(read));
    let mut use_ = |from, to, points: [(Scalar, Scalar); 2]| {
        let place = |(u, v)| if reading.along_v { (v, u) } else { (u, v) };
        let edge = brep.add_edge(Edge {
            start: from,
            end: to,
            curve: None,
        });
        let pcurve = b.push(GeometryNode::Curve2(polyline(&points.map(place))));
        EdgeUse {
            edge,
            orientation: Orientation::Forward,
            pcurve: Some(pcurve.unwrap()),
        }
    };
    let edges = vec![
        use_(start, end, [(0.0, 0.0), (1.0, 0.0)]),
        use_(end, start, [(0.0, 1.0), (0.0, 0.0)]),
    ];
    let loop_id = brep.add_loop(Loop { edges });
    let face = brep.add_face(Face {
        surface: Some(support),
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
    compile(b, brep)
}
