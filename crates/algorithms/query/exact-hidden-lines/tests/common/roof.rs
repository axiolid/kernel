//! Boxes under B-spline roofs, exact and as distances.

#![allow(dead_code, clippy::needless_range_loop)]

use super::Solid;
use axiolid_brep::ExactBRep;
use axiolid_core::{Frame3, Interval, Point3, Vec2, Vec3};
use axiolid_curve::{Curve2, Line2};

/// A box of side 3 about the origin in plan, on `z = 0`, up to a Bezier roof with these control heights, evenly spaced.
pub fn roofed(heights: &[&[f64]]) -> Solid {
    let (width, h) = (3.0, heights.iter().map(|r| r.to_vec()).collect::<Vec<_>>());
    let half = Vec3::new(0.5 * width, 0.5 * width, 0.0);
    let brep = spline_box(-half, width, &h);
    // The slope is a mean of the control heights' steps.
    let steep = |a: f64, b: f64, n: usize| (a - b).abs() * n as f64 / width;
    let (p, q) = (h.len() - 1, h[0].len() - 1);
    let mut slope: f64 = 0.0;
    for i in 0..=p {
        for j in 0..=q {
            let along_x = if i < p {
                steep(h[i + 1][j], h[i][j], p)
            } else {
                0.0
            };
            let along_y = if j < q {
                steep(h[i][j + 1], h[i][j], q)
            } else {
                0.0
            };
            slope = slope.max(along_x.hypot(along_y)).max(along_x).max(along_y);
        }
    }
    let least = 1.0 / (2.0 * slope * slope + 1.0).sqrt();
    // Down to one, without a list for each point asked about.
    let mean = |mut line: [f64; 8], n: usize, t: f64| {
        for last in (0..n).rev() {
            for k in 0..last {
                line[k] += (line[k + 1] - line[k]) * t;
            }
        }
        line[0]
    };
    Solid {
        brep,
        field: Box::new(move |p| {
            let at = |x: f64| ((x + 0.5 * width) / width).clamp(0.0, 1.0);
            let side = (p.x.abs()).max(p.y.abs()) - 0.5 * width;
            if side > 0.1 {
                return side;
            }
            let mut rows = [0.0; 8];
            for (mean_of, row) in rows.iter_mut().zip(&h) {
                let mut line = [0.0; 8];
                line[..row.len()].copy_from_slice(row);
                *mean_of = mean(line, row.len(), at(p.y));
            }
            let roof = mean(rows, h.len(), at(p.x));
            side.max(-p.z).max((p.z - roof) * least)
        }),
    }
}

/// A box over `offset + [0, width]^2` up to a Bezier roof of any degrees:
/// `h[i][j]` is the control height over `x = i width / p`, `y = j width / q`,
/// `(p, q)` one less than the grid's sides.
fn spline_box(offset: Vec3, width: f64, h: &[Vec<f64>]) -> ExactBRep {
    use axiolid_brep::ExactBRepBuilder;
    use axiolid_curve::{BSplineCurve2, BSplineCurve3, BSplineSurface, Curve3, KnotSpec, Line3};
    use axiolid_surface::{Plane, Surface};
    use axiolid_topology::{
        Edge, EdgeUse, Face, FaceBound, Loop, Orientation, Shell, Solid as Whole, Vertex,
    };
    let (p, q) = (h.len() - 1, h[0].len() - 1);
    let xy = |i: usize, j: usize| {
        Point3::new(
            i as f64 * width / p as f64,
            j as f64 * width / q as f64,
            0.0,
        )
    };
    let roof_point = |i: usize, j: usize| xy(i, j) + Vec3::new(0.0, 0.0, h[i][j]) + offset;
    let roof = BSplineSurface {
        u_degree: p as u16,
        v_degree: q as u16,
        control_points: (0..=p)
            .map(|i| (0..=q).map(|j| roof_point(i, j)).collect())
            .collect(),
        u_knots: vec![0.0, 1.0],
        u_multiplicities: vec![p as u32 + 1, p as u32 + 1],
        v_knots: vec![0.0, 1.0],
        v_multiplicities: vec![q as u32 + 1, q as u32 + 1],
        weights: None,
        u_closed: false,
        v_closed: false,
        knot_spec: KnotSpec::PiecewiseBezier,
        self_intersect: None,
    };
    let curve3 = |pts: Vec<Point3>| {
        let n = pts.len();
        Curve3::BSpline(BSplineCurve3 {
            degree: (n - 1) as u16,
            control_points: pts,
            knots: vec![0.0, 1.0],
            multiplicities: vec![n as u32, n as u32],
            weights: None,
            closed: false,
            self_intersect: None,
            knot_spec: KnotSpec::PiecewiseBezier,
        })
    };
    let curve2 = |pts: Vec<Vec2>| {
        let n = pts.len();
        Curve2::BSpline(BSplineCurve2 {
            degree: (n - 1) as u16,
            control_points: pts,
            knots: vec![0.0, 1.0],
            multiplicities: vec![n as u32, n as u32],
            weights: None,
            closed: false,
            self_intersect: None,
            knot_spec: KnotSpec::PiecewiseBezier,
        })
    };
    let mut b = ExactBRepBuilder::default();
    // Vertices: bottom corners 0..4, top corners 4..8, anticlockwise from
    // (0, 0).
    let corners = [(0usize, 0usize), (p, 0), (p, q), (0, q)];
    let mut v = Vec::new();
    for (i, j) in corners {
        v.push(b.topology_mut().add_vertex(Vertex {
            position: xy(i, j) + offset,
        }));
    }
    for (i, j) in corners {
        v.push(b.topology_mut().add_vertex(Vertex {
            position: roof_point(i, j),
        }));
    }
    let line = |b: &mut ExactBRepBuilder, from: Point3, to: Point3| {
        b.add_curve3(Curve3::Line(Line3 {
            origin: from,
            direction: to - from,
        }))
    };
    let pos = |k: usize| {
        let (i, j) = corners[k % 4];
        if k < 4 {
            xy(i, j) + offset
        } else {
            roof_point(i, j)
        }
    };
    let edge = |b: &mut ExactBRepBuilder, s: usize, e: usize, curve| {
        let id = b.topology_mut().add_edge(Edge {
            start: v[s],
            end: v[e],
            curve: Some(curve),
        });
        b.set_edge_interval(id, Interval::new(0.0, 1.0));
        id
    };
    // Bottom edges 0->1->2->3->0, verticals k -> k+4, roof edges along the
    // patch boundary: v = 0 (y = 0), u = 1 (x = 2), v = 1 (y = 2), u = 0.
    let mut bottom = Vec::new();
    for k in 0..4 {
        let c = line(&mut b, pos(k), pos((k + 1) % 4));
        bottom.push(edge(&mut b, k, (k + 1) % 4, c));
    }
    let mut vertical = Vec::new();
    for k in 0..4 {
        let c = line(&mut b, pos(k), pos(k + 4));
        vertical.push(edge(&mut b, k, k + 4, c));
    }
    let rows = [
        (0..=p).map(|i| roof_point(i, 0)).collect::<Vec<_>>(),
        (0..=q).map(|j| roof_point(p, j)).collect(),
        (0..=p).map(|i| roof_point(p - i, q)).collect(),
        (0..=q).map(|j| roof_point(0, q - j)).collect(),
    ];
    let mut top = Vec::new();
    for k in 0..4 {
        let c = b.add_curve3(curve3(rows[k].clone()));
        top.push(edge(&mut b, 4 + k, 4 + (k + 1) % 4, c));
    }
    let add_loop =
        |b: &mut ExactBRepBuilder,
         uses: Vec<(axiolid_topology::EdgeId, Orientation, Curve2, Interval)>| {
            let mut edges = Vec::new();
            let mut spans = Vec::new();
            for (edge, orientation, pcurve, span) in uses {
                let pc = b.add_curve2(pcurve);
                edges.push(EdgeUse {
                    edge,
                    orientation,
                    pcurve: Some(pc),
                });
                spans.push(span);
            }
            let id = b.topology_mut().add_loop(Loop { edges });
            for (k, span) in spans.into_iter().enumerate() {
                b.set_pcurve_interval(id, k, span);
            }
            id
        };
    let fwd = Interval::new(0.0, 1.0);
    let rev = Interval::new(1.0, 0.0);
    let seg = |a: Vec2, bb: Vec2| {
        Curve2::Line(Line2 {
            origin: a,
            direction: bb - a,
        })
    };
    let mut faces = Vec::new();
    let mut face = |b: &mut ExactBRepBuilder, surface: Surface, ring, orientation| {
        let s = b.add_surface(surface);
        let f = b.topology_mut().add_face(Face {
            surface: Some(s),
            bounds: vec![FaceBound {
                loop_id: ring,
                orientation: Orientation::Forward,
                outer: true,
            }],
            orientation,
        });
        faces.push((f, Orientation::Forward));
    };
    // Bottom: plane z = 0 in world (x, y); loop anticlockwise, facing down.
    let world = Frame3 {
        origin: Point3::ZERO + offset,
        x: Vec3::X,
        y: Vec3::Y,
        z: Vec3::Z,
    };
    let c2 = |k: usize| {
        let (i, j) = corners[k];
        let c = xy(i, j);
        Vec2::new(c.x, c.y)
    };
    let ring = add_loop(
        &mut b,
        (0..4)
            .map(|k| {
                (
                    bottom[k],
                    Orientation::Forward,
                    seg(c2(k), c2((k + 1) % 4)),
                    fwd,
                )
            })
            .collect(),
    );
    face(
        &mut b,
        Surface::Plane(Plane { frame: world }),
        ring,
        Orientation::Reversed,
    );
    // Roof: the patch, (u, v) in [0, 1]^2, anticlockwise, facing up.
    let uv = [
        Vec2::new(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        Vec2::new(1.0, 1.0),
        Vec2::new(0.0, 1.0),
    ];
    let ring = add_loop(
        &mut b,
        (0..4)
            .map(|k| {
                (
                    top[k],
                    Orientation::Forward,
                    seg(uv[k], uv[(k + 1) % 4]),
                    fwd,
                )
            })
            .collect(),
    );
    face(&mut b, Surface::BSpline(roof), ring, Orientation::Forward);
    // Walls: wall k runs from corner k to corner k + 1, outward. Its plane
    // frame: x along the bottom edge, y up, z = x cross y outward.
    for k in 0..4 {
        let (a, bb) = (pos(k), pos((k + 1) % 4));
        let x = (bb - a).normalize();
        let frame = Frame3 {
            origin: a,
            x,
            y: Vec3::Z,
            z: x.cross(Vec3::Z),
        };
        let local = |p: Point3| Vec2::new((p - a).dot(x), p.z - a.z);
        let length = (bb - a).length();
        let top_pts: Vec<Vec2> = rows[k].iter().map(|p| local(*p)).collect();
        let ring = add_loop(
            &mut b,
            vec![
                (
                    bottom[k],
                    Orientation::Forward,
                    seg(Vec2::ZERO, Vec2::new(length, 0.0)),
                    fwd,
                ),
                (
                    vertical[(k + 1) % 4],
                    Orientation::Forward,
                    seg(Vec2::new(length, 0.0), local(pos(4 + (k + 1) % 4))),
                    fwd,
                ),
                (top[k], Orientation::Reversed, curve2(top_pts), rev),
                (
                    vertical[k],
                    Orientation::Reversed,
                    seg(Vec2::ZERO, local(pos(4 + k))),
                    rev,
                ),
            ],
        );
        face(
            &mut b,
            Surface::Plane(Plane { frame }),
            ring,
            Orientation::Forward,
        );
    }
    let shell = b.topology_mut().add_shell(Shell {
        faces: faces.clone(),
        closed: true,
    });
    b.topology_mut().add_solid(Whole {
        outer: shell,
        voids: Vec::new(),
    });
    b.finish().expect("a spline-roofed box")
}
