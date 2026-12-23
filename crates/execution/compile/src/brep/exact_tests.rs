//! `tessellate_exact` against the exact B-rep it reads (#391).
//!
//! Each case compares the mesh with its source: the volume from the mesh
//! and from the exact integral, the boundary Hausdorff distance against the
//! certified bound, a dense sample of the surface against the mesh, and the
//! closure.

use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_6, PI};

use axiolid_brep::ExactBRep;
use axiolid_brep::ExactBRepBuilder;
use axiolid_brep_boolean::ToleranceDecisionKind;
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_construct::revolve_exact::revolve_profile_exact;
use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{
    BooleanOperator, Frame3, Interval, Point2, Point3, Tolerance, Transform3, Vec2, Vec3,
};
use axiolid_curve::{Circle3, Curve2, Curve3, KnotSpec, Line2, Line3, Polyline2, Sinusoid2};
use axiolid_measure::{
    exact_properties, one_sided_boundary_hausdorff_with_budget, volume_properties,
};
use axiolid_mesh::TriMesh;
use axiolid_mesh_compile_contract::MeshClosure;
use axiolid_model::{GeometryGraphBuilder, GeometryNode, Instance, SolidOperation};
use axiolid_profile::{CircleProfile, Profile, RectangleProfile};
use axiolid_surface::{BSplineSurface, Cylinder, Surface};
use axiolid_topology::{Edge, EdgeUse, Face, FaceBound, Loop, Orientation, Vertex};

use super::view::{exchanged_in_exact, from_exact};
use super::{tessellate_exact, Deviation};
use crate::exact::polyhedral::from_triangles;
use crate::ReferenceExactCompiler;

const TOLERANCE: Tolerance = Tolerance::METRE;

/// The refinement budget of each one-sided Hausdorff measurement.
const SPLITS: usize = 4_000;

fn rectangle(x: f64, y: f64) -> Profile {
    Profile::Rectangle(RectangleProfile {
        x,
        y,
        thickness: None,
        outer_radius: None,
        inner_radius: None,
    })
}

fn circle(radius: f64) -> Profile {
    Profile::Circle(CircleProfile {
        radius,
        thickness: None,
    })
}

/// The mesh of `exact` at `chord`, which must be a closed solid.
fn mesh_of(exact: &ExactBRep, chord: f64) -> (TriMesh, Deviation) {
    let (mesh, closure, deviation) =
        tessellate_exact(exact, TOLERANCE, chord, 0.0).expect("a tessellable exact B-rep");
    assert_eq!(closure, MeshClosure::Solid);
    (mesh, deviation)
}

fn mesh_volume(mesh: &TriMesh) -> f64 {
    volume_properties(mesh, TOLERANCE)
        .expect("a closed two-manifold")
        .signed_volume
}

fn exact_volume(exact: &ExactBRep) -> f64 {
    exact_properties(exact, TOLERANCE)
        .expect("measurable")
        .signed_volume
}

/// Both one-sided boundary distances' lower bounds, between the exact
/// B-rep and the polyhedron of its mesh, are within the certified bound.
fn assert_within_bound(exact: &ExactBRep, mesh: &TriMesh, deviation: &Deviation) {
    let bound = deviation.bound().expect("a certified bound");
    let polyhedron = from_triangles(mesh).expect("a closed mesh");
    // To the bound itself and within a fixed budget: a lower bound is a
    // witness however coarse the interval above it is.
    let measure = |from, to| {
        one_sided_boundary_hausdorff_with_budget(from, to, bound, TOLERANCE, SPLITS)
            .expect("measurable")
    };
    let sides = [
        ("forward", measure(exact, &polyhedron)),
        ("backward", measure(&polyhedron, exact)),
    ];
    for (name, side) in sides {
        assert!(
            side.lower <= bound,
            "{name}: lower bound {} above the certified {bound}",
            side.lower
        );
    }
}

#[test]
fn a_rectangle_prism_is_its_own_polyhedron() {
    let exact = extrude_profile_exact(&rectangle(2.0, 3.0), Vec3::Z, 4.0, TOLERANCE).unwrap();
    let (mesh, deviation) = mesh_of(&exact, 1e-2);
    assert_eq!(deviation.bound(), Some(0.0));
    assert!((mesh_volume(&mesh) - 24.0).abs() <= 1e-12);
    assert!((exact_volume(&exact) - 24.0).abs() <= 1e-12);
    assert_within_bound(&exact, &mesh, &deviation);
}

#[test]
fn a_cylinder_is_within_its_certified_bound() {
    let radius = 1.5;
    let exact = extrude_profile_exact(&circle(radius), Vec3::Z, 2.0, TOLERANCE).unwrap();
    let (mesh, deviation) = mesh_of(&exact, 1e-2);
    let bound = deviation.bound().expect("a certified bound");
    assert!(bound > 0.0 && bound <= 1e-2, "{bound}");
    // A chord-flattened wall removes at most bound x the wall's area, and
    // the caps are planar.
    let volume = exact_volume(&exact);
    assert!((volume - PI * radius * radius * 2.0).abs() <= 1e-9);
    let wall = 2.0 * PI * radius * 2.0;
    assert!((mesh_volume(&mesh) - volume).abs() <= bound * wall);
    assert_within_bound(&exact, &mesh, &deviation);
}

#[test]
fn a_quarter_torus_is_within_its_certified_bound() {
    let (major, minor) = (2.0, 0.25);
    let profile = circle(minor);
    // The profile circle is centred on the origin: move the axis to the
    // major radius.
    let exact = revolve_profile_exact(
        &profile,
        Point3::new(-major, 0.0, 0.0),
        Vec3::Y,
        FRAC_PI_2,
        TOLERANCE,
    )
    .unwrap();
    let (mesh, deviation) = mesh_of(&exact, 1e-2);
    let bound = deviation.bound().expect("a certified bound");
    assert!(bound <= 2e-2, "{bound}");
    let volume = exact_volume(&exact);
    let expected = 0.25 * 2.0 * PI * PI * major * minor * minor;
    assert!((volume - expected).abs() <= 1e-9 * expected, "{volume}");
    let area = exact_properties(&exact, TOLERANCE).unwrap().area;
    assert!((mesh_volume(&mesh) - volume).abs() <= bound * area);
    assert_within_bound(&exact, &mesh, &deviation);
}

/// A box and a dowel through its top face, in a graph compiled exactly.
fn box_and_dowel() -> ExactBRep {
    let mut builder = GeometryGraphBuilder::new();
    let mut push = |node| builder.push(node).expect("a valid node");
    let slab = push(GeometryNode::Profile(rectangle(4.0, 4.0)));
    let slab = push(GeometryNode::SolidOperation(SolidOperation::Extrusion {
        profile: slab,
        direction: Vec3::Z,
        depth: 1.0,
    }));
    let pin = push(GeometryNode::Profile(circle(0.5)));
    let pin = push(GeometryNode::SolidOperation(SolidOperation::Extrusion {
        profile: pin,
        direction: Vec3::Z,
        depth: 2.0,
    }));
    // Standing on the slab's top face, off-centre: one shell through the
    // contact.
    let pin = push(GeometryNode::Instance(Instance {
        source: pin,
        transform: Transform3::from_translation(Vec3::new(0.5, 0.25, 1.0)),
    }));
    let root = push(GeometryNode::SolidOperation(SolidOperation::Boolean {
        left: slab,
        right: pin,
        operator: BooleanOperator::Union,
    }));
    let graph = builder.finish(vec![root]).expect("a valid graph");
    let options = ExecutionOptions::new(TOLERANCE);
    let mut solids = ReferenceExactCompiler::new()
        .compile_exact_batch_with_reports(&graph, &[root], &options)
        .expect("exact union");
    let (union, report) = solids.remove(0);
    assert!(!report.contains(ToleranceDecisionKind::CoincidentSupports));
    union
}

#[test]
fn an_exact_union_of_a_box_and_a_dowel_is_one_solid_within_its_bound() {
    let exact = box_and_dowel();
    let (mesh, deviation) = mesh_of(&exact, 1e-2);
    let bound = deviation.bound().expect("a certified bound");
    let volume = exact_volume(&exact);
    let expected = 16.0 + PI * 0.25 * 2.0;
    assert!((volume - expected).abs() <= 1e-9, "{volume}");
    let area = exact_properties(&exact, TOLERANCE).unwrap().area;
    assert!((mesh_volume(&mesh) - volume).abs() <= bound * area);
    assert_within_bound(&exact, &mesh, &deviation);
}

/// The cylinder `x^2 + y^2 = 1` between `u = 0` and `u = pi / 2` and
/// `z = 0` to `1`, as one face of four edges walked anticlockwise in
/// `(u, v)`. The two edges the face walks against their own direction run
/// their pcurves over a reversed span. The bottom pcurve is a line, or a
/// polyline through its middle (a family with no chord bound) when
/// `kinked`.
fn cylinder_patch(kinked: bool) -> ExactBRep {
    cylinder_patch_with_gap(kinked, 0.0)
}

/// [`cylinder_patch`] whose right edge's pcurve starts `gap` radians past
/// the bottom edge's end, as an exact boolean's reading can leave two
/// pcurves at their shared vertex.
fn cylinder_patch_with_gap(kinked: bool, gap: f64) -> ExactBRep {
    let mut b = ExactBRepBuilder::default();
    let world = Frame3 {
        origin: Point3::ZERO,
        x: Vec3::X,
        y: Vec3::Y,
        z: Vec3::Z,
    };
    let at = |x, y, z| Vertex {
        position: Point3::new(x, y, z),
    };
    let topology = b.topology_mut();
    let v = [
        topology.add_vertex(at(1.0, 0.0, 0.0)),
        topology.add_vertex(at(0.0, 1.0, 0.0)),
        topology.add_vertex(at(0.0, 1.0, 1.0)),
        topology.add_vertex(at(1.0, 0.0, 1.0)),
    ];
    let arc = |height| {
        Curve3::Circle(Circle3 {
            frame: Frame3 {
                origin: Point3::new(0.0, 0.0, height),
                ..world
            },
            radius: 1.0,
        })
    };
    let rule = |x, y| {
        Curve3::Line(Line3 {
            origin: Point3::new(x, y, 0.0),
            direction: Vec3::Z,
        })
    };
    let curves = [arc(0.0), rule(0.0, 1.0), arc(1.0), rule(1.0, 0.0)];
    // Bottom, right, top (from `v3` to `v2`), left (from `v0` to `v3`).
    let ends = [(v[0], v[1]), (v[1], v[2]), (v[3], v[2]), (v[0], v[3])];
    let spans = [
        Interval::new(0.0, FRAC_PI_2),
        Interval::new(0.0, 1.0),
        Interval::new(0.0, FRAC_PI_2),
        Interval::new(0.0, 1.0),
    ];
    let mut edges = Vec::new();
    for ((curve, (start, end)), span) in curves.into_iter().zip(ends).zip(spans) {
        let curve = b.add_curve3(curve);
        let edge = b.topology_mut().add_edge(Edge {
            start,
            end,
            curve: Some(curve),
        });
        b.set_edge_interval(edge, span);
        edges.push(edge);
    }
    let line = |x, y, dx, dy| {
        Curve2::Line(Line2 {
            origin: Vec2::new(x, y),
            direction: Vec2::new(dx, dy),
        })
    };
    let (bottom, bottom_span) = if kinked {
        (
            Curve2::Polyline(Polyline2 {
                points: vec![
                    Point2::new(0.0, 0.0),
                    Point2::new(FRAC_PI_6, 0.0),
                    Point2::new(FRAC_PI_3, 0.0),
                    Point2::new(FRAC_PI_2, 0.0),
                ],
                closed: false,
            }),
            Interval::new(0.0, 3.0),
        )
    } else {
        (line(0.0, 0.0, 1.0, 0.0), Interval::new(0.0, FRAC_PI_2))
    };
    // (pcurve, span in loop order, orientation of the use)
    let uses = [
        (bottom, bottom_span, Orientation::Forward),
        (
            line(FRAC_PI_2 + gap, 0.0, 0.0, 1.0),
            Interval::new(0.0, 1.0),
            Orientation::Forward,
        ),
        (
            line(0.0, 1.0, 1.0, 0.0),
            Interval::new(FRAC_PI_2, 0.0),
            Orientation::Reversed,
        ),
        (
            line(0.0, 0.0, 0.0, 1.0),
            Interval::new(1.0, 0.0),
            Orientation::Reversed,
        ),
    ];
    let mut loop_uses = Vec::new();
    let mut intervals = Vec::new();
    for (position, ((pcurve, span, orientation), edge)) in uses.into_iter().zip(&edges).enumerate()
    {
        let pcurve = b.add_curve2(pcurve);
        loop_uses.push(EdgeUse {
            edge: *edge,
            orientation,
            pcurve: Some(pcurve),
        });
        intervals.push((position, span));
    }
    let wire = b.topology_mut().add_loop(Loop { edges: loop_uses });
    for (position, span) in intervals {
        b.set_pcurve_interval(wire, position, span);
    }
    let surface = b.add_surface(Surface::Cylinder(Cylinder {
        frame: world,
        radius: 1.0,
    }));
    b.topology_mut().add_face(Face {
        surface: Some(surface),
        bounds: vec![FaceBound {
            loop_id: wire,
            orientation: Orientation::Forward,
            outer: true,
        }],
        orientation: Orientation::Forward,
    });
    b.finish().expect("a valid patch")
}

#[test]
fn a_patch_whose_uses_run_against_their_edges_is_meshed_within_its_bound() {
    let patch = cylinder_patch(false);
    let (mesh, closure, deviation) = tessellate_exact(&patch, TOLERANCE, 1e-2, 0.0).unwrap();
    assert_eq!(closure, MeshClosure::Surface);
    let bound = deviation.bound().expect("a certified bound");
    // The spans of the two walked-against uses run backward.
    let exchanged = exchanged_in_exact(&patch);
    let view = from_exact(&patch, &exchanged).unwrap();
    let spans: Vec<Interval> = view.loops()[0]
        .edges
        .iter()
        .map(|use_| use_.pcurve.unwrap().span)
        .collect();
    assert_eq!(spans[2], Interval::new(FRAC_PI_2, 0.0));
    assert_eq!(spans[3], Interval::new(1.0, 0.0));
    // Every sampled point of the exact surface is within the bound of the
    // mesh.
    let mut worst = 0.0_f64;
    for i in 0..=60 {
        for j in 0..=10 {
            let u = FRAC_PI_2 * f64::from(i) / 60.0;
            let point = Point3::new(u.cos(), u.sin(), f64::from(j) / 10.0);
            let probe = TriMesh::new(vec![point], vec![0, 0, 0]);
            let gap = axiolid_inspect::surface_gap(&probe, &mesh, 1.0).expect("near the mesh");
            worst = worst.max(gap);
        }
    }
    assert!(worst <= bound, "{worst} above the certified {bound}");
    // The mesh covers the patch: its area is the quarter wall's.
    let area: f64 = mesh
        .indices
        .as_chunks::<3>()
        .0
        .iter()
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize]);
            0.5 * (b - a).cross(c - a).length()
        })
        .sum();
    assert!((area - FRAC_PI_2).abs() <= bound * 4.0, "{area}");
}

/// The octant `x, y, z >= 0` of the unit sphere as one rational patch that ends in a point at the
/// pole, along `v` or, read exchanged, along `u`, under one loop: along the equator, up to the
/// pole, down again (#499).
fn octant(along_v: bool, orientation: Orientation, graphs: bool) -> ExactBRep {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let turn = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let mut net = vec![vec![Point3::ZERO; 3]; 3];
    let mut weights = vec![vec![1.0; 3]; 3];
    for (i, (x, y)) in turn.into_iter().enumerate() {
        for (j, (r, z)) in turn.into_iter().enumerate() {
            let (a, b) = if along_v { (j, i) } else { (i, j) };
            net[a][b] = Point3::new(r * x, r * y, z);
            weights[a][b] = [1.0, w, 1.0][i] * [1.0, w, 1.0][j];
        }
    }
    let mut b = ExactBRepBuilder::default();
    let corners = [Vec3::X, Vec3::Y, Vec3::Z];
    let vertices = corners.map(|position| b.topology_mut().add_vertex(Vertex { position }));
    let ends = [
        [(0.0, 0.0), (1.0, 0.0)],
        [(1.0, 0.0), (1.0, 1.0)],
        [(0.0, 1.0), (0.0, 0.0)],
    ];
    let mut uses = Vec::new();
    for (k, ends) in ends.into_iter().enumerate() {
        let (x, y) = (corners[k], corners[(k + 1) % 3]);
        let curve = b.add_curve3(Curve3::Circle(Circle3 {
            frame: Frame3 {
                origin: Point3::ZERO,
                x,
                y,
                z: x.cross(y),
            },
            radius: 1.0,
        }));
        let edge = b.topology_mut().add_edge(Edge {
            start: vertices[k],
            end: vertices[(k + 1) % 3],
            curve: Some(curve),
        });
        b.set_edge_interval(edge, Interval::new(0.0, FRAC_PI_2));
        let [from, to] = ends.map(|(u, v)| {
            if along_v {
                Point2::new(v, u)
            } else {
                Point2::new(u, v)
            }
        });
        // As a line, or where it runs along the first parameter as a flat wave over it.
        let pcurve = b.add_curve2(if graphs && k > 0 {
            Curve2::Sinusoid(Sinusoid2 {
                mean: from.y,
                cosine: 0.0,
                sine: 0.0,
            })
        } else {
            Curve2::Line(Line2 {
                origin: from,
                direction: to - from,
            })
        });
        uses.push(EdgeUse {
            edge,
            orientation: Orientation::Forward,
            pcurve: Some(pcurve),
        });
    }
    let wire = b.topology_mut().add_loop(Loop { edges: uses });
    for k in 0..3 {
        let back = graphs && k == 2;
        let span = if back { (1.0, 0.0) } else { (0.0, 1.0) };
        b.set_pcurve_interval(wire, k, Interval::new(span.0, span.1));
    }
    let surface = b.add_surface(Surface::BSpline(BSplineSurface {
        u_degree: 2,
        v_degree: 2,
        control_points: net,
        u_knots: vec![0.0, 1.0],
        u_multiplicities: vec![3, 3],
        v_knots: vec![0.0, 1.0],
        v_multiplicities: vec![3, 3],
        weights: Some(weights),
        knot_spec: KnotSpec::Unspecified,
        u_closed: false,
        v_closed: false,
        self_intersect: None,
    }));
    b.topology_mut().add_face(Face {
        surface: Some(surface),
        bounds: vec![FaceBound {
            loop_id: wire,
            orientation: Orientation::Forward,
            outer: true,
        }],
        orientation,
    });
    b.finish().expect("a valid patch")
}

/// An exact face's side is its loop's, turned by its flag, whichever parameter the patch ends in
/// a point along.
#[test]
fn a_patch_ending_in_a_point_keeps_the_side_of_its_loop() {
    for along_v in [false, true] {
        for (flag, side) in [(Orientation::Forward, 1.0), (Orientation::Reversed, -1.0)] {
            let patch = octant(along_v, flag, false);
            assert_eq!(
                exchanged_in_exact(&patch)
                    .surface(0, patch.topology().faces()[0].surface.unwrap())
                    .is_some(),
                along_v
            );
            let (mesh, _, deviation) = tessellate_exact(&patch, TOLERANCE, 1e-3, 0.0).unwrap();
            assert!(deviation.bound().expect("certified") <= 1e-3);
            let mut area = 0.0;
            for t in mesh.triangles() {
                let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
                let normal = (b - a).cross(c - a);
                assert!(side * normal.dot(a + b + c) > 0.0, "{along_v} {flag:?}");
                area += 0.5 * normal.length();
            }
            assert!((area - FRAC_PI_2).abs() < 3e-3, "{area}");
        }
    }
}

/// A pcurve that is a graph over the first parameter is none with the two exchanged: the face is
/// left as it is, and its trim closes across an edge the tessellator does not close.
#[test]
fn a_patch_ending_in_a_point_whose_pcurves_cannot_be_exchanged_is_refused() {
    let patch = octant(true, Orientation::Forward, true);
    let error = tessellate_exact(&patch, TOLERANCE, 1e-3, 0.0).expect_err("refused");
    assert!(
        error
            .to_string()
            .contains("cannot be read with their coordinates exchanged"),
        "{error}"
    );
}

#[test]
fn a_polyline_pcurve_is_bounded_piecewise_across_its_corners() {
    // The kinked bottom pcurve has corners no sample sits on: no chord bound
    // holds across one, so the span is cut there (#413).
    let patch = cylinder_patch(true);
    let (mesh, _, deviation) = tessellate_exact(&patch, TOLERANCE, 1e-2, 0.0).unwrap();
    let bound = deviation.bound().expect("a certified bound");
    let area: f64 = mesh
        .indices
        .as_chunks::<3>()
        .0
        .iter()
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize]);
            0.5 * (b - a).cross(c - a).length()
        })
        .sum();
    assert!((area - FRAC_PI_2).abs() <= bound * 4.0, "{area}");
    assert!(deviation.report(1e-2).unbounded().next().is_none());
}

#[test]
fn a_pcurve_ranks_by_its_handle_not_by_its_use() {
    // The cylinder's pcurves are shared across loops, and a use's key is
    // the rank of its handle among the distinct handles, in handle order.
    let exact = extrude_profile_exact(&circle(1.0), Vec3::Z, 1.0, TOLERANCE).unwrap();
    let exchanged = exchanged_in_exact(&exact);
    let view = from_exact(&exact, &exchanged).unwrap();
    let handles: std::collections::BTreeSet<_> = exact
        .topology()
        .loops()
        .iter()
        .flat_map(|wire| wire.edges.iter())
        .filter_map(|use_| use_.pcurve)
        .collect();
    assert!(handles.len() > 1, "the fixture must hold several pcurves");
    let mut seen = 0;
    for (wire, source) in view.loops().iter().zip(exact.topology().loops()) {
        for (use_, original) in wire.edges.iter().zip(&source.edges) {
            let (Some(pcurve), Some(handle)) = (use_.pcurve, original.pcurve) else {
                continue;
            };
            let rank = handles.iter().position(|h| *h == handle).unwrap();
            assert_eq!(pcurve.key as usize, rank);
            seen += 1;
        }
    }
    assert!(seen > 1);
}

/// Two cylinders crossing at `angle` about x, united in a graph compiled
/// exactly: the section of their walls has no closed form, so it is traced.
fn crossed_cylinders(angle: f64, radii: (f64, f64)) -> ExactBRep {
    let mut builder = GeometryGraphBuilder::new();
    let mut push = |node| builder.push(node).expect("a valid node");
    let mut pipe = |radius: f64, transform: Transform3| {
        let profile = push(GeometryNode::Profile(circle(radius)));
        let solid = push(GeometryNode::SolidOperation(SolidOperation::Extrusion {
            profile,
            direction: Vec3::Z,
            depth: 3.0,
        }));
        push(GeometryNode::Instance(Instance {
            source: solid,
            transform,
        }))
    };
    let upright = pipe(
        radii.0,
        Transform3::from_translation(Vec3::new(0.0, 0.0, -1.5)),
    );
    let centred = Transform3::from_translation(Vec3::new(0.0, 0.0, -1.5));
    let turn = Transform3::from_mat3(axiolid_core::Mat3::from_rotation_x(angle));
    let tilted = pipe(radii.1, turn * centred);
    let root = push(GeometryNode::SolidOperation(SolidOperation::Boolean {
        left: upright,
        right: tilted,
        operator: BooleanOperator::Union,
    }));
    let graph = builder.finish(vec![root]).expect("a valid graph");
    let options = ExecutionOptions::new(TOLERANCE);
    let mut solids = ReferenceExactCompiler::new()
        .compile_exact_batch_with_reports(&graph, &[root], &options)
        .expect("exact union");
    solids.remove(0).0
}

#[test]
fn an_exact_union_across_a_traced_section_tessellates_to_one_solid() {
    // The tilted pipe's section pcurves on the two walls walk the shared
    // edge at paces nothing relates (#413).
    for (angle, radii) in [(1.0, (0.5, 0.35)), (1.2, (0.6, 0.3))] {
        let exact = crossed_cylinders(angle, radii);
        assert!(
            exact
                .curves2()
                .iter()
                .any(|curve| matches!(curve, Curve2::Implicit(_))),
            "the section is traced"
        );
        let (mesh, closure, _) = tessellate_exact(&exact, TOLERANCE, 1e-2, 0.0)
            .unwrap_or_else(|e| panic!("{angle} {radii:?}: {e}"));
        assert_eq!(closure, MeshClosure::Solid, "{angle} {radii:?}");
        // The mesh inscribes the exact solid: a little under its volume.
        let (mesh, exact) = (mesh_volume(&mesh), exact_volume(&exact));
        assert!(
            mesh <= exact * (1.0 + 1e-9) && mesh >= 0.97 * exact,
            "{angle} {radii:?}: mesh volume {mesh}, exact {exact}"
        );
    }
}

#[test]
fn an_exact_boolean_closes_a_vertex_within_its_reading_not_beyond_the_chord_budget() {
    // Two pcurves meet at a vertex 1.6e-3 apart, above the chord budget.
    let patch = cylinder_patch_with_gap(false, 1.6e-3);
    let error = tessellate_exact(&patch, TOLERANCE, 1e-3, 0.0).expect_err("beyond the budget");
    assert!(
        matches!(&error, GeomError::Degenerate(text)
            if text == "pcurve endpoint disagrees with the welded topology vertex"),
        "{error:?}"
    );
    // The reading admits it, and a reading below the gap does not.
    let (_, _, deviation) = tessellate_exact(&patch, TOLERANCE, 1e-3, 2e-3).unwrap();
    let (_, _, closed) = tessellate_exact(&cylinder_patch(false), TOLERANCE, 1e-3, 2e-3).unwrap();
    let (bound, flush) = (deviation.bound().unwrap(), closed.bound().unwrap());
    assert!(
        bound >= flush + 1.5e-3,
        "the gap is in the bound: {bound}, {flush}"
    );
    assert!(tessellate_exact(&patch, TOLERANCE, 1e-3, 1e-3).is_err());
}

/// A closed contour of straight segments and arcs.
fn contour(segments: Vec<(Curve2, Interval)>) -> Profile {
    use axiolid_profile::{Contour, ContourProfile, ProfileSegment};
    let segments = segments
        .into_iter()
        .map(|(curve, domain)| ProfileSegment {
            curve,
            domain,
            same_sense: true,
        })
        .collect();
    Profile::Contour(ContourProfile {
        outer: Contour::new(segments),
        holes: Vec::new(),
    })
}

fn segment(from: Point2, to: Point2) -> (Curve2, Interval) {
    (
        Curve2::Line(Line2 {
            origin: from,
            direction: to - from,
        }),
        Interval::UNIT,
    )
}

/// The mesh edges used other than once each way.
fn open_edges(mesh: &TriMesh) -> Vec<(u32, u32)> {
    let mut directed = std::collections::HashMap::new();
    for t in mesh.indices.as_chunks::<3>().0 {
        for (x, y) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *directed.entry((x, y)).or_insert(0) += 1;
        }
    }
    let mut open: Vec<(u32, u32)> = directed
        .iter()
        .filter(|&(&(x, y), &n)| n != 1 || directed.get(&(y, x)) != Some(&1))
        .map(|(&edge, _)| edge)
        .collect();
    open.sort_unstable();
    open
}

/// #463's own cases: a face reaching the axis it turns about, at a cone's
/// apex or a sphere's poles, closes with a row of samples welded to the
/// pole's vertex, to a solid within the certified bound.
#[test]
fn faces_reaching_an_apex_or_a_pole_are_solids_within_their_bound() {
    let corners = [(0.0, 0.0), (1.5, 0.0), (0.0, 2.0)].map(|(x, y)| Point2::new(x, y));
    let cone = contour(
        (0..3)
            .map(|i| segment(corners[i], corners[(i + 1) % 3]))
            .collect(),
    );
    let half_disc = contour(vec![
        (
            Curve2::Circle(axiolid_curve::Circle2 {
                frame: axiolid_core::Frame2 {
                    origin: Point2::ZERO,
                    x: Vec2::X,
                    y: Vec2::Y,
                },
                radius: 1.2,
            }),
            Interval::new(-FRAC_PI_2, FRAC_PI_2),
        ),
        segment(Point2::new(0.0, 1.2), Point2::new(0.0, -1.2)),
    ]);
    for (name, profile, volume) in [
        ("cone", &cone, PI * 1.5 * 1.5 * 2.0 / 3.0),
        ("sphere", &half_disc, 4.0 / 3.0 * PI * 1.2_f64.powi(3)),
    ] {
        let exact = revolve_profile_exact(profile, Point3::ZERO, Vec3::Y, 2.0 * PI, TOLERANCE)
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        let start = std::time::Instant::now();
        let (mesh, deviation) = mesh_of(&exact, 1e-3);
        let elapsed = start.elapsed();
        let bound = deviation.bound().expect("a certified bound");
        assert!(bound <= 1e-3, "{name}: bound {bound:e} above the budget");
        let area = exact_properties(&exact, TOLERANCE).unwrap().area;
        let got = mesh_volume(&mesh);
        eprintln!(
            "{name}: {} triangles, {elapsed:.2?}, certified {bound:e}, volume off by {:e}",
            mesh.indices.len() / 3,
            (got - volume).abs()
        );
        assert!(
            (got - volume).abs() <= bound * area,
            "{name}: volume {got} against {volume}, bound {bound:e}"
        );
        assert_within_bound(&exact, &mesh, &deviation);
    }
}

/// Turns close, partial and whole (#503): a planar sector faces out of the
/// material whichever way its segment runs, and a wall swept by a falling
/// segment, whose loop runs clockwise in its parameters, faces the axis. The
/// base of a cylinder leaves the axis and its top comes back; a ring has both
/// off the axis and a falling wall inside; a cone standing on its apex has
/// only the top.
#[test]
fn revolved_sections_are_closed_solids_whichever_way_their_segments_run() {
    let turn = 1.5 * PI;
    // (name, section, volume of the full turn).
    type Case = (&'static str, &'static [(f64, f64)], f64);
    let cases: [Case; 4] = [
        (
            "cylinder",
            &[(0.0, 0.0), (1.5, 0.0), (1.5, 2.0), (0.0, 2.0)],
            PI * 2.25 * 2.0,
        ),
        (
            "cone",
            &[(0.0, 0.0), (1.5, 0.0), (0.0, 2.0)],
            PI * 2.25 * 2.0 / 3.0,
        ),
        (
            "cone on its apex",
            &[(0.0, 0.0), (1.5, 2.0), (0.0, 2.0)],
            PI * 2.25 * 2.0 / 3.0,
        ),
        (
            "ring",
            &[(1.0, 0.0), (2.0, 0.0), (2.0, 0.5), (1.0, 0.5)],
            PI * 3.0 * 0.5,
        ),
    ];
    for (name, section, full) in cases {
        let corners: Vec<Point2> = section.iter().map(|&(x, y)| Point2::new(x, y)).collect();
        let count = corners.len();
        let profile = contour(
            (0..count)
                .map(|i| segment(corners[i], corners[(i + 1) % count]))
                .collect(),
        );
        for angle in [turn, -turn, 2.0 * PI] {
            let volume = full * angle.abs() / (2.0 * PI);
            let name = format!("{name} through {angle:.2}");
            let exact = revolve_profile_exact(&profile, Point3::ZERO, Vec3::Y, angle, TOLERANCE)
                .unwrap_or_else(|e| panic!("{name}: {e}"));
            let (mesh, closure, deviation) = tessellate_exact(&exact, TOLERANCE, 1e-3, 0.0)
                .unwrap_or_else(|e| panic!("{name}: {e}"));
            assert_eq!(closure, MeshClosure::Solid, "{name}");
            assert!(open_edges(&mesh).is_empty(), "{name}");
            let bound = deviation.bound().expect("a certified bound");
            assert!(bound <= 1e-3, "{name}: bound {bound:e} above the budget");
            let area = exact_properties(&exact, TOLERANCE).unwrap().area;
            let got = mesh_volume(&mesh);
            assert!(
                (got - volume).abs() <= bound * area,
                "{name}: volume {got} against {volume}"
            );
            assert_within_bound(&exact, &mesh, &deviation);
        }
    }
}
