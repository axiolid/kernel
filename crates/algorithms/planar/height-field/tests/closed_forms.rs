//! Envelopes, curves and solids with closed-form answers.

mod common;

use axiolid_core::{Point3, Vec2};
use axiolid_height_field::{CurveKind, Envelope, HeightField, HeightSource, PlanePatch, SolidFace};
use axiolid_mesh::{EdgeAdjacency, TriMesh};
use common::{build, build_in, options, p2, plane, rect};

fn plan_area(mesh: &TriMesh) -> f64 {
    let mut twice = 0.0;
    for t in mesh.indices.chunks(3) {
        let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
        let area = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
        assert!(area > 0.0, "a triangle does not face up");
        twice += area;
    }
    0.5 * twice
}

/// A frustum pit in level ground: a `2w x 2h` bottom at depth `d`, sides
/// rising one in one, as five patches that share their corners.
fn pit(w: f64, h: f64, depth: f64, reach: f64) -> Vec<PlanePatch> {
    let (wo, ho) = (w + reach, h + reach);
    let side = |gradient: Vec2, at: (f64, f64), region| PlanePatch {
        origin: Point3::new(at.0, at.1, -depth),
        gradient,
        region,
    };
    vec![
        plane(-depth, 0.0, 0.0, rect(-w, -h, w, h)),
        side(
            Vec2::new(0.0, -1.0),
            (0.0, -h),
            vec![p2(-wo, -ho), p2(wo, -ho), p2(w, -h), p2(-w, -h)],
        ),
        side(
            Vec2::new(1.0, 0.0),
            (w, 0.0),
            vec![p2(w, -h), p2(wo, -ho), p2(wo, ho), p2(w, h)],
        ),
        side(
            Vec2::new(0.0, 1.0),
            (0.0, h),
            vec![p2(w, h), p2(wo, ho), p2(-wo, ho), p2(-w, h)],
        ),
        side(
            Vec2::new(-1.0, 0.0),
            (-w, 0.0),
            vec![p2(-w, h), p2(-wo, ho), p2(-wo, -ho), p2(-w, -h)],
        ),
    ]
}

/// The prismatoid of a frustum with 1:1 sides: `∫ (2w + 2s)(2h + 2s) ds`.
fn frustum(w: f64, h: f64, depth: f64) -> f64 {
    4.0 * (w * h * depth + (w + h) * depth * depth / 2.0 + depth.powi(3) / 3.0)
}

#[test]
fn a_pit_in_level_ground_has_its_top_edge_and_its_volume() {
    let ground = [plane(0.0, 0.0, 0.0, rect(-20.0, -20.0, 20.0, 20.0))];
    let pit = pit(5.0, 3.0, 2.0, 4.0);
    let fields = [HeightField::Planes(&ground), HeightField::Planes(&pit)];
    let overlay = build(&fields).expect("an overlay");
    let lower = overlay.envelope(Envelope::Lower, &options()).unwrap();
    assert_eq!(plan_area(&lower.mesh), 1600.0);
    assert_eq!(lower.tied_faces, 0);

    // The top edge: the bottom outline grown by the depth, at the ground.
    let [edge] = &lower.curves[..] else {
        panic!("{:?}", lower.curves);
    };
    assert_eq!(
        (edge.fields, edge.kind, edge.closed),
        ([0, 1], CurveKind::Crossing, true)
    );
    let mut corners: Vec<(f64, f64, f64)> = edge.points.iter().map(|p| (p.x, p.y, p.z)).collect();
    corners.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(
        corners,
        [
            (-7.0, -5.0, 0.0),
            (-7.0, 5.0, 0.0),
            (7.0, -5.0, 0.0),
            (7.0, 5.0, 0.0)
        ]
    );
    // The ground is on the curve's left, so it runs clockwise round the pit.
    let mut twice = 0.0;
    for k in 0..4 {
        let (a, b) = (edge.points[k], edge.points[(k + 1) % 4]);
        twice += a.x * b.y - a.y * b.x;
    }
    assert_eq!(twice, -2.0 * 140.0);

    let soil = overlay.between(1, 0, &options()).unwrap();
    assert_eq!((soil.solids.len(), soil.collapsed), (1, 0));
    let solid = &soil.solids[0];
    assert!(
        (solid.volume - frustum(5.0, 3.0, 2.0)).abs() < 1e-12,
        "{}",
        solid.volume
    );
    assert!(EdgeAdjacency::build(&solid.mesh).is_closed_two_manifold());
    assert!(
        !solid.faces.contains(&SolidFace::Wall),
        "both meet at the edge"
    );
    assert_eq!(solid.plan.len(), 1);
    assert_eq!(
        solid.plan[0].outer,
        rect(-7.0, -5.0, 7.0, 5.0).into_iter().collect::<Vec<_>>()
    );
    // Nothing else: outside the edge the ground is below the slopes.
    let above = overlay.between(0, 1, &options()).unwrap();
    assert_eq!(above.solids.len(), 1);
    assert!(
        above.solids[0].faces.contains(&SolidFace::Wall),
        "the slopes stop in the air"
    );
    assert_eq!(above.solids[0].plan[0].holes.len(), 1);
}

#[test]
fn the_upper_envelope_builds_a_pit_from_one_field_per_side() {
    // Each side rises over the whole plan; the pit is their maximum with the
    // bottom. The hips are where two sides cross, exactly.
    let whole = || rect(-9.0, -9.0, 9.0, 9.0);
    let side = |a: f64, b: f64, c: f64| [plane(c, a, b, whole())];
    let sides = [
        side(1.0, 0.0, -7.0),
        side(-1.0, 0.0, -7.0),
        side(0.0, 1.0, -5.0),
        side(0.0, -1.0, -5.0),
        side(0.0, 0.0, -2.0),
    ];
    let fields: Vec<_> = sides.iter().map(|side| HeightField::Planes(side)).collect();
    let options = options();
    let upper = build(&fields)
        .unwrap()
        .envelope(Envelope::Upper, &options)
        .unwrap();
    assert_eq!(plan_area(&upper.mesh), 324.0);
    // It is a field again: cut the ground with it.
    let ground = [plane(0.0, 0.0, 0.0, whole())];
    let cut = build(&[
        HeightField::Planes(&ground),
        HeightField::Surface(&upper.mesh),
    ])
    .unwrap();
    let soil = cut.between(1, 0, &options).unwrap();
    assert_eq!(soil.solids.len(), 1);
    assert!((soil.solids[0].volume - frustum(5.0, 3.0, 2.0)).abs() < 1e-12);
}

#[test]
fn a_field_that_ends_in_the_air_leaves_a_rim_and_walls() {
    let ground = [plane(1.0, 0.0, 0.0, rect(0.0, 0.0, 4.0, 4.0))];
    let slab = [plane(0.0, 0.0, 0.0, rect(1.0, 1.0, 3.0, 2.0))];
    let overlay = build(&[HeightField::Planes(&ground), HeightField::Planes(&slab)]).unwrap();
    let lower = overlay.envelope(Envelope::Lower, &options()).unwrap();
    let [rim] = &lower.curves[..] else {
        panic!("{:?}", lower.curves);
    };
    assert_eq!(
        (rim.kind, rim.closed, rim.points.len()),
        (CurveKind::Rim, true, 4)
    );
    assert!(
        rim.points.iter().all(|p| p.z == 1.0),
        "at the first field's height"
    );
    assert_eq!(lower.mesh.positions.len(), 4 + 4 + 4, "torn along the rim");
    assert_eq!(plan_area(&lower.mesh), 16.0);

    let solid = &overlay.between(1, 0, &options()).unwrap().solids[0];
    assert_eq!(solid.volume, 2.0);
    assert_eq!(solid.mesh.triangle_count(), 12);
    let walls = solid
        .faces
        .iter()
        .filter(|&&face| face == SolidFace::Wall)
        .count();
    assert_eq!(walls, 8);
    let top = SolidFace::Upper(HeightSource { field: 0, piece: 0 });
    assert!(solid.faces.contains(&top));
}

#[test]
fn a_saddle_gives_two_parts_and_curves_that_end() {
    // z = x·y read on four triangles about the origin against z = 0.
    let saddle = TriMesh::new(
        vec![
            Point3::ZERO,
            Point3::new(1.0, 1.0, 1.0),
            Point3::new(-1.0, 1.0, -1.0),
            Point3::new(-1.0, -1.0, 1.0),
            Point3::new(1.0, -1.0, -1.0),
        ],
        vec![0, 1, 2, 0, 2, 3, 0, 3, 4, 0, 4, 1],
    );
    let level = [plane(0.0, 0.0, 0.0, rect(-1.0, -1.0, 1.0, 1.0))];
    let overlay = build(&[HeightField::Surface(&saddle), HeightField::Planes(&level)]).unwrap();
    let below = overlay.between(0, 1, &options()).unwrap();
    assert_eq!(below.solids.len(), 2, "the parts touch at the origin only");
    for solid in &below.solids {
        // Over [0, 1]²: two triangles rising to one corner of height 1.
        assert!((solid.volume - 1.0 / 3.0).abs() < 1e-15, "{}", solid.volume);
    }
    let lower = overlay.envelope(Envelope::Lower, &options()).unwrap();
    assert_eq!(lower.curves.len(), 4, "four curves meet at the origin");
    for curve in &lower.curves {
        assert!(!curve.closed && curve.kind == CurveKind::Crossing);
        assert!(curve.points.iter().all(|p| p.z == 0.0));
        assert!(curve.points.contains(&Point3::ZERO));
    }
}

#[test]
fn fields_with_one_plane_tie_and_nothing_lies_between_them() {
    let a = [plane(1.0, 0.5, 0.0, rect(0.0, 0.0, 2.0, 2.0))];
    let b = [plane(1.0, 0.5, 0.0, rect(1.0, 0.0, 3.0, 2.0))];
    let overlay = build(&[HeightField::Planes(&a), HeightField::Planes(&b)]).unwrap();
    for which in [Envelope::Lower, Envelope::Upper] {
        let surface = overlay.envelope(which, &options()).unwrap();
        assert_eq!(surface.tied_faces, 1);
        assert_eq!(plan_area(&surface.mesh), 6.0);
        let own = |field| surface.sources.iter().filter(|s| s.field == field).count();
        assert!(own(0) >= 2 && own(1) >= 2, "the first field takes the tie");
        // They meet at x = 2 at one height.
        assert_eq!(surface.curves.len(), 1);
        assert_eq!(surface.curves[0].kind, CurveKind::Crossing);
    }
    assert!(overlay.between(0, 1, &options()).unwrap().solids.is_empty());
    assert!(overlay.between(1, 0, &options()).unwrap().solids.is_empty());
}

#[test]
fn a_domain_crops_and_its_holes_are_left_out() {
    let ground = [plane(2.0, 0.0, 0.0, rect(0.0, 0.0, 10.0, 10.0))];
    let floor = [plane(0.0, 0.0, 0.0, rect(0.0, 0.0, 10.0, 10.0))];
    let fields = [HeightField::Planes(&ground), HeightField::Planes(&floor)];
    let (outer, hole) = (rect(1.0, 1.0, 6.0, 5.0), rect(2.0, 2.0, 3.0, 4.0));
    for reversed in [false, true] {
        let (mut outer, mut hole) = (outer.clone(), hole.clone());
        if reversed {
            outer.reverse();
            hole.reverse();
        }
        let overlay = build_in(&fields, &outer, &[hole]).unwrap();
        let upper = overlay.envelope(Envelope::Upper, &options()).unwrap();
        assert_eq!(plan_area(&upper.mesh), 18.0);
        let solids = overlay.between(1, 0, &options()).unwrap().solids;
        assert_eq!(solids.len(), 1);
        assert_eq!(solids[0].volume, 36.0);
        assert_eq!(solids[0].plan[0].holes.len(), 1);
    }
}

/// The slopes and the turn are no binary64 numbers, so no patch stays flat and
/// every crossing is rounded. The volume is that of the frustum all the same.
#[test]
fn a_turned_pit_with_irrational_slopes_closes() {
    let (sin, cos) = 0.7_f64.sin_cos();
    let steep = 40.0_f64.to_radians().tan();
    let (w, depth) = (5.0, 2.3);
    let turn = |x: f64, y: f64| p2(100.0 + cos * x - sin * y, 50.0 + sin * x + cos * y);
    let ring = |r: f64| [turn(-r, -r), turn(r, -r), turn(r, r), turn(-r, r)];
    let (inner, outer) = (ring(w), ring(w + 6.0));
    let mut patches = vec![PlanePatch {
        origin: Point3::new(100.0, 50.0, -depth),
        gradient: Vec2::ZERO,
        region: inner.to_vec(),
    }];
    for (k, normal) in [(0.0, -1.0), (1.0, 0.0), (0.0, 1.0), (-1.0, 0.0)]
        .into_iter()
        .enumerate()
    {
        let next = (k + 1) % 4;
        let along = turn(normal.0, normal.1) - turn(0.0, 0.0);
        patches.push(PlanePatch {
            origin: Point3::new(inner[k].x, inner[k].y, -depth),
            gradient: along * steep,
            region: vec![inner[k], outer[k], outer[next], inner[next]],
        });
    }
    let ground = [plane(0.0, 0.0, 0.0, rect(0.0, 0.0, 200.0, 100.0))];
    let overlay = build(&[HeightField::Planes(&ground), HeightField::Planes(&patches)]).unwrap();
    let evidence = overlay.evidence();
    assert!(evidence.source_pieces > 6, "a bent patch is triangles");
    assert!(evidence.height_displacement < 1e-13);
    let solid = &overlay.between(1, 0, &options()).unwrap().solids[0];
    let grown = |s: f64| 2.0 * (w + s);
    // Simpson's rule is exact for the quadratic section area.
    let reach = depth / steep;
    let exact = depth / 6.0
        * (grown(0.0).powi(2) + 4.0 * grown(0.5 * reach).powi(2) + grown(reach).powi(2));
    assert!(
        (solid.volume - exact).abs() < 1e-9,
        "{} {exact}",
        solid.volume
    );
    let lower = overlay.envelope(Envelope::Lower, &options()).unwrap();
    assert_eq!(lower.curves.len(), 1);
    assert!(lower.curves[0].closed && lower.curves[0].kind == CurveKind::Crossing);
    assert!(lower.snap.displacement.get() > 0.0);
}

/// What lies hidden leaves no trace: the edges of the higher field cut no
/// triangle of the lower one.
#[test]
fn hidden_edges_leave_no_vertex() {
    let floor = [plane(0.0, 0.25, 0.0, rect(0.0, 0.0, 6.0, 6.0))];
    let mut roof = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let (x, y) = (2.0 * f64::from(i), 2.0 * f64::from(j));
            roof.push(plane(5.0, 0.0, 0.0, rect(x, y, x + 2.0, y + 2.0)));
        }
    }
    let overlay = build(&[HeightField::Planes(&floor), HeightField::Planes(&roof)]).unwrap();
    let lower = overlay.envelope(Envelope::Lower, &options()).unwrap();
    assert_eq!(lower.mesh.positions.len(), 4);
    assert_eq!(lower.mesh.triangle_count(), 2);
    assert_eq!(plan_area(&lower.mesh), 36.0);
}

#[test]
fn the_plan_a_part_crosses_is_split_where_it_only_pinches() {
    // Two squares of a lower field share a corner.
    let low = [
        plane(0.0, 0.0, 0.0, rect(0.0, 0.0, 1.0, 1.0)),
        plane(0.0, 0.0, 0.0, rect(1.0, 1.0, 2.0, 2.0)),
    ];
    let high = [plane(1.0, 0.0, 0.0, rect(0.0, 0.0, 2.0, 2.0))];
    let overlay = build(&[HeightField::Planes(&low), HeightField::Planes(&high)]).unwrap();
    let solids = overlay.between(0, 1, &options()).unwrap().solids;
    assert_eq!(solids.len(), 2);
    assert!(solids.iter().all(|solid| solid.volume == 1.0));
    // The high field left over is one plan region round that corner, pinched:
    // its fill still covers it once.
    let lower = overlay.envelope(Envelope::Lower, &options()).unwrap();
    assert_eq!(plan_area(&lower.mesh), 4.0);

    // In the middle of a wider field it is one region with a pinched hole.
    let low = [
        plane(0.0, 0.0, 0.0, rect(1.0, 1.0, 2.0, 2.0)),
        plane(0.0, 0.0, 0.0, rect(2.0, 2.0, 3.0, 3.0)),
    ];
    let high = [plane(1.0, 0.0, 0.0, rect(0.0, 0.0, 4.0, 4.0))];
    let overlay = build(&[HeightField::Planes(&low), HeightField::Planes(&high)]).unwrap();
    let lower = overlay.envelope(Envelope::Lower, &options()).unwrap();
    assert_eq!(plan_area(&lower.mesh), 16.0);
}
