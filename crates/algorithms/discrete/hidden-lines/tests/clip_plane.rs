//! Cuts by a plane lying any way (#476).
//!
//! A clip plane parallel to the image cuts as the near depth does, so the two
//! drawings are the same to the bit. For planes lying any way, every piece is
//! checked by a ray that knows of no caps: a point is hidden when, on its way
//! to the viewer, some stretch on the kept side of every plane lies inside a
//! solid. The boundary of the cut solid, cap or not, is where such a stretch
//! ends.

mod common;

use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{Frame3, Point2, Point3, Tolerance, Vec3};
use axiolid_hidden_lines::ScalarVisibleFaces;
use axiolid_mesh::TriMesh;
use axiolid_mesh_hidden_lines_contract::conformance::clip::ClipConformanceSuite;
use axiolid_mesh_hidden_lines_contract::{
    CutLineSelection, CutLineSource, EdgeSelection, HiddenLineMesh, HiddenLineRequest,
    MeshHiddenLines, MeshId, MeshRole, Occlusion, View, ViewProjection, Visibility,
};
use common::{box_mesh, draw, looking_along, plan_frame, scalar, scene, solids, Lcg, LIMITS};

fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::new(1e-9, 1e-9).expect("tolerance"))
}

/// A number in `-1..1`.
fn unit(rng: &mut Lcg) -> f64 {
    rng.below(2_000_001) as f64 / 1_000_000.0 - 1.0
}

fn direction(rng: &mut Lcg) -> Vec3 {
    loop {
        let v = Vec3::new(unit(rng), unit(rng), unit(rng));
        if (0.1..1.0).contains(&v.length()) {
            return v;
        }
    }
}

/// A view of the scenes, whose boxes lie within `0..2.5`: parallel, or from an
/// eye outside of them.
fn view(rng: &mut Lcg, perspective: bool) -> View {
    let z = direction(rng).normalize();
    let middle = Point3::splat(1.2);
    if perspective {
        let frame = looking_along(z, middle + z * 6.0);
        View::perspective(frame, -0.5).expect("a view")
    } else {
        View::new(looking_along(z, middle))
    }
}

/// Lines as `(name, visible, start, end)`: edges and cut lines alike.
type Lines = Vec<(String, bool, Point2, Point2)>;

fn lines(meshes: &[TriMesh], view: View) -> Lines {
    let entries = solids(meshes);
    let mut out: Lines = draw(&scalar(), &entries, view)
        .segments
        .iter()
        .map(|s| {
            let name = format!("{:?}", s.source);
            (name, s.visibility == Visibility::Visible, s.start, s.end)
        })
        .collect();
    let request = HiddenLineRequest::new(&entries, view, EdgeSelection::new(Some(0.5)), LIMITS);
    let selection = CutLineSelection::all().with_intersections(false);
    let cut = scalar()
        .cut_lines(&request, selection, &options())
        .expect("cut lines");
    out.extend(cut.lines.iter().map(|line| {
        let triangle = match line.source {
            CutLineSource::Cap { triangle } | CutLineSource::ClipCap { triangle } => triangle,
            other => panic!("{other:?}"),
        };
        (
            format!("{triangle:?}"),
            line.visibility == Visibility::Visible,
            line.start,
            line.end,
        )
    }));
    out
}

#[test]
fn a_plane_parallel_to_the_image_cuts_as_the_near_depth() {
    let mut rng = Lcg(476);
    let mut caps = 0;
    for seed in 0..40 {
        let meshes = scene(seed);
        // Axes and depths that are exact, so that both name the same plane.
        let origin = Point3::new(1.0, 1.0, 5.0);
        for perspective in [false, true] {
            let frame = Frame3 {
                origin,
                ..plan_frame()
            };
            let near = -4.5 + rng.below(9) as f64 / 8.0;
            let plain = if perspective {
                View::perspective(frame, -0.25).expect("a view")
            } else {
                View::new(frame)
            };
            let by_depth = lines(&meshes, plain.with_near(near));
            let at = origin + Vec3::new(3.0, -2.0, near);
            let by_plane = lines(&meshes, plain.with_clip(at, Vec3::Z * 0.3));
            assert_eq!(
                by_depth, by_plane,
                "scene {seed}, perspective {perspective}"
            );
            caps += by_plane
                .iter()
                .filter(|l| l.0.contains("SourceTriangle"))
                .count();
        }
    }
    assert!(caps > 500, "{caps}");
}

/// Decides visibility without edges, faces in front or caps.
struct Rays<'a> {
    meshes: &'a [TriMesh],
    view: View,
}

impl Rays<'_> {
    /// How far inside the kept side of every plane a point is.
    fn kept(&self, p: Point3) -> f64 {
        let depth = (p - self.view.frame.origin).dot(self.view.frame.z);
        let near = self.view.near.map_or(f64::INFINITY, |near| near - depth);
        let clip = self.view.clip.expect("a clip plane");
        near.min((clip.point - p).dot(clip.normal.normalize()))
    }

    /// Whether `p` is hidden; `None` where the ray comes too near an edge.
    fn hidden(&self, p: Point3) -> Option<bool> {
        let frame = self.view.frame;
        let (way, reach) = match self.view.projection {
            ViewProjection::Perspective => {
                let way = frame.origin - p;
                (way.normalize(), way.length())
            }
            _ => (frame.z, 100.0),
        };
        // Per solid, where the ray meets it.
        let mut stops = vec![1e-7, reach];
        let mut met = vec![Vec::new(); self.meshes.len()];
        for (mesh, met) in self.meshes.iter().zip(&mut met) {
            for t in mesh.triangles() {
                let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
                let normal = (b - a).cross(c - a).normalize();
                let lean = normal.dot(way);
                if lean.abs() < 1e-6 {
                    if normal.dot(p - a).abs() < 1e-6 {
                        return None;
                    }
                    continue;
                }
                let at = normal.dot(a - p) / lean;
                if at < 1e-7 {
                    // Behind the point, or its own faces.
                    if at > -1e-7 || at < 0.0 {
                        continue;
                    }
                }
                let hit = p + way * at;
                let inside = [(a, b), (b, c), (c, a)]
                    .map(|(u, v)| (v - u).normalize().cross(hit - u).dot(normal))
                    .into_iter()
                    .fold(f64::INFINITY, f64::min);
                if inside.abs() < 1e-6 {
                    return None;
                }
                if inside > 0.0 {
                    met.push(at);
                    stops.push(at);
                }
            }
        }
        // Where a plane ends the kept side, which is linear along the ray.
        let clip = self.view.clip.expect("a clip plane");
        for (point, normal) in [
            (Some(clip.point), clip.normal.normalize()),
            (
                self.view.near.map(|near| frame.origin + frame.z * near),
                frame.z,
            ),
        ] {
            let lean = normal.dot(way);
            if let Some(point) = point.filter(|_| lean.abs() > 1e-9) {
                stops.push(normal.dot(point - p) / lean);
            }
        }
        stops.retain(|&s| (1e-7..=reach).contains(&s));
        stops.sort_by(f64::total_cmp);
        for pair in stops.windows(2) {
            if pair[1] - pair[0] < 1e-6 {
                continue;
            }
            let middle = 0.5 * (pair[0] + pair[1]);
            let inside = met
                .iter()
                .any(|met| met.iter().filter(|&&at| at > middle).count() % 2 == 1);
            if inside && self.kept(p + way * middle) > 0.0 {
                return Some(true);
            }
        }
        Some(false)
    }
}

/// The image of a point.
fn image(view: &View, p: Point3) -> Point2 {
    let d = p - view.frame.origin;
    let (u, v, w) = (
        d.dot(view.frame.x),
        d.dot(view.frame.y),
        d.dot(view.frame.z),
    );
    match view.projection {
        ViewProjection::Perspective => Point2::new(u / -w, v / -w),
        _ => Point2::new(u, v),
    }
}

/// The point of a segment of space over an image point of it.
fn lift(view: &View, [a, b]: [Point3; 2], at: Point2) -> Point3 {
    let (mut lo, mut hi) = (0.0, 1.0);
    let (from, to) = (image(view, a), image(view, b));
    let along = to - from;
    let want = (at - from).dot(along);
    for _ in 0..80 {
        let middle = 0.5 * (lo + hi);
        if (image(view, a.lerp(b, middle)) - from).dot(along) < want {
            lo = middle;
        } else {
            hi = middle;
        }
    }
    a.lerp(b, lo)
}

/// Every piece of every edge and outline, and that together they are the edges' kept parts.
#[test]
fn slanted_cuts_agree_with_rays() {
    let mut rng = Lcg(1476);
    let (mut checked, mut unsure, mut hidden, mut on_caps, mut facing) = (0, 0, 0, 0, 0);
    for seed in 0..240 {
        let meshes = scene(seed);
        let entries = solids(&meshes);
        let mut view = view(&mut rng, seed % 2 == 1);
        if seed % 3 == 0 && seed % 2 == 0 {
            view = view.with_near(0.3 * unit(&mut rng));
        }
        let at = Point3::splat(1.0) + 0.5 * direction(&mut rng);
        let view = view.with_clip(at, direction(&mut rng));
        let clip = view.clip.expect("a clip plane");
        let towards = match view.projection {
            ViewProjection::Perspective => (view.frame.origin - clip.point).dot(clip.normal),
            _ => view.frame.z.dot(clip.normal),
        };
        facing += usize::from(towards > 0.0);
        let rays = Rays {
            meshes: &meshes,
            view,
        };
        let mut judge = |what: &str, ends: [Point3; 2], visible: bool, from: Point2, to: Point2| {
            for part in [0.31, 0.5, 0.77] {
                let p = lift(&view, ends, from.lerp(to, part));
                if (to - from).length() < 1e-5 {
                    continue;
                }
                assert!(
                    rays.kept(p) > -1e-6,
                    "scene {seed} {what}: removed, yet drawn"
                );
                match rays.hidden(p) {
                    Some(is) => {
                        assert_eq!(!is, visible, "scene {seed} {what} at {p}");
                        checked += 1;
                        hidden += usize::from(is);
                    }
                    None => unsure += 1,
                }
            }
        };
        let outcome = draw(&scalar(), &entries, view);
        let mut drawn = std::collections::BTreeMap::<(u64, [u32; 2]), f64>::new();
        for s in &outcome.segments {
            let mesh = &meshes[s.source.mesh.0 as usize - 1];
            let ends = s.source.vertices.map(|v| mesh.positions[v as usize]);
            let visible = s.visibility == Visibility::Visible;
            judge("edge", ends, visible, s.start, s.end);
            let sum = drawn
                .entry((s.source.mesh.0, s.source.vertices))
                .or_default();
            *sum += lift(&view, ends, s.start).distance(lift(&view, ends, s.end));
        }
        // The kept part of each box edge is drawn whole.
        for (m, mesh) in meshes.iter().enumerate() {
            for edge in common::BOX_EDGES {
                let [a, b] = edge.map(|v| mesh.positions[v as usize]);
                let (ka, kb) = (rays.kept(a), rays.kept(b));
                let steps = 4000;
                let inside = (0..steps)
                    .filter(|k| {
                        rays.kept(a.lerp(b, (f64::from(*k) + 0.5) / f64::from(steps))) > 0.0
                    })
                    .count();
                let want = a.distance(b) * inside as f64 / f64::from(steps);
                let got = drawn.get(&(m as u64 + 1, edge)).copied().unwrap_or(0.0);
                assert!(
                    (got - want).abs() < 2e-3,
                    "scene {seed} {edge:?}: {got} {want} ({ka} {kb})"
                );
            }
        }
        let request = HiddenLineRequest::new(&entries, view, EdgeSelection::new(Some(0.5)), LIMITS);
        let selection = CutLineSelection::all().with_intersections(false);
        let cut = scalar()
            .cut_lines(&request, selection, &options())
            .expect("cut lines");
        for line in &cut.lines {
            let CutLineSource::ClipCap { triangle } = line.source else {
                continue;
            };
            // Where the plane cuts the triangle.
            let mesh = &meshes[triangle.mesh.0 as usize - 1];
            let t = &mesh.indices[3 * triangle.triangle as usize..][..3];
            let corners = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize]);
            let beyond = corners.map(|p| (p - clip.point).dot(clip.normal));
            let ends: Vec<Point3> = [(0, 1), (1, 2), (2, 0)]
                .into_iter()
                .filter(|&(i, j)| beyond[i] * beyond[j] < 0.0)
                .map(|(i, j)| corners[i].lerp(corners[j], beyond[i] / (beyond[i] - beyond[j])))
                .collect();
            if let [a, b] = ends[..] {
                let visible = line.visibility == Visibility::Visible;
                judge("outline", [a, b], visible, line.start, line.end);
                on_caps += 1;
            }
        }
    }
    println!(
        "Z checked {checked} unsure {unsure} hidden {hidden} outlines {on_caps} facing {facing}"
    );
    assert!(checked > 10_000 && hidden > 2_000 && on_caps > 1_000);
    assert!(unsure * 20 < checked && (60..180).contains(&facing));
}

#[test]
fn the_conformance_suite_passes() {
    let report = ClipConformanceSuite::run(&scalar());
    assert!(report.claimed && report.is_success(), "{report}");
}

/// Panes over an edge are counted only where the plane leaves them.
#[test]
fn a_removed_pane_is_not_seen_through() {
    let quad = |y0: f64, y1: f64, z: f64| {
        let corners = [(0.0, y0), (4.0, y0), (4.0, y1), (0.0, y1)];
        let corners = corners.map(|(x, y)| Point3::new(x, y, z)).to_vec();
        TriMesh::new(corners, vec![0, 1, 2, 0, 2, 3])
    };
    let (floor, pane) = (quad(0.0, 1.0, 0.0), quad(-1.0, 2.0, 1.0));
    let glass = [Occlusion::SeeThrough; 2];
    let meshes = [
        HiddenLineMesh::new(MeshId(1), MeshRole::Sheet, &floor),
        HiddenLineMesh::new(MeshId(2), MeshRole::Sheet, &pane).with_occlusion(&glass),
    ];
    let clip = Point3::new(2.5, 0.0, 0.0);
    let view = View::new(plan_frame()).with_clip(clip, Vec3::new(1.0, 0.0, 1.0));
    let outcome = draw(&scalar(), &meshes, view);
    let pieces: Vec<_> = outcome
        .segments
        .iter()
        .filter(|s| s.source.mesh == MeshId(1) && s.source.vertices == [0, 1])
        .map(|s| (s.seen_through, s.start.x, s.end.x))
        .collect();
    assert_eq!(pieces, [(1, 0.0, 1.5), (0, 1.5, 2.5)]);
}

#[test]
fn what_is_no_plane_is_refused_and_faces_refuse_every_one() {
    let mesh = box_mesh([0.0; 3], [1.0; 3]);
    let entries = solids(std::slice::from_ref(&mesh));
    let view = View::new(plan_frame());
    let bad = [
        (Point3::ZERO, Vec3::ZERO),
        (Point3::ZERO, Vec3::new(0.0, f64::NAN, 1.0)),
        (Point3::splat(f64::INFINITY), Vec3::X),
    ];
    for (point, normal) in bad {
        let error = common::try_draw(&scalar(), &entries, view.with_clip(point, normal));
        let error = error.expect_err("refused").error;
        assert!(
            matches!(&error, GeomError::InvalidInput(text) if text.contains("clip plane")),
            "{error}"
        );
    }
    let clipped = view.with_clip(Point3::splat(0.5), Vec3::ONE);
    let error = common::try_faces(&ScalarVisibleFaces::new(), &entries, clipped, None);
    match error.expect_err("refused").error {
        GeomError::UnsupportedInput { input, .. } => {
            assert!(input.contains("clip plane"), "{input}")
        }
        other => panic!("{other}"),
    }
}
