//! Cuts by planes lying any way (#476), one or several at once (#566).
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
    ClipPlane, CutLineSelection, CutLineSource, EdgeSelection, FaceSource, HiddenLineMesh,
    HiddenLineRequest, MeshHiddenLines, MeshId, MeshRole, Occlusion, View, ViewProjection,
    Visibility,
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
            // None: at most one plane cuts here.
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
        let clips = self.view.clip_planes();
        clips.fold(near, |least, clip| {
            least.min((clip.point - p).dot(clip.normal.normalize()))
        })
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
        let clips = self.view.clip_planes();
        let near = self.view.near.map(|near| frame.origin + frame.z * near);
        let planes = clips.map(|clip| (clip.point, clip.normal.normalize()));
        for (point, normal) in planes.chain(near.map(|point| (point, frame.z))) {
            let lean = normal.dot(way);
            if lean.abs() > 1e-9 {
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
    let (mut shared, mut further) = (0, 0);
    for seed in 0..480 {
        let meshes = scene(seed % 240);
        let entries = solids(&meshes);
        let mut view = view(&mut rng, seed % 2 == 1);
        if seed % 3 == 0 && seed % 2 == 0 {
            view = view.with_near(0.3 * unit(&mut rng));
        }
        // One plane, and then two to six about the middle: a box now and then.
        let count = if seed < 240 { 1 } else { 2 + seed as usize % 5 };
        let turned = looking_along(direction(&mut rng).normalize(), Point3::ZERO);
        let clips: Vec<ClipPlane> = (0..count)
            .map(|k| {
                if count == 1 {
                    let point = Point3::splat(1.0) + 0.5 * direction(&mut rng);
                    let normal = direction(&mut rng);
                    return ClipPlane { point, normal };
                }
                let normal = if count == 6 {
                    let side = [turned.x, turned.y, turned.z][k / 2];
                    side * if k % 2 == 0 { 1.0 } else { -1.0 }
                } else {
                    direction(&mut rng)
                };
                let out = 0.3 + 0.4 * unit(&mut rng).abs();
                let point = Point3::splat(1.1) + normal.normalize() * out;
                ClipPlane { point, normal }
            })
            .collect();
        let view = view.with_clips(&clips).expect("few enough");
        let faces_viewer = |clip: &ClipPlane| match view.projection {
            ViewProjection::Perspective => (view.frame.origin - clip.point).dot(clip.normal),
            _ => view.frame.z.dot(clip.normal),
        } > 0.0;
        facing += usize::from(count == 1 && faces_viewer(&clips[0]));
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
            let (plane, triangle) = match line.source {
                CutLineSource::ClipCap { triangle } => (0, triangle),
                CutLineSource::FurtherClipCap { plane, triangle } => (plane as usize, triangle),
                CutLineSource::CapEdge { .. } => {
                    shared += usize::from(count > 1);
                    continue;
                }
                _ => continue,
            };
            further += usize::from(plane > 0);
            let clip = clips[plane];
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
        "checked {checked} unsure {unsure} hidden {hidden} outlines {on_caps} facing {facing} \
         further {further} shared {shared}"
    );
    assert!(checked > 10_000 && hidden > 2_000 && on_caps > 1_000);
    assert!(unsure * 20 < checked && (60..180).contains(&facing));
    assert!(further > 500 && shared > 100, "{further} {shared}");
}

/// Over the lines in which two of several planes meet, the length inside each
/// solid and on the kept side of the others is what is listed.
#[test]
fn edges_shared_by_caps_of_several_planes_are_whole() {
    let mut rng = Lcg(566);
    let (mut total, mut with_near) = (0.0, 0);
    for seed in 0..160 {
        let meshes = scene(seed);
        let entries = solids(&meshes);
        let mut view = view(&mut rng, false);
        if seed % 2 == 0 {
            view = view.with_near(0.3 * unit(&mut rng));
        }
        let clips: Vec<ClipPlane> = (0..2 + seed as usize % 3)
            .map(|_| {
                let normal = direction(&mut rng);
                let point = Point3::splat(1.1) + normal.normalize() * 0.4 * unit(&mut rng).abs();
                ClipPlane { point, normal }
            })
            .collect();
        let view = view.with_clips(&clips).expect("few enough");
        let rays = Rays {
            meshes: &meshes,
            view,
        };
        let frame = view.frame;
        let mut planes: Vec<(Point3, Vec3)> = clips
            .iter()
            .map(|c| (c.point, c.normal.normalize()))
            .collect();
        planes.extend(view.near.map(|n| (frame.origin + frame.z * n, frame.z)));
        let mut want = 0.0;
        for (i, &(p, m)) in planes.iter().enumerate() {
            for &(q, n) in &planes[i + 1..] {
                let along = m.cross(n);
                // In the first plane, square to the line, to the second.
                let to = m.cross(along);
                let start = p + to * (n.dot(q - p) / n.dot(to));
                let along = along.normalize();
                let middle = (Point3::splat(1.2) - start).dot(along);
                let steps = 6000;
                let step = 8.0 / f64::from(steps);
                for k in 0..steps {
                    let at = start + along * (middle - 4.0 + (f64::from(k) + 0.5) * step);
                    // The boxes are convex, and wound outwards.
                    let inside = |mesh: &TriMesh| {
                        mesh.triangles().all(|t| {
                            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
                            (b - a).cross(c - a).dot(at - a) < 0.0
                        })
                    };
                    if rays.kept(at) > -1e-9 {
                        let solids = meshes.iter().filter(|mesh| inside(mesh)).count();
                        want +=
                            solids as f64 * step * (along - frame.z * along.dot(frame.z)).length();
                    }
                }
            }
        }
        let request = HiddenLineRequest::new(&entries, view, EdgeSelection::new(None), LIMITS);
        let cut = scalar()
            .cut_lines(&request, CutLineSelection::all(), &options())
            .expect("cut lines");
        let edges = cut
            .lines
            .iter()
            .filter(|l| matches!(l.source, CutLineSource::CapEdge { .. }));
        let got: f64 = edges.map(|l| l.start.distance(l.end)).sum();
        assert!((got - want).abs() < 0.03, "scene {seed}: {got}, not {want}");
        total += got;
        with_near += usize::from(view.near.is_some() && got > 0.0);
    }
    assert!(total > 50.0 && with_near > 20, "{total} {with_near}");
}

/// A plane given twice is one plane, and of several the order names the caps.
#[test]
fn planes_are_named_by_their_position() {
    let cube = box_mesh([0.0; 3], [2.0; 3]);
    let entries = solids(std::slice::from_ref(&cube));
    let plane = |x: f64, normal: Vec3| ClipPlane {
        point: Point3::new(x, 0.0, 0.0),
        normal,
    };
    let (right, left) = (Vec3::new(1.0, 0.0, 1.0), Vec3::new(-1.0, 0.0, 1.0));
    // The second is the first by another point and a longer normal.
    let again = ClipPlane {
        point: Point3::new(0.0, 5.0, 3.0),
        normal: right * 2.5,
    };
    let planes = [plane(3.0, right), again, plane(-0.5, left)];
    let view = View::new(plan_frame()).with_clips(&planes).expect("three");
    let request = HiddenLineRequest::new(&entries, view, EdgeSelection::new(None), LIMITS);
    let cut = scalar()
        .cut_lines(&request, CutLineSelection::all(), &options())
        .expect("cut lines");
    let mut names: Vec<Option<u32>> = cut
        .lines
        .iter()
        .map(|line| match line.source {
            CutLineSource::ClipCap { .. } => Some(0),
            CutLineSource::FurtherClipCap { plane, .. } => Some(plane),
            CutLineSource::CapEdge { .. } => None,
            other => panic!("{other:?}"),
        })
        .collect();
    names.dedup();
    assert_eq!(names, [Some(0), Some(2), None]);
    let faces = common::try_faces(&ScalarVisibleFaces::new(), &entries, view, None);
    let sources: Vec<FaceSource> = faces
        .expect("faces")
        .regions
        .iter()
        .map(|r| r.source)
        .collect();
    assert_eq!(
        sources,
        [FaceSource::ClipCap, FaceSource::FurtherClipCap(2)]
    );
    // Kept on both sides of one plane is the plane itself, and no volume.
    let back = plane(3.0, -right);
    let view = View::new(plan_frame())
        .with_clips(&[planes[0], back])
        .expect("two");
    let outcome = draw(&scalar(), &entries, view);
    assert!(outcome.segments.is_empty(), "{:?}", outcome.segments);
}

/// The edges the caps of `mesh` in the depth `near` and in a clip plane share,
/// as `(visible, from, to)` in the image, and the length of all outlines.
fn cap_edges(
    mesh: &TriMesh,
    near: f64,
    at: Point3,
    normal: Vec3,
) -> (Vec<(bool, Point2, Point2)>, f64) {
    let meshes = [mesh.clone()];
    let entries = solids(&meshes);
    let view = View::new(plan_frame())
        .with_near(near)
        .with_clip(at, normal);
    let request = HiddenLineRequest::new(
        &entries,
        view,
        EdgeSelection::new(None).with_hidden(true),
        LIMITS,
    );
    let cut = scalar()
        .cut_lines(&request, CutLineSelection::all(), &options())
        .expect("cut lines");
    let length = cut.lines.iter().map(|l| l.start.distance(l.end)).sum();
    let edges = cut
        .lines
        .iter()
        .filter(|l| matches!(l.source, CutLineSource::CapEdge { .. }));
    let visible = |v| v == Visibility::Visible;
    (
        edges
            .map(|l| (visible(l.visibility), l.start, l.end))
            .collect(),
        length,
    )
}

/// The caps of a box, 2 x 2 x 2 from the origin, in the depth 1 and in a plane
/// that meets it at `x = 1`: they share the line across the box there.
#[test]
fn caps_in_both_planes_share_an_edge() {
    let cube = box_mesh([0.0; 3], [2.0; 3]);
    let p = Point2::new;
    let slope = Vec3::new(1.0, 0.0, 1.0);
    let (edges, length) = cap_edges(&cube, 1.0, Point3::new(2.0, 0.0, 0.0), slope);
    assert_eq!(edges, [(true, p(1.0, 0.0), p(1.0, 2.0))]);
    // Round both caps, 1 x 2 each in the image, the shared side once.
    assert!((length - 10.0).abs() < 1e-12, "{length}");
    // The other side of the plane: the clip cap faces away, under the other.
    let (edges, _) = cap_edges(&cube, 1.0, Point3::new(2.0, 0.0, 0.0), -slope);
    assert_eq!(edges, [(true, p(1.0, 0.0), p(1.0, 2.0))]);
    // The planes meet outside, and in a face, where the outline is the line.
    for x in [5.0, -1.0, 3.0, 1.0] {
        let (edges, _) = cap_edges(&cube, 1.0, Point3::new(x, 0.0, 0.0), slope);
        assert!(edges.is_empty(), "{x}: {edges:?}");
    }
}

/// The shared edges of tilted planes with many boxes, whose corners and
/// diagonals often lie on a plane, against samples along the shared line.
#[test]
fn shared_edges_of_caps_are_where_the_line_is_inside() {
    let mut rng = Lcg(4760);
    let mut found = 0;
    for _ in 0..1500 {
        let corner = [0, 1, 2].map(|_| rng.below(3) as f64);
        let size = [0, 1, 2].map(|_| 1.0 + rng.below(3) as f64);
        let mesh = box_mesh(corner, [0, 1, 2].map(|k| corner[k] + size[k]));
        let near = 1.0 + rng.below(4) as f64;
        let normal = Vec3::new(
            rng.below(5) as f64 - 2.0,
            rng.below(5) as f64 - 2.0,
            rng.below(3) as f64,
        );
        if normal.x == 0.0 && normal.y == 0.0 {
            continue;
        }
        let at = Point3::new(rng.below(5) as f64, rng.below(5) as f64, near);
        let (edges, _) = cap_edges(&mesh, near, at, normal);
        let along = Point2::new(-normal.y, normal.x);
        let steps = 4001;
        // Inside in the image and, for the box to have a cap there, in depth.
        let deep = corner[2] < near && near < corner[2] + size[2];
        let inside = (0..steps)
            .filter(|k| {
                let q = Point2::new(at.x, at.y) + along * (f64::from(*k) / 200.0 - 10.0025);
                deep && (0..2).all(|i| corner[i] < q[i] && q[i] < corner[i] + size[i])
            })
            .count();
        let want = along.length() * inside as f64 / 200.0;
        let got: f64 = edges.iter().map(|(_, a, b)| a.distance(*b)).sum();
        assert!(
            (want - got).abs() < 0.05,
            "{corner:?} {size:?} {near} {at} {normal}: {got} {want}"
        );
        found += usize::from(got > 0.0);
    }
    assert!(found > 100, "{found}");
}

/// Parts of a solid that only touch the planes where they meet have no edge
/// there, whatever the rest of it does.
#[test]
fn parts_that_touch_both_planes_share_no_edge() {
    let join = |parts: &[TriMesh]| {
        let mut all = TriMesh::new(Vec::new(), Vec::new());
        for part in parts {
            let base = all.positions.len() as u32;
            all.positions.extend(&part.positions);
            all.indices.extend(part.indices.iter().map(|i| i + base));
        }
        all
    };
    // The planes z = 1 and x + z = 2 meet over x = 1; this box is cut there
    // over y from 0 to 1.
    let cut = box_mesh([0.0; 3], [2.0, 1.0, 2.0]);
    let expected = [(true, Point2::new(1.0, 0.0), Point2::new(1.0, 1.0))];
    // One that stands on the plane z = 1 from above.
    let above = box_mesh([0.0, 3.0, 1.0], [2.0, 4.0, 2.0]);
    // A ridge along the shared line, from below.
    let ridge = {
        let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        let corners = [5.0, 6.0].map(|y| [p(0.0, y, 0.0), p(3.0, y, 0.0), p(1.0, y, 1.0)]);
        let faces = [
            [0, 1, 2],
            [5, 4, 3],
            [0, 3, 4],
            [0, 4, 1],
            [1, 4, 5],
            [1, 5, 2],
            [2, 5, 3],
            [2, 3, 0],
        ];
        TriMesh::new(corners.concat(), faces.concat())
    };
    for touching in [&above, &ridge] {
        let mesh = join(&[cut.clone(), touching.clone()]);
        let slope = Vec3::new(1.0, 0.0, 1.0);
        for normal in [slope, -slope] {
            let (edges, _) = cap_edges(&mesh, 1.0, Point3::new(2.0, 0.0, 0.0), normal);
            assert_eq!(edges, expected, "{normal}");
        }
    }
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
fn what_is_no_plane_is_refused() {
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
        let faces = common::try_faces(
            &ScalarVisibleFaces::new(),
            &entries,
            view.with_clip(point, normal),
            None,
        );
        let error = error.expect_err("refused").error;
        assert!(faces
            .expect_err("refused")
            .error
            .to_string()
            .contains("clip plane"));
        assert!(
            matches!(&error, GeomError::InvalidInput(text) if text.contains("clip plane")),
            "{error}"
        );
    }
}
