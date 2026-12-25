//! Visible faces cut by planes lying any way (#476), one or several (#566).
//!
//! Every scene is checked by rays in binary64 that share no code with the
//! provider: along the ray of an image point the view keeps one stretch, from
//! the nearest of the near depth and the clip planes it faces to the farthest of
//! the far depth and the others. What is seen is the plane the stretch starts on,
//! where that point is inside a solid, or else the first triangle in it.

mod common;

use axiolid_core::{Frame3, Point2, Point3, Vec3};
use axiolid_hidden_lines::{ScalarVisibleFaces, ScanVisibleFaces, UnprunedVisibleFaces};
use axiolid_mesh::TriMesh;
use axiolid_mesh_hidden_lines_contract::conformance::clip::ClipConformanceSuite;
use axiolid_mesh_hidden_lines_contract::{
    ClipPlane, FaceGroup, FaceSource, HiddenLineMesh, MeshId, MeshRole, View, VisibleFaceOutcome,
    VisibleRegion,
};
use common::topology::assert_valid_topology;
use common::{box_mesh, plan_frame, scene, solids, try_faces, views, Lcg};

const EPS: f64 = 1e-7;
const GROUP: FaceSource = FaceSource::Group(FaceGroup(0));

/// A mesh in view space.
struct Seen {
    solid: bool,
    triangles: Vec<[[f64; 3]; 3]>,
}

/// The depth of a triangle at `q`, if it is over it.
fn depth([a, b, c]: &[[f64; 3]; 3], q: Point2) -> Option<f64> {
    let cross =
        |p: &[f64; 3], r: &[f64; 3]| (p[0] - q.x) * (r[1] - q.y) - (p[1] - q.y) * (r[0] - q.x);
    let (u, v, w) = (cross(b, c), cross(c, a), cross(a, b));
    let area = u + v + w;
    if area.abs() < 1e-12 || [u, v, w].iter().any(|x| x * area < 0.0) {
        return None;
    }
    Some((u * a[2] + v * b[2] + w * c[2]) / area)
}

/// A plane `normal · p = distance` in view space, and the name of its cap.
type Cut = ([f64; 3], f64, FaceSource);

/// What is seen at `q`; `Err` where rounding could decide it.
fn seen(
    meshes: &[Seen],
    (near, far): (Option<f64>, Option<f64>),
    cuts: &[Cut],
    q: Point2,
) -> Result<Option<(usize, FaceSource)>, ()> {
    let (mut top, mut source) = (near.unwrap_or(f64::INFINITY), FaceSource::Cap);
    let mut bottom = far.unwrap_or(f64::NEG_INFINITY);
    let (mut gone, mut unsure) = (false, false);
    for &(normal, distance, cap) in cuts {
        let left = distance - normal[0] * q.x - normal[1] * q.y;
        if normal[2].abs() < 1e-12 {
            unsure |= left.abs() < EPS;
            gone |= left < 0.0;
            continue;
        }
        let level = left / normal[2];
        unsure |= (level - top).abs() < EPS || (level - bottom).abs() < EPS;
        if normal[2] > 0.0 && level < top {
            (top, source) = (level, cap);
        }
        if normal[2] < 0.0 {
            bottom = bottom.max(level);
        }
    }
    if unsure || (top - bottom).abs() < EPS {
        return Err(());
    }
    if gone {
        return Ok(None);
    }
    if top <= bottom {
        return Ok(None);
    }
    let mut found: Vec<(f64, (usize, FaceSource))> = Vec::new();
    for (index, mesh) in meshes.iter().enumerate() {
        let mut above = 0;
        for w in mesh.triangles.iter().filter_map(|t| depth(t, q)) {
            if (w - top).abs() < EPS || (w - bottom).abs() < EPS {
                return Err(());
            }
            above += usize::from(w > top);
            if w < top && w > bottom {
                found.push((w, (index, GROUP)));
            }
        }
        if mesh.solid && above % 2 == 1 {
            found.push((top, (index, source)));
        }
    }
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    let Some(&(depth, first)) = found.first() else {
        return Ok(None);
    };
    if found
        .iter()
        .any(|&(w, other)| other != first && depth - w < EPS)
    {
        return Err(());
    }
    Ok(Some(first))
}

fn rings(region: &VisibleRegion) -> impl Iterator<Item = &Vec<Point2>> {
    std::iter::once(&region.outer).chain(&region.holes)
}

/// Whether `p` is in the region: inside an odd number of its rings.
fn holds(region: &VisibleRegion, p: Point2) -> bool {
    let mut odd = false;
    for ring in rings(region) {
        for (a, b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let right = p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x);
            odd ^= (a.y > p.y) != (b.y > p.y) && right;
        }
    }
    odd
}

fn beside_an_edge(outcome: &VisibleFaceOutcome, p: Point2) -> bool {
    outcome.regions.iter().flat_map(rings).any(|ring| {
        ring.iter()
            .zip(ring.iter().cycle().skip(1))
            .any(|(&a, &b)| {
                let along = b - a;
                let t = ((p - a).dot(along) / along.length_squared()).clamp(0.0, 1.0);
                p.distance(a + along * t) < EPS
            })
    })
}

fn unit(rng: &mut Lcg) -> f64 {
    rng.below(2_000_001) as f64 / 1_000_000.0 - 1.0
}

#[test]
fn regions_agree_with_rays() {
    let mut rng = Lcg(47_600);
    let (mut checked, mut unsure, mut caps, mut near_caps, mut along) = (0, 0, 0, 0, 0);
    let (mut both, mut further) = (0, 0);
    for seed in 0..60 {
        let boxes = scene(seed % 20);
        let views = views();
        let (name, frame): (_, Frame3) = views[seed as usize % views.len()];
        // Every third scene starts with a surface, which has no caps.
        let role = |i: usize| {
            if i == 0 && seed % 3 == 0 {
                MeshRole::Sheet
            } else {
                MeshRole::Solid
            }
        };
        let entries: Vec<HiddenLineMesh<'_>> = boxes
            .iter()
            .enumerate()
            .map(|(i, mesh)| HiddenLineMesh::new(MeshId(i as u64 + 1), role(i), mesh))
            .collect();
        let to_view = |p: Point3| {
            let d = p - frame.origin;
            [d.dot(frame.x), d.dot(frame.y), d.dot(frame.z)]
        };
        let meshes: Vec<Seen> = boxes
            .iter()
            .enumerate()
            .map(|(i, mesh)| {
                let corner = |i: u32| to_view(mesh.positions[i as usize]);
                let triangles = mesh.indices.as_chunks::<3>().0.iter();
                let triangles = triangles.map(|t| t.map(corner)).collect();
                Seen {
                    solid: role(i) == MeshRole::Solid,
                    triangles,
                }
            })
            .collect();
        let all = || meshes.iter().flat_map(|m| m.triangles.iter().flatten());
        let low = [0, 1, 2].map(|k| all().map(|p| p[k]).fold(f64::INFINITY, f64::min));
        let high = [0, 1, 2].map(|k| all().map(|p| p[k]).fold(f64::NEG_INFINITY, f64::max));
        // One plane, then two to six.
        for case in 0..12 {
            let at = |t: f64| {
                Point3::new(0.0, 0.0, 0.0)
                    + Vec3::from([0, 1, 2].map(|k| low[k] + (high[k] - low[k]) * t))
            };
            let count = if case < 6 { 1 } else { case - 4 };
            let planes: Vec<(Vec3, Vec3)> = (0..count.min(6))
                .map(|k| {
                    let middle = at(0.5 + 0.2 * unit(&mut rng));
                    // One plane now and then is along the way the view looks.
                    let level = if case % 6 == 5 && k == 0 {
                        0.0
                    } else {
                        unit(&mut rng)
                    };
                    let normal = Vec3::new(unit(&mut rng), unit(&mut rng), level);
                    // Several keep the middle, so that something is left.
                    let normal = if count > 1 && normal.dot(middle - at(0.5)) < 0.0 {
                        -normal
                    } else {
                        normal
                    };
                    (middle, normal)
                })
                .collect();
            along += usize::from(case % 6 == 5);
            let mut view = View::new(frame);
            let near = (case % 2 == 1).then(|| low[2] + (high[2] - low[2]) * 0.7);
            let far = (case % 3 == 1).then(|| low[2] + (high[2] - low[2]) * 0.3);
            if let Some(near) = near {
                view = view.with_near(near);
            }
            if let Some(far) = far {
                view = view.with_far(far);
            }
            let world = |v: Vec3| frame.x * v.x + frame.y * v.y + frame.z * v.z;
            let clips: Vec<ClipPlane> = planes
                .iter()
                .map(|&(middle, normal)| ClipPlane {
                    point: frame.origin + world(middle),
                    normal: world(normal),
                })
                .collect();
            view = view.with_clips(&clips).expect("few enough");
            let context = format!("scene {seed} {name}, case {case}");
            let outcome = try_faces(&ScalarVisibleFaces::new(), &entries, view, None)
                .unwrap_or_else(|error| panic!("{context}: {error}"));
            assert_valid_topology(&outcome);
            for other in [
                try_faces(&ScanVisibleFaces, &entries, view, None),
                try_faces(&UnprunedVisibleFaces, &entries, view, None),
            ] {
                assert_eq!(outcome.regions, other.expect("faces").regions, "{context}");
            }
            let count = |s| outcome.regions.iter().filter(|r| r.source == s).count();
            caps += count(FaceSource::ClipCap);
            near_caps += count(FaceSource::Cap);
            both += usize::from(count(FaceSource::ClipCap) > 0 && count(FaceSource::Cap) > 0);
            let cuts: Vec<Cut> = (0..)
                .zip(&planes)
                .map(|(k, (middle, normal))| {
                    let cap = match k {
                        0 => FaceSource::ClipCap,
                        k => FaceSource::FurtherClipCap(k),
                    };
                    (normal.to_array(), normal.dot(*middle), cap)
                })
                .collect();
            let of_further = |r: &&VisibleRegion| matches!(r.source, FaceSource::FurtherClipCap(_));
            further += outcome.regions.iter().filter(of_further).count();
            for i in 0..40 {
                for j in 0..40 {
                    let along = |k: usize, i: i32, off: f64| {
                        low[k] + (high[k] - low[k]) * (1.05 * (f64::from(i) + off) / 40.0 - 0.025)
                    };
                    let q = Point2::new(along(0, i, 0.4142), along(1, j, 0.732));
                    let expected = seen(&meshes, (near, far), &cuts, q);
                    let Some(expected) = expected.ok().filter(|_| !beside_an_edge(&outcome, q))
                    else {
                        unsure += 1;
                        continue;
                    };
                    checked += 1;
                    let mut held: Vec<_> = outcome
                        .regions
                        .iter()
                        .filter(|r| holds(r, q))
                        .map(|r| (r.mesh.0 as usize - 1, r.source))
                        .collect();
                    held.dedup();
                    assert_eq!(held, Vec::from_iter(expected), "{context}: {q}");
                }
            }
        }
    }
    println!("{checked} checked, {unsure} unsure, caps {caps} and {near_caps}, {both} with both, {along} along, {further} further caps");
    assert!(unsure * 10 < checked && caps > 100 && near_caps > 50 && both > 30);
    assert!(further > 200, "{further}");
}

/// A plane parallel to the image is a near depth by another name.
#[test]
fn a_plane_parallel_to_the_image_leaves_the_regions_of_the_near_depth() {
    let mut caps = 0;
    for seed in 0..20 {
        let boxes = scene(seed);
        let entries = solids(&boxes);
        let near = 0.5 + seed as f64 / 16.0;
        let plain = View::new(plan_frame());
        let run = |view| {
            try_faces(&ScalarVisibleFaces::new(), &entries, view, None)
                .expect("faces")
                .regions
        };
        let by_depth = run(plain.with_near(near));
        let at = Point3::new(3.0, -2.0, near);
        let by_plane = run(plain.with_clip(at, Vec3::Z * 0.3));
        assert_eq!(by_depth.len(), by_plane.len(), "scene {seed}");
        for (a, b) in by_depth.iter().zip(&by_plane) {
            let source = if a.source == FaceSource::Cap {
                FaceSource::ClipCap
            } else {
                a.source
            };
            assert_eq!(
                (a.mesh, source, &a.outer, &a.holes, &a.triangles),
                (b.mesh, b.source, &b.outer, &b.holes, &b.triangles),
                "scene {seed}"
            );
            caps += usize::from(b.source == FaceSource::ClipCap);
        }
        // Both at once: the caps are those of the near depth.
        assert_eq!(
            run(plain.with_near(near).with_clip(at, Vec3::Z)),
            by_depth,
            "scene {seed}"
        );
    }
    assert!(caps > 20, "{caps}");
}

/// The inside of a box, cut twice: its caps share a border, and that is the
/// only corner they have besides the box's.
#[test]
fn caps_of_both_planes_end_on_each_other() {
    let cube: TriMesh = box_mesh([0.0; 3], [2.0; 3]);
    let entries = solids(std::slice::from_ref(&cube));
    let view = View::new(plan_frame()).with_near(1.0);
    let view = view.with_clip(Point3::new(2.5, 0.0, 0.0), Vec3::new(1.0, 0.0, 1.0));
    let outcome = try_faces(&ScalarVisibleFaces::new(), &entries, view, None).expect("faces");
    let p = Point2::new;
    let found: Vec<_> = outcome
        .regions
        .iter()
        .map(|r| (r.source, r.outer.clone()))
        .collect();
    assert_eq!(
        found,
        [
            (
                FaceSource::Cap,
                vec![p(0.0, 0.0), p(1.5, 0.0), p(1.5, 2.0), p(0.0, 2.0)]
            ),
            (
                FaceSource::ClipCap,
                vec![p(1.5, 0.0), p(2.0, 0.0), p(2.0, 2.0), p(1.5, 2.0)]
            ),
        ]
    );
}

#[test]
fn the_conformance_suite_passes() {
    let report = ClipConformanceSuite::run_faces(&ScalarVisibleFaces::new());
    assert!(report.claimed && report.is_success(), "{report}");
}
