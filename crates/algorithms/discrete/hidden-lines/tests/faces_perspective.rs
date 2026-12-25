//! Visible faces seen from an eye (#387).
//!
//! Every scene is checked by rays in binary64 that share no code with the
//! provider. The ray through an image point starts at the eye; the view keeps
//! one stretch of it, between the near depth, the far depth and the clip plane.
//! What is seen is the plane the stretch starts on, where that point is inside
//! a solid, or else the first triangle in it. Whether the point is inside is
//! asked of the line on the eye's side of it, behind the eye as well; the
//! provider asks the other side.

mod common;

use axiolid_core::{Aabb2, Point2, Point3, Vec3};
use axiolid_hidden_lines::{ScalarVisibleFaces, ScanVisibleFaces, UnprunedVisibleFaces};
use axiolid_mesh::TriMesh;
use axiolid_mesh_hidden_lines_contract::{
    ClipPlane, FaceGroup, FaceSource, HiddenLineMesh, MeshId, MeshRole, View, VisibleFaceOutcome,
    VisibleRegion,
};
use common::topology::assert_valid_topology;
use common::{box_mesh, looking_along, plan_frame, scene, solids, try_faces, Lcg};

const EPS: f64 = 1e-7;
const GROUP: FaceSource = FaceSource::Group(FaceGroup(0));

struct Seen {
    solid: bool,
    triangles: Vec<[Vec3; 3]>,
}

/// How far along `ray` its line meets a triangle; `Err` beside its border.
fn hit([a, b, c]: &[Vec3; 3], ray: Vec3) -> Result<Option<f64>, ()> {
    let normal = (*b - *a).cross(*c - *a);
    let slope = normal.dot(ray);
    if slope.abs() < 1e-9 * normal.length() {
        return Err(());
    }
    let at = normal.dot(*a) / slope;
    let p = ray * at;
    let side = |a: &Vec3, b: &Vec3| (*b - *a).cross(p - *a).dot(normal) / normal.length_squared();
    let least = side(a, b).min(side(b, c)).min(side(c, a));
    if least.abs() < EPS {
        return Err(());
    }
    Ok((least > 0.0).then_some(at))
}

/// What is seen along `ray`, whose points are at the depths `-t`: more than one
/// where caps of solids that overlap lie in one plane. `Err` where rounding
/// could decide it.
fn seen(
    meshes: &[Seen],
    (near, far): (f64, Option<f64>),
    clips: &[(Vec3, f64, FaceSource)],
    ray: Vec3,
) -> Result<Vec<(usize, FaceSource)>, ()> {
    let (mut first, mut source) = (-near, FaceSource::Cap);
    let mut last = far.map_or(f64::INFINITY, |far| -far);
    for &(normal, distance, cap) in clips {
        let slope = normal.dot(ray);
        if slope.abs() < 1e-6 || distance.abs() < EPS {
            return Err(());
        }
        let at = distance / slope;
        if (at - first).abs() < EPS || (at - last).abs() < EPS {
            return Err(());
        }
        // Kept where `t * slope <= distance`.
        if slope > 0.0 {
            // Behind the eye: nothing in front of it is kept.
            last = last.min(at);
        } else if at > first {
            (first, source) = (at, cap);
        }
    }
    if first >= last {
        return Ok(Vec::new());
    }
    let mut found: Vec<(f64, (usize, FaceSource))> = Vec::new();
    for (index, mesh) in meshes.iter().enumerate() {
        let mut before = 0;
        for triangle in &mesh.triangles {
            let Some(at) = hit(triangle, ray)? else {
                continue;
            };
            if (at - first).abs() < EPS || (at - last).abs() < EPS {
                return Err(());
            }
            before += usize::from(at < first);
            if at > first && at < last {
                found.push((at, (index, GROUP)));
            }
        }
        if mesh.solid && before % 2 == 1 {
            found.push((first, (index, source)));
        }
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    let Some(&(nearest, _)) = found.first() else {
        return Ok(Vec::new());
    };
    if nearest == first {
        found.retain(|&(at, _)| at == first);
    } else if found[1..]
        .iter()
        .any(|&(at, what)| what != found[0].1 && at - nearest < EPS)
    {
        return Err(());
    } else {
        found.truncate(1);
    }
    Ok(found.into_iter().map(|(_, what)| what).collect())
}

fn rings(region: &VisibleRegion) -> impl Iterator<Item = &Vec<Point2>> {
    std::iter::once(&region.outer).chain(&region.holes)
}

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

fn direction(rng: &mut Lcg) -> Vec3 {
    loop {
        let v = Vec3::new(unit(rng), unit(rng), unit(rng));
        if (0.1..1.0).contains(&v.length()) {
            return v.normalize();
        }
    }
}

#[test]
fn regions_agree_with_rays_from_the_eye() {
    let mut rng = Lcg(387);
    let (mut checked, mut covered, mut unsure, mut tied) = (0, 0, 0, 0);
    let (mut caps, mut clip_caps, mut further, mut inside) = (0, 0, 0, 0);
    for case in 0..320_u64 {
        let boxes = scene(case % 20);
        let role = |i: usize| {
            if i == 0 && case % 3 == 0 {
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
        // From outside of the boxes, which lie within `0..2.5`, or among them.
        let z = direction(&mut rng);
        let among = case % 2 == 1;
        let eye = Point3::splat(1.2) + z * if among { 0.4 } else { 5.0 };
        inside += usize::from(among);
        let frame = looking_along(z, eye);
        let near = if among { -0.1 } else { -3.5 - unit(&mut rng) };
        let mut view = View::perspective(frame, near).expect("a view");
        let far = (case % 5 == 0).then_some(near - 2.0);
        if let Some(far) = far {
            view = view.with_far(far);
        }
        // None, one, or in the last cases up to five planes about the middle.
        let count = match case {
            0..240 => usize::from(case % 4 >= 2),
            _ => 2 + case as usize % 4,
        };
        let planes: Vec<ClipPlane> = (0..count)
            .map(|_| {
                if count == 1 {
                    let point = Point3::splat(1.2) + direction(&mut rng) * 0.4;
                    let normal = direction(&mut rng);
                    return ClipPlane { point, normal };
                }
                let normal = direction(&mut rng);
                let point = Point3::splat(1.2) + normal * (0.2 + 0.4 * unit(&mut rng).abs());
                ClipPlane { point, normal }
            })
            .collect();
        view = view.with_clips(&planes).expect("few enough");
        // The image is cropped: among the boxes it reaches far out.
        let half = if among { 2.0 } else { 0.4 };
        let region = Aabb2 {
            min: Point2::splat(-half),
            max: Point2::splat(half),
        };
        let context = format!("case {case}");
        let outcome = try_faces(&ScalarVisibleFaces::new(), &entries, view, Some(region))
            .unwrap_or_else(|error| panic!("{context}: {error}"));
        assert_valid_topology(&outcome);
        for other in [
            try_faces(&ScanVisibleFaces, &entries, view, Some(region)),
            try_faces(&UnprunedVisibleFaces, &entries, view, Some(region)),
        ] {
            assert_eq!(outcome.regions, other.expect("faces").regions, "{context}");
        }
        let count = |s| outcome.regions.iter().filter(|r| r.source == s).count();
        caps += count(FaceSource::Cap);
        clip_caps += count(FaceSource::ClipCap);
        let to_view = |v: Vec3| Vec3::new(v.dot(frame.x), v.dot(frame.y), v.dot(frame.z));
        let meshes: Vec<Seen> = boxes
            .iter()
            .enumerate()
            .map(|(i, mesh)| Seen {
                solid: role(i) == MeshRole::Solid,
                triangles: mesh
                    .indices
                    .as_chunks::<3>()
                    .0
                    .iter()
                    .map(|t| t.map(|i| to_view(mesh.positions[i as usize] - eye)))
                    .collect(),
            })
            .collect();
        let clips: Vec<(Vec3, f64, FaceSource)> = (0..)
            .zip(&planes)
            .map(|(k, clip)| {
                let cap = match k {
                    0 => FaceSource::ClipCap,
                    k => FaceSource::FurtherClipCap(k),
                };
                (to_view(clip.normal), clip.normal.dot(clip.point - eye), cap)
            })
            .collect();
        let of_further = |r: &&VisibleRegion| matches!(r.source, FaceSource::FurtherClipCap(_));
        further += outcome.regions.iter().filter(of_further).count();
        for i in 0..40 {
            for j in 0..40 {
                let along = |i: i32, off: f64| half * ((f64::from(i) + off) / 20.0 - 1.0);
                let q = Point2::new(along(i, 0.4142), along(j, 0.732));
                let expected = seen(&meshes, (near, far), &clips, Vec3::new(q.x, q.y, -1.0));
                let Some(expected) = expected.ok().filter(|_| !beside_an_edge(&outcome, q)) else {
                    unsure += 1;
                    continue;
                };
                checked += 1;
                covered += usize::from(!expected.is_empty());
                tied += usize::from(expected.len() > 1);
                let mut held: Vec<_> = outcome
                    .regions
                    .iter()
                    .filter(|r| holds(r, q))
                    .map(|r| (r.mesh.0 as usize - 1, r.source))
                    .collect();
                held.dedup();
                assert_eq!(held, expected, "{context}: {q}");
            }
        }
    }
    println!("{checked} checked, {covered} covered, {tied} tied, {unsure} unsure; caps {caps}, in clip planes {clip_caps} and {further}; {inside} among the boxes");
    assert!(unsure * 1000 < checked && covered * 6 > checked && tied > 1000);
    assert!(caps > 60 && clip_caps > 60 && further > 60);
}

fn areas(meshes: &[HiddenLineMesh<'_>], view: View) -> [f64; 3] {
    let outcome = try_faces(&ScalarVisibleFaces::new(), meshes, view, None).expect("faces");
    let mut areas = [0.0; 3];
    for region in &outcome.regions {
        let kind = match region.source {
            FaceSource::Cap => 1,
            FaceSource::ClipCap => 2,
            _ => 0,
        };
        areas[kind] += rings(region)
            .map(|ring| common::ring_area(ring))
            .sum::<f64>();
    }
    areas
}

/// Boxes seen from the origin down `-z`, whose images follow by hand.
#[test]
fn boxes_have_the_images_worked_out_by_hand() {
    let close = |mesh: &TriMesh, role, view, expected: [f64; 3]| {
        let actual = areas(&[HiddenLineMesh::new(MeshId(1), role, mesh)], view);
        let same = actual
            .iter()
            .zip(&expected)
            .all(|(a, b)| (a - b).abs() < 1e-12);
        assert!(same, "{actual:?} {expected:?}");
    };
    let view = View::perspective(plan_frame(), -1.0).expect("a view");
    // The front, 2 x 2 at the depth 2, and beside it a side from 2 to 4.
    let beside = box_mesh([1.0, -1.0, -4.0], [3.0, 1.0, -2.0]);
    close(&beside, MeshRole::Solid, view, [1.1875, 0.0, 0.0]);
    // Cut by the near plane.
    let cut = box_mesh([-1.0, -1.0, -4.0], [1.0, 1.0, -0.5]);
    close(&cut, MeshRole::Solid, view, [0.0, 4.0, 0.0]);
    // From inside: a solid is all cap, of a surface the walls are seen.
    let around = box_mesh([-5.0; 3], [5.0; 3]);
    close(&around, MeshRole::Solid, view, [0.0, 100.0, 0.0]);
    close(&around, MeshRole::Sheet, view, [100.0, 0.0, 0.0]);
    // Beyond x = 2 removed: half of the front and the side. Before it: the cap
    // from the depth 2 to 4, and the other half of the front.
    let at = Point3::new(2.0, 0.0, 0.0);
    close(
        &beside,
        MeshRole::Solid,
        view.with_clip(at, Vec3::X),
        [0.6875, 0.0, 0.0],
    );
    close(
        &beside,
        MeshRole::Solid,
        view.with_clip(at, -Vec3::X),
        [0.5, 0.0, 0.375],
    );
    // A plane through the eye keeps one side of a line in the image.
    close(
        &around,
        MeshRole::Solid,
        view.with_clip(Point3::ZERO, Vec3::X),
        [0.0, 50.0, 0.0],
    );
}

/// Boxes that stand on the near plane from either side: as in a parallel view, a
/// face in it is seen where the solid is behind it, and a solid that is wholly
/// before it is gone but for that face.
#[test]
fn faces_in_the_near_plane_are_kept() {
    let view = View::perspective(plan_frame(), -1.0).expect("a view");
    let behind = box_mesh([-1.0, -1.0, -4.0], [1.0, 1.0, -1.0]);
    let before = box_mesh([-1.0, -1.0, -1.0], [1.0, 1.0, -0.5]);
    for mesh in [behind, before] {
        let mesh = [mesh];
        let parallel = areas(&solids(&mesh), View::new(plan_frame()).with_near(-1.0));
        assert_eq!(areas(&solids(&mesh), view), parallel);
    }
}
