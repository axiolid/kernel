//! Many plane sections of one mesh (#214).
//!
//! One section reads every triangle to find the few its plane meets. For the
//! requests whose frames have the same axes, as storeys or contour levels have,
//! the triangles are put in order once by their extent along the normal, and a
//! sweep over the planes gives each only the triangles whose extent it lies in.
//! Those go through the very code one request does, in the mesh's order, and
//! a triangle left out would have added nothing: it lies on one side of the
//! plane, by more than the arithmetic here can be off. So the results are those of
//! the requests asked one by one, to the last bit.

use axiolid_contracts::{ExecutionOptions, GeomResult};
use axiolid_core::{Frame3, Vec3};
use axiolid_mesh::TriMesh;
use axiolid_mesh_section_contract::{PlaneSection, SectionRequest};

use super::request::{plane_section_of, Shared};

pub(super) fn plane_sections(
    mesh: &TriMesh,
    requests: &[SectionRequest],
    options: &ExecutionOptions,
) -> Vec<GeomResult<PlaneSection>> {
    let mut shared = Shared::default();
    let mut out: Vec<Option<GeomResult<PlaneSection>>> = requests.iter().map(|_| None).collect();
    let loose = (requests.len() > 1).then(|| loose_vertices(mesh)).flatten();
    if let Some(loose) = loose {
        for group in same_axes(requests) {
            let Some(sweep) = Sweep::new(mesh, requests, &group) else {
                continue;
            };
            sweep.run(|request, near| {
                let near = Some((near, loose.as_slice()));
                let section =
                    plane_section_of(mesh, &requests[request], options, &mut shared, near);
                out[request] = Some(section);
            });
        }
    }
    out.into_iter()
        .zip(requests)
        .map(|(done, request)| {
            done.unwrap_or_else(|| plane_section_of(mesh, request, options, &mut shared, None))
        })
        .collect()
}

/// The vertices no triangle has, which a section looks at all the same. `None`
/// for a mesh whose numbers are not fit for the sweep.
fn loose_vertices(mesh: &TriMesh) -> Option<Vec<u32>> {
    let fit = |p: &Vec3| p.is_finite() && p.abs().max_element() < 1e100;
    if !mesh.positions.iter().all(fit) {
        return None;
    }
    let mut used = vec![false; mesh.positions.len()];
    for &index in &mesh.indices {
        *used.get_mut(index as usize)? = true;
    }
    let unused = used.iter().zip(0u32..).filter(|(used, _)| !**used);
    Some(unused.map(|(_, index)| index).collect())
}

/// The requests by the axes of their frames, two or more of each.
fn same_axes(requests: &[SectionRequest]) -> Vec<Vec<usize>> {
    let key = |k: &usize| {
        let Frame3 { x, y, .. } = requests[*k].frame;
        [x, y].map(|axis| axis.to_array().map(f64::to_bits))
    };
    let mut order: Vec<usize> = (0..requests.len()).collect();
    order.sort_by_key(key);
    order
        .chunk_by(|a, b| key(a) == key(b))
        .filter(|group| group.len() > 1)
        .map(<[usize]>::to_vec)
        .collect()
}

struct Sweep {
    /// The planes of the group, lowest first: the least and the greatest height a
    /// triangle that meets one may have, and the request.
    planes: Vec<(f64, f64, usize)>,
    /// The triangles by their lowest height, with their highest.
    triangles: Vec<(f64, f64, u32)>,
}

impl Sweep {
    fn new(mesh: &TriMesh, requests: &[SectionRequest], group: &[usize]) -> Option<Self> {
        let Frame3 { x, y, .. } = requests[group[0]].frame;
        let normal = x.cross(y);
        // The plane is that through the origin and one step along each axis: for
        // axes far from square or from length one, its height is not told here.
        let fair = |length: f64| (0.5..2.0).contains(&length);
        if !fair(x.length()) || !fair(y.length()) || !fair(normal.length()) {
            return None;
        }
        // Heights from a corner of the mesh, which keeps their digits far out.
        let base = *mesh.positions.first()?;
        let (mut far, mut wide) = (base.abs().max_element(), 0.0f64);
        for &p in &mesh.positions {
            far = far.max(p.abs().max_element());
            wide = wide.max((p - base).length());
        }
        let height = |p: Vec3| normal.dot(p - base);
        let mut planes = Vec::with_capacity(group.len());
        for &request in group {
            let origin = requests[request].frame.origin;
            let away = (origin - base).length();
            // The plane's three points are rounded where they lie, which tilts
            // it over the way to the mesh's farthest corner.
            let size = far.max(origin.abs().max_element()) + 1.0;
            let slack = 1e-14 * size * (wide + away + 1.0);
            if !slack.is_finite() {
                return None;
            }
            let at = height(origin);
            planes.push((at - slack, at + slack, request));
        }
        planes.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.2.cmp(&b.2)));
        let mut triangles: Vec<(f64, f64, u32)> = mesh
            .triangles()
            .zip(0u32..)
            .map(|(corners, index)| {
                let at = corners.map(|corner| height(mesh.positions[corner as usize]));
                let low = at[0].min(at[1]).min(at[2]);
                (low, at[0].max(at[1]).max(at[2]), index)
            })
            .collect();
        triangles.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.2.cmp(&b.2)));
        Some(Self { planes, triangles })
    }

    /// Calls `cut` for each plane with the triangles it may meet, ascending.
    fn run(self, mut cut: impl FnMut(usize, &[u32])) {
        // Those that reached the last plane's height, with their highest.
        let mut open: Vec<(f64, u32)> = Vec::new();
        let mut near: Vec<u32> = Vec::new();
        let mut next = 0;
        for (low, high, request) in self.planes {
            while let Some(&(lowest, highest, index)) = self.triangles.get(next) {
                if lowest > high {
                    break;
                }
                open.push((highest, index));
                next += 1;
            }
            // The planes' lower bounds only rise, so what ends below one is done.
            open.retain(|&(highest, _)| highest >= low);
            near.clear();
            near.extend(open.iter().map(|&(_, index)| index));
            near.sort_unstable();
            cut(request, &near);
        }
    }
}
