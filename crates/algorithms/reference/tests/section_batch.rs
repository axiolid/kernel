//! A batch of sections answers what its requests do one by one (#214).

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use axiolid_contracts::{
    capability_ids, Backend, BackendDescriptor, BackendId, CancellationToken, ExecutionOptions,
    ExecutionTarget, GeomError, GeomResult, Operation, ProviderCatalog,
};
use axiolid_core::{Frame3, Point3, Tolerance, Vec3};
use axiolid_dispatch::MeshPlaneSectionRegistry;
use axiolid_mesh::TriMesh;
use axiolid_mesh_section_contract::{
    CutRegionLimits, MeshPlaneSection, PlaneSection, RegionLimits, SectionLimits, SectionOutcome,
    SectionRequest, SectionRole,
};
use axiolid_reference::ScalarSection;

struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn within(&mut self, reach: f64) -> f64 {
        (2.0 * self.next() - 1.0) * reach
    }
}

fn frame(origin: Point3, normal: Vec3) -> Frame3 {
    let z = normal.normalize();
    let x = z.any_orthonormal_vector();
    Frame3 {
        origin,
        x,
        y: z.cross(x),
        z,
    }
}

/// A bumpy ground of `n` by `n` cells, its heights whole tenths, with a hole.
fn ground(n: u32, rng: &mut Lcg) -> TriMesh {
    let side = n + 1;
    let positions = (0..side * side)
        .map(|k| {
            let height = (rng.within(8.0)).round() / 10.0;
            Point3::new(f64::from(k % side), f64::from(k / side), height)
        })
        .collect();
    let cells = (0..n * n).filter(|k| k % 17 != 5);
    let corners = |k: u32| {
        let at = k / n * side + k % n;
        [at, at + 1, at + side + 1, at, at + side + 1, at + side]
    };
    TriMesh::new(positions, cells.flat_map(corners).collect())
}

/// Boxes apart from each other, standing on whole heights.
fn boxes(count: u32, rng: &mut Lcg) -> TriMesh {
    let (mut positions, mut indices) = (Vec::new(), Vec::new());
    for k in 0..count {
        let first = 8 * k;
        let base = Point3::new(
            3.0 * f64::from(k % 5),
            3.0 * f64::from(k / 5),
            rng.within(3.0).round(),
        );
        let size = Vec3::new(
            1.0 + rng.next(),
            1.0 + rng.next(),
            1.0 + (3.0 * rng.next()).floor(),
        );
        for (x, y, z) in [
            (0, 0, 0),
            (1, 0, 0),
            (1, 1, 0),
            (0, 1, 0),
            (0, 0, 1),
            (1, 0, 1),
            (1, 1, 1),
            (0, 1, 1),
        ] {
            let corner = Vec3::new(f64::from(x), f64::from(y), f64::from(z));
            positions.push(base + corner * size);
        }
        let faces = [
            0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4, 1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7,
            6, 3, 0, 4, 3, 4, 7,
        ];
        indices.extend(faces.map(|index| index + first));
    }
    TriMesh::new(positions, indices)
}

fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::new(1e-9, 1e-9).unwrap())
}

fn request(frame: Frame3, role: SectionRole) -> SectionRequest {
    let limits = SectionLimits::new(1 << 20, 1 << 20, 1 << 20, 1 << 16);
    SectionRequest::new(frame, limits, RegionLimits::new(1 << 16, 1 << 20, 1 << 24)).with_role(role)
}

/// Levels through what the meshes hold on whole heights and between, planes of
/// other directions, and requests that are refused.
fn requests(role: SectionRole, move_by: Vec3, rng: &mut Lcg) -> Vec<SectionRequest> {
    let cut = CutRegionLimits::new(1 << 12, 1 << 20, 1 << 24);
    let mut out = Vec::new();
    for k in 0..24 {
        let height = if k % 3 == 0 {
            f64::from(k / 3) - 3.0
        } else {
            rng.within(4.0)
        };
        let at = Point3::new(rng.within(5.0), rng.within(5.0), height) + move_by;
        let up = Frame3 {
            origin: at,
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        };
        let mut one = request(up, role);
        if k % 2 == 0 && (role == SectionRole::Solid || k == 10) {
            one = one.with_cut_regions(cut);
        }
        if k == 7 {
            one.limits.max_output_vertices = 2;
        }
        out.push(one);
    }
    for _ in 0..3 {
        let normal = Vec3::new(rng.within(1.0), rng.within(1.0), rng.within(1.0));
        for _ in 0..4 {
            let at = Point3::new(6.0 * rng.next(), 6.0 * rng.next(), rng.within(1.0));
            out.push(request(frame(at + move_by, normal), role));
        }
    }
    out
}

fn text(section: &GeomResult<PlaneSection>) -> String {
    // Every bit of a number shows in its shortest form that reads back.
    format!("{section:?}")
}

#[test]
fn a_batch_answers_as_its_requests_do() {
    let mut rng = Lcg(214);
    let mut registry = MeshPlaneSectionRegistry::new();
    registry
        .register_request_conformant(0, ScalarSection::new())
        .unwrap();
    let (mut answered, mut met, mut refused) = (0, 0, 0);
    for round in 0..12 {
        for role in [SectionRole::Solid, SectionRole::Sheet] {
            let mut mesh = match role {
                SectionRole::Solid => boxes(23, &mut rng),
                _ => ground(14, &mut rng),
            };
            // Out to where a coordinate keeps a few micrometres.
            let move_by = [Vec3::ZERO, Vec3::new(5e6, -3e6, 100.0), Vec3::splat(3e10)][round % 3];
            for p in &mut mesh.positions {
                *p += move_by;
            }
            if round % 4 == 3 {
                // One that no triangle has.
                mesh.positions.push(Point3::new(0.0, 0.0, 1.0) + move_by);
            }
            let requests = requests(role, move_by, &mut rng);
            let batch = ScalarSection::new().section_batch(&mesh, &requests, &options());
            let dispatched = registry.section_batch(&mesh, &requests, &options());
            assert_eq!(
                (batch.len(), dispatched.len()),
                (requests.len(), requests.len())
            );
            for (k, request) in requests.iter().enumerate() {
                let alone = ScalarSection::new().section_request(&mesh, request, &options());
                assert_eq!(text(&batch[k]), text(&alone), "{round} {role:?} {k}");
                let by_registry = registry.section_request(&mesh, request, &options());
                assert_eq!(
                    text(&dispatched[k]),
                    text(&by_registry),
                    "{round} {role:?} {k}"
                );
                match alone {
                    Ok(section) => {
                        answered += 1;
                        met += usize::from(!section.chains.is_empty());
                    }
                    Err(_) => refused += 1,
                }
            }
        }
    }
    assert!(
        answered > 400 && met > 250 && refused > 20,
        "{answered} {met} {refused}"
    );
}

/// Answers level planes only, and counts the calls it gets.
#[derive(Debug)]
struct LevelOnly {
    calls: Arc<AtomicUsize>,
    /// Answers one request fewer than asked.
    short: bool,
}

impl Backend for LevelOnly {
    fn descriptor(&self) -> BackendDescriptor {
        BackendDescriptor::new(BackendId::new("level-only"), ExecutionTarget::PortableCpu)
    }
}

impl MeshPlaneSection for LevelOnly {
    fn section(
        &self,
        mesh: &TriMesh,
        frame: Frame3,
        limits: SectionLimits,
        options: &ExecutionOptions,
    ) -> GeomResult<SectionOutcome> {
        ScalarSection::new().section(mesh, frame, limits, options)
    }

    fn section_request(
        &self,
        mesh: &TriMesh,
        request: &SectionRequest,
        options: &ExecutionOptions,
    ) -> GeomResult<PlaneSection> {
        if request.frame.x != Vec3::X {
            return Err(GeomError::Unsupported {
                backend: self.descriptor().id,
                operation: Operation::MeshPlaneSection,
            });
        }
        ScalarSection::new().section_request(mesh, request, options)
    }

    fn section_batch(
        &self,
        mesh: &TriMesh,
        requests: &[SectionRequest],
        options: &ExecutionOptions,
    ) -> Vec<GeomResult<PlaneSection>> {
        self.calls.fetch_add(1, Ordering::Relaxed);
        requests
            .iter()
            .skip(usize::from(self.short))
            .map(|request| self.section_request(mesh, request, options))
            .collect()
    }
}

#[test]
fn what_a_provider_does_not_support_goes_to_the_next() {
    let mut rng = Lcg(2);
    let mesh = boxes(9, &mut rng);
    let requests = requests(SectionRole::Solid, Vec3::ZERO, &mut rng);
    let calls = Arc::new(AtomicUsize::new(0));
    let level = |short| LevelOnly {
        calls: calls.clone(),
        short,
    };
    let mut registry = MeshPlaneSectionRegistry::new();
    registry.register(5, level(false));
    let alone = registry.section_batch(&mesh, &requests, &options());
    let unsupported =
        |a: &GeomResult<PlaneSection>| matches!(a, Err(GeomError::Unsupported { .. }));
    assert_eq!(alone.iter().filter(|a| unsupported(a)).count(), 12);
    registry.register(1, ScalarSection::new());
    let both = registry.section_batch(&mesh, &requests, &options());
    assert_eq!(calls.load(Ordering::Relaxed), 2);
    assert!(!both.iter().any(unsupported));
    for (request, section) in requests.iter().zip(&both) {
        let one = registry.section_request(&mesh, request, &options());
        assert_eq!(text(section), text(&one));
    }
    // One that answers too few is named, for every request.
    let mut broken = MeshPlaneSectionRegistry::new();
    broken.register(5, level(true));
    broken.register(1, ScalarSection::new());
    let violated =
        |a: &GeomResult<PlaneSection>| matches!(a, Err(GeomError::BackendContractViolation { .. }));
    let answers = broken.section_batch(&mesh, &requests, &options());
    assert!(answers.len() == requests.len() && answers.iter().all(violated));
}

#[test]
fn an_open_solid_a_small_budget_and_a_cancelled_call_refuse_each_request() {
    let mut rng = Lcg(3);
    let mut mesh = boxes(4, &mut rng);
    let requests = requests(SectionRole::Solid, Vec3::ZERO, &mut rng);
    let mut registry = MeshPlaneSectionRegistry::new();
    let none = registry.section_batch(&mesh, &requests, &options());
    assert!(none
        .iter()
        .all(|a| matches!(a, Err(GeomError::Unsupported { .. }))));
    registry.register(0, ScalarSection::new());
    let token = CancellationToken::new();
    token.cancel();
    let small = options().with_memory_budget(64);
    for options in [options().with_cancellation(token), small, options()] {
        mesh.indices.truncate(mesh.indices.len() - 3);
        let batch = registry.section_batch(&mesh, &requests, &options);
        assert_eq!(batch.len(), requests.len());
        for (request, section) in requests.iter().zip(&batch) {
            assert!(section.is_err());
            let one = registry.section_request(&mesh, request, &options);
            assert_eq!(text(section), text(&one));
        }
    }
    assert!(registry.section_batch(&mesh, &[], &options()).is_empty());
}

#[test]
fn a_catalog_lists_the_providers_of_every_registry() {
    let mut sections = MeshPlaneSectionRegistry::new();
    sections.register(1, ScalarSection::new());
    sections.register(
        7,
        LevelOnly {
            calls: Arc::default(),
            short: false,
        },
    );
    let mut catalog = ProviderCatalog::default();
    assert_eq!(catalog.capabilities().count(), 0);
    catalog.extend(sections.entries());
    let names: Vec<String> = catalog
        .providing(capability_ids::MESH_SECTION)
        .map(|entry| format!("{} {}", entry.descriptor.id, entry.priority))
        .collect();
    assert_eq!(names, ["level-only 7", "scalar-section 1"]);
    assert_eq!(catalog.providing(capability_ids::MESH_BOOLEAN).count(), 0);
    let all: Vec<_> = catalog.capabilities().collect();
    assert_eq!(all, [capability_ids::MESH_SECTION]);
    assert_eq!(catalog.entries().len(), 2);
}

/// Asserts that provider and registry answer the batch as they do its requests, and
/// returns how many are refused by the provider and by the registry.
fn agree(mesh: &TriMesh, requests: &[SectionRequest]) -> [usize; 2] {
    let mut registry = MeshPlaneSectionRegistry::new();
    registry.register(0, ScalarSection::new());
    let batch = ScalarSection::new().section_batch(mesh, requests, &options());
    let dispatched = registry.section_batch(mesh, requests, &options());
    for (k, request) in requests.iter().enumerate() {
        let alone = ScalarSection::new().section_request(mesh, request, &options());
        assert_eq!(text(&batch[k]), text(&alone), "{k}");
        let alone = registry.section_request(mesh, request, &options());
        assert_eq!(text(&dispatched[k]), text(&alone), "{k}");
    }
    [batch, dispatched].map(|answers| answers.iter().filter(|a| a.is_err()).count())
}

#[test]
fn planes_through_the_meshs_own_corners_agree() {
    // Leaning planes through corners far out: whether a corner lies above or below
    // is in the last places, where a height by plain arithmetic may err.
    let mut rng = Lcg(77);
    let mut refused = 0;
    for move_by in [
        Vec3::ZERO,
        Vec3::new(5e6, -3e6, 100.0),
        Vec3::new(4e8, 7e8, 0.0),
    ] {
        for _ in 0..6 {
            let mut mesh = ground(12, &mut rng);
            for p in &mut mesh.positions {
                *p += move_by;
            }
            let normal = Vec3::new(rng.within(1.0), rng.within(1.0), rng.within(1.0));
            let corners = mesh.positions.iter().step_by(5);
            let requests: Vec<SectionRequest> = corners
                .map(|&corner| request(frame(corner, normal), SectionRole::Sheet))
                .collect();
            refused += agree(&mesh, &requests)[0];
        }
    }
    assert!(refused < 300, "{refused}");
}

#[test]
fn a_batch_of_both_roles_reads_an_open_mesh_as_each_does() {
    let mesh = ground(9, &mut Lcg(4));
    let level = |k: usize| {
        let origin = Point3::new(0.0, 0.0, 0.05 + 0.1 * (k / 2) as f64);
        let role = [SectionRole::Sheet, SectionRole::Solid][k % 2];
        let mut one = request(frame(origin, Vec3::Z), role);
        // With a face in it, where a solid's section looks at no boundary.
        one.frame.origin.z -= 0.35;
        one
    };
    let requests: Vec<SectionRequest> = (0..12).map(level).collect();
    let [_, by_registry] = agree(&mesh, &requests);
    // The registry refuses an open solid; the sheets it answers.
    assert_eq!(by_registry, 6);
}

#[test]
fn a_vertex_no_triangle_has_refuses_a_batch_as_it_does_one() {
    // A point so near a leaning plane that its distance is lost while its side is
    // not: a section is refused for it, whether or not a triangle has it.
    let mut rng = Lcg(12);
    let mut refused = 0;
    for _ in 0..40 {
        let mut mesh = ground(3, &mut rng);
        let normal = Vec3::new(rng.within(1.0), rng.within(1.0), 1.0);
        let of = |x: f64| frame(Point3::new(x, 0.5, 0.0), normal);
        let z = of(1.0).z;
        mesh.positions
            .push(of(1.0).origin + Vec3::new(z.y, -z.x, 0.0));
        let requests = [1.0, 2.0, 2.5].map(|x| request(of(x), SectionRole::Sheet));
        refused += agree(&mesh, &requests)[0];
    }
    assert!(refused > 0, "no point is that near");
}

#[test]
fn a_mesh_lying_in_a_leaning_plane_to_rounding_agrees() {
    // Every corner is off the plane by the last places of its own coordinates, and the
    // plane by those of the three points it goes through.
    let mut rng = Lcg(9);
    let (mut met, mut total) = (0, 0);
    for round in 0..30 {
        let far = [10.0, 5e6, 4e8][round % 3];
        let at = Point3::new(rng.within(far), rng.within(far), rng.within(far));
        let normal = Vec3::new(rng.within(1.0), rng.within(1.0), rng.within(1.0));
        let plane = frame(at, normal);
        let flat = ground(6, &mut rng);
        let on = |p: &Point3| at + plane.x * (30.0 * p.x - 90.0) + plane.y * (30.0 * p.y - 90.0);
        let mesh = TriMesh::new(flat.positions.iter().map(on).collect(), flat.indices);
        // The plane, and those through corners, which all but coincide with it.
        let origins = std::iter::once(at).chain(mesh.positions.iter().step_by(6).copied());
        let requests: Vec<SectionRequest> = origins
            .map(|origin| request(Frame3 { origin, ..plane }, SectionRole::Sheet))
            .collect();
        agree(&mesh, &requests);
        let batch = ScalarSection::new().section_batch(&mesh, &requests, &options());
        total += batch.len();
        met += batch
            .iter()
            .flatten()
            .filter(|s| !s.chains.is_empty())
            .count();
    }
    assert!(2 * met > total, "{met} of {total} cut the mesh");
}
