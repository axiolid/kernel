//! Provider registration, validation, fallback, and budget policy for
//! visible face regions of meshes in an orthographic view.
//!
//! The shape, topology and memory checks are those of the hidden-line
//! registry (`view_checks`). The outcome check has no geometric overlap test:
//! ring points are rounded, so only the structure of the answer is checked.

use core::cmp::Ordering;
use std::sync::Arc;

use axiolid_contracts::{BackendId, ExecutionOptions, GeomError, Operation};
use axiolid_core::Point2;
use axiolid_mesh::audit_mesh_scratch_bytes;
use axiolid_mesh_hidden_lines_contract::{
    conformance::{
        clip::ClipConformanceSuite,
        faces::{FaceConformanceFailure, FaceConformanceReport, FaceConformanceSuite},
        perspective::{
            PerspectiveConformanceFailure, PerspectiveConformanceReport,
            PerspectiveConformanceSuite,
        },
        see_through::SeeThroughConformanceSuite,
    },
    BehindSurface, FaceGroup, FaceGroups, FaceSource, HiddenLineError, HiddenLineMesh, MeshId,
    MeshRole, MeshVisibleFaces, Occlusion, RefusedMesh, TriangleOcclusion, ViewProjection,
    VisibleFaceOutcome, VisibleFaceRequest, VisibleRegion,
};

use crate::device::matches_device;
use crate::view_checks::{
    admit_audit, has_see_through, mesh_verdict, scratch_fits, see_through_triangles,
    validate_group_lengths, validate_meshes, validate_region, validate_topology, validate_view,
    SharedLimits,
};

const LABEL: &str = "visible-face";

#[derive(Debug, Clone)]
struct RegisteredVisibleFaces {
    priority: i32,
    provider: Arc<dyn MeshVisibleFaces>,
}

/// Ordered executable visible-face providers.
///
/// Only unsupported/unavailable providers permit fallback. Geometry,
/// degeneracy, budget, cancellation, and contract errors fail immediately.
/// A refusal caused by one input mesh names it
/// ([`HiddenLineError::mesh`]); a refusal of the whole request does not.
#[derive(Debug, Clone, Default)]
pub struct MeshVisibleFacesRegistry {
    providers: Vec<RegisteredVisibleFaces>,
}

impl MeshVisibleFacesRegistry {
    /// Empty registry.
    pub const fn new() -> Self {
        Self {
            providers: Vec::new(),
        }
    }

    /// Register an implementation. Higher priorities run first.
    pub fn register<P>(&mut self, priority: i32, provider: P)
    where
        P: MeshVisibleFaces + 'static,
    {
        self.register_arc(priority, Arc::new(provider));
    }

    /// Validate a provider with the shared conformance suite before registration.
    ///
    /// A provider that claims perspective views (`supports_projection`) is
    /// also run through the perspective suite, and a failure of it is
    /// reported as a `ReturnedError` of the case `perspective claim`, so a
    /// claim is never routed to unverified (ADR 0107). A provider that claims
    /// see-through triangles (`supports_occlusion`) is run through the
    /// see-through suite in the same way, as the case `see-through claim`
    /// (ADR 0111).
    pub fn register_conformant<P>(
        &mut self,
        priority: i32,
        provider: P,
    ) -> Result<(), Box<FaceConformanceReport>>
    where
        P: MeshVisibleFaces + 'static,
    {
        let mut report = FaceConformanceSuite::run(&provider);
        if provider.supports_projection(ViewProjection::Perspective) {
            let perspective = PerspectiveConformanceSuite::run_faces(&provider);
            if !perspective.is_success() {
                report.failures.push(FaceConformanceFailure::ReturnedError {
                    case: "perspective claim",
                    error: HiddenLineError::request(GeomError::InvalidInput(format!(
                        "perspective suite: {perspective}"
                    ))),
                });
            }
        }
        if provider.supports_clip() {
            let clip = ClipConformanceSuite::run_faces(&provider);
            if !clip.is_success() {
                report.failures.push(FaceConformanceFailure::ReturnedError {
                    case: "clip-plane claim",
                    error: HiddenLineError::request(GeomError::InvalidInput(format!(
                        "clip-plane suite: {clip}"
                    ))),
                });
            }
        }
        if provider.supports_occlusion(Occlusion::SeeThrough) {
            let see_through = SeeThroughConformanceSuite::run_faces(&provider);
            if !see_through.is_success() {
                report.failures.push(FaceConformanceFailure::ReturnedError {
                    case: "see-through claim",
                    error: HiddenLineError::request(GeomError::InvalidInput(format!(
                        "see-through suite: {see_through}"
                    ))),
                });
            }
        }
        if !report.is_success() {
            return Err(Box::new(report));
        }
        self.register(priority, provider);
        Ok(())
    }

    /// Validate a provider with the shared suite and the perspective suite
    /// before registration (ADR 0107); see
    /// [`MeshHiddenLinesRegistry::register_perspective_conformant`](crate::MeshHiddenLinesRegistry::register_perspective_conformant).
    pub fn register_perspective_conformant<P>(
        &mut self,
        priority: i32,
        provider: P,
    ) -> Result<(), Box<PerspectiveConformanceReport>>
    where
        P: MeshVisibleFaces + 'static,
    {
        let mut report = PerspectiveConformanceSuite::run_faces(&provider);
        report.failures.extend(
            FaceConformanceSuite::run(&provider)
                .failures
                .into_iter()
                .map(PerspectiveConformanceFailure::VisibleFacesBase),
        );
        if !report.is_success() {
            return Err(Box::new(report));
        }
        self.register(priority, provider);
        Ok(())
    }

    /// Register a shared implementation. Higher priorities run first.
    pub fn register_arc(&mut self, priority: i32, provider: Arc<dyn MeshVisibleFaces>) {
        self.providers
            .push(RegisteredVisibleFaces { priority, provider });
        self.providers
            .sort_by_key(|entry| std::cmp::Reverse(entry.priority));
    }

    /// Registered providers in dispatch order.
    pub fn providers(&self) -> impl Iterator<Item = &dyn MeshVisibleFaces> {
        self.providers.iter().map(|entry| entry.provider.as_ref())
    }

    /// The registered providers for a [`axiolid_contracts::ProviderCatalog`], in
    /// dispatch order.
    pub fn entries(&self) -> impl Iterator<Item = axiolid_contracts::ProviderEntry> + '_ {
        self.providers.iter().map(|entry| {
            axiolid_contracts::ProviderEntry::new(
                axiolid_mesh_hidden_lines_contract::FACES_CAPABILITY_ID,
                entry.provider.descriptor(),
                entry.priority,
            )
        })
    }

    /// Every input mesh that [`visible_faces`](Self::visible_faces) would
    /// refuse, in request order, without searching (#488).
    ///
    /// Runs only the per-mesh checks of `visible_faces`, through the same code:
    /// the length of its group and occlusion slices, its shape and topology, and
    /// face groups that mix see-through and opaque triangles. A mesh is listed
    /// exactly when `visible_faces` would refuse a request holding it, so a
    /// caller that leaves the listed ones out draws the rest; a provider can
    /// still refuse. A refusal of the whole request (limits, frame, memory,
    /// cancellation, an empty request, a duplicate id or a mesh without
    /// triangles) is returned as `Err`, as it is by `visible_faces`.
    pub fn audit(
        &self,
        request: &VisibleFaceRequest<'_>,
        options: &ExecutionOptions,
    ) -> Result<Vec<RefusedMesh>, HiddenLineError> {
        options.check_cancelled()?;
        validate_request(request, options)?;
        admit_audit(request.meshes, options)?;
        let mut refused = Vec::new();
        for entry in request.meshes {
            options.check_cancelled()?;
            let verdict = match mesh_verdict(entry, Some(LABEL), options)? {
                None => mixed_group(entry)?,
                refusal => refusal,
            };
            if let Some(error) = verdict {
                refused.push(RefusedMesh::new(entry.id, error));
            }
        }
        Ok(refused)
    }

    /// Validate and execute one visible-face request.
    pub fn visible_faces(
        &self,
        request: &VisibleFaceRequest<'_>,
        options: &ExecutionOptions,
    ) -> Result<VisibleFaceOutcome, HiddenLineError> {
        options.check_cancelled()?;
        validate_request_shape(request, options)?;

        let see_through = has_see_through(request.meshes);
        let mut has_matching_provider = false;
        let mut has_budgeted_provider = false;
        for entry in &self.providers {
            let descriptor = entry.provider.descriptor();
            if matches_device(options.device(), descriptor.id, descriptor.target)
                && entry.provider.supports_projection(request.view.projection)
                && request.view.clip_planes().count() <= entry.provider.max_clip_planes()
                && (!see_through || entry.provider.supports_occlusion(Occlusion::SeeThrough))
            {
                has_matching_provider = true;
                has_budgeted_provider |= scratch_fits(
                    entry.provider.scratch_requirement(),
                    request.meshes,
                    options,
                );
            }
        }
        if !has_matching_provider {
            return Err(unsupported());
        }
        if !has_budgeted_provider {
            return Err(GeomError::BudgetExceeded { resource: "memory" }.into());
        }

        // The allocating topology audit happens only after at least one provider
        // and the audit itself have been admitted by the memory budget.
        validate_topology(request.meshes, None, options)?;
        validate_uniform_groups(request.meshes)?;

        let mut last_retryable = None;
        for entry in &self.providers {
            let descriptor = entry.provider.descriptor();
            if !matches_device(options.device(), descriptor.id, descriptor.target)
                || !entry.provider.supports_projection(request.view.projection)
                || request.view.clip_planes().count() > entry.provider.max_clip_planes()
                || (see_through && !entry.provider.supports_occlusion(Occlusion::SeeThrough))
                || !scratch_fits(
                    entry.provider.scratch_requirement(),
                    request.meshes,
                    options,
                )
            {
                continue;
            }
            let result = entry.provider.visible_faces(request, options);
            if let Err(HiddenLineError { mesh: Some(id), .. }) = &result {
                if !request.meshes.iter().any(|entry| entry.id == *id) {
                    return Err(contract_violation(
                        descriptor.id,
                        "refusal names a mesh that is not in the request",
                    ));
                }
            }
            match result {
                Ok(outcome) => {
                    validate_outcome(descriptor.id, request, &outcome)?;
                    return Ok(outcome);
                }
                Err(
                    error @ HiddenLineError {
                        error: GeomError::Unsupported { .. } | GeomError::Unavailable { .. },
                        ..
                    },
                ) => {
                    last_retryable = Some(error);
                }
                Err(error) => return Err(error),
            }
        }

        Err(last_retryable.unwrap_or_else(unsupported))
    }
}

fn unsupported() -> HiddenLineError {
    GeomError::Unsupported {
        backend: BackendId::new("mesh-visible-faces-registry"),
        operation: Operation::MeshVisibleFaces,
    }
    .into()
}

fn contract_violation(backend: BackendId, detail: &str) -> HiddenLineError {
    GeomError::BackendContractViolation {
        backend,
        detail: detail.into(),
    }
    .into()
}

fn validate_request_shape(
    request: &VisibleFaceRequest<'_>,
    options: &ExecutionOptions,
) -> Result<(), HiddenLineError> {
    validate_request(request, options)?;
    validate_group_lengths(request.meshes, LABEL)
}

/// The checks of the request as a whole, none of which blames one mesh for its
/// contents.
fn validate_request(
    request: &VisibleFaceRequest<'_>,
    options: &ExecutionOptions,
) -> Result<(), HiddenLineError> {
    let limits = request.limits;
    validate_meshes(
        request.meshes,
        &SharedLimits {
            label: LABEL,
            max_meshes: limits.max_meshes,
            max_source_vertices: limits.max_source_vertices,
            max_source_triangles: limits.max_source_triangles,
            meshes_resource: "visible-face meshes",
            vertices_resource: "visible-face source vertices",
            triangles_resource: "visible-face source triangles",
        },
    )?;
    validate_view(&request.view, options.tolerance().angular(), LABEL)?;
    validate_region(request.region, LABEL)
}

/// Bytes per triangle of the pairs `validate_uniform_groups` sorts.
const UNIFORM_PAIR_BYTES: usize = std::mem::size_of::<(FaceGroup, bool)>();

// The pairs of one mesh stay within the audit scratch of that mesh, which the
// memory budget has admitted before the check runs (`scratch_fits` takes the
// largest mesh's audit as the audit peak, and the two phases are sequential).
// Comparing one triangle is enough only because `audit_mesh_scratch_bytes` is
// linear in the triangle count with no constant term; if it ever gains one,
// compare per mesh instead.
const _: () = assert!(matches!(
    audit_mesh_scratch_bytes(1),
    Some(bytes) if bytes >= UNIFORM_PAIR_BYTES
));

/// Every face group of a mesh with see-through triangles must be all opaque
/// or all see-through (ADR 0111), so a region's source says whether it
/// occludes. `Planar` groups cannot mix: the provider derives them per
/// occlusion. `Single` needs no scratch; `PerTriangle` sorts one
/// `(group, see-through)` pair per triangle of one mesh at a time, within the
/// audit scratch already admitted (see `UNIFORM_PAIR_BYTES`).
fn validate_uniform_groups(meshes: &[HiddenLineMesh<'_>]) -> Result<(), HiddenLineError> {
    for entry in meshes {
        if let Some(error) = mixed_group(entry)? {
            return Err(HiddenLineError::mesh(entry.id, error));
        }
    }
    Ok(())
}

/// The first face group of `entry` that mixes see-through and opaque
/// triangles, as a refusal, or `None` when each is all of one kind.
fn mixed_group(entry: &HiddenLineMesh<'_>) -> Result<Option<GeomError>, HiddenLineError> {
    let mixed = |group: FaceGroup| {
        Some(GeomError::InvalidInput(format!(
            "face group {} mixes see-through and opaque triangles",
            group.0
        )))
    };
    let TriangleOcclusion::PerTriangle(flags) = entry.occlusion else {
        return Ok(None);
    };
    if !entry.occlusion.has_see_through() {
        return Ok(None);
    }
    Ok(match entry.groups {
        FaceGroups::Single if flags.contains(&Occlusion::Opaque) => mixed(FaceGroup(0)),
        FaceGroups::PerTriangle(_) => {
            let mut pairs = Vec::new();
            pairs
                .try_reserve_exact(flags.len())
                .map_err(|_| GeomError::BudgetExceeded { resource: "memory" })?;
            pairs.extend(flags.iter().enumerate().map(|(triangle, &flag)| {
                (entry.groups.of(triangle), flag == Occlusion::SeeThrough)
            }));
            pairs.sort_unstable();
            pairs.dedup();
            pairs
                .windows(2)
                .find(|pair| pair[0].0 == pair[1].0)
                .and_then(|pair| mixed(pair[0].0))
        }
        _ => None,
    })
}

fn point_order(a: &Point2, b: &Point2) -> Ordering {
    a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y))
}

fn sequence_order(a: &[Point2], b: &[Point2]) -> Ordering {
    a.iter()
        .zip(b)
        .map(|(p, q)| point_order(p, q))
        .find(|o| o.is_ne())
        .unwrap_or_else(|| a.len().cmp(&b.len()))
}

/// The request position of `mesh`; the outcome check has already found it.
fn position_of(request: &VisibleFaceRequest<'_>, mesh: MeshId) -> Option<usize> {
    request.meshes.iter().position(|entry| entry.id == mesh)
}

/// The order of two `behind` lists: entry by entry by layer, the mesh's
/// position in the request and source, then by length.
fn behind_order(
    request: &VisibleFaceRequest<'_>,
    a: &[BehindSurface],
    b: &[BehindSurface],
) -> Ordering {
    let key = |entry: &BehindSurface| (entry.layer, position_of(request, entry.mesh), entry.source);
    a.iter()
        .zip(b)
        .map(|(x, y)| key(x).cmp(&key(y)))
        .find(|o| o.is_ne())
        .unwrap_or_else(|| a.len().cmp(&b.len()))
}

fn is_cap(source: FaceSource) -> bool {
    !matches!(source, FaceSource::Group(_))
}

/// Whether the view has the plane that would leave the cap `source` of `mesh`.
fn may_cap(
    request: &VisibleFaceRequest<'_>,
    mesh: &HiddenLineMesh<'_>,
    source: FaceSource,
) -> bool {
    let plane = match source {
        FaceSource::ClipCap => request.view.clip.is_some(),
        FaceSource::FurtherClipCap(plane) => {
            plane > 0 && (plane as usize) < request.view.clip_planes().count()
        }
        _ => request.view.near.is_some(),
    };
    plane && mesh.role == MeshRole::Solid
}

/// Why the `behind` list of `region` breaks the stack rules of ADR 0111, or
/// `None`. The registry checks the structure only: what is behind a region
/// depends on the geometry.
fn behind_fault(
    request: &VisibleFaceRequest<'_>,
    region: &VisibleRegion,
    entry: &HiddenLineMesh<'_>,
) -> Option<&'static str> {
    let last = region.behind.last()?;
    // A group is all opaque or all see-through, so one of its triangles says
    // which.
    let opaque_group = match (entry.occlusion, region.triangles.first()) {
        (TriangleOcclusion::PerTriangle(flags), Some(&t)) => {
            flags.get(t as usize) != Some(&Occlusion::SeeThrough)
        }
        _ => false,
    };
    if is_cap(region.source) || !entry.occlusion.has_see_through() || opaque_group {
        return Some("an opaque region lists surfaces behind it");
    }
    let mut previous: Option<(u32, usize, FaceSource)> = None;
    for surface in &region.behind {
        let Some(position) = position_of(request, surface.mesh) else {
            return Some("a surface behind a region names a mesh that is not in the request");
        };
        let mesh = &request.meshes[position];
        let key = (surface.layer, position, surface.source);
        let in_order = match previous {
            None => surface.layer <= 1,
            Some((layer, ..)) if surface.layer == layer => previous < Some(key),
            Some((layer, ..)) => surface.layer == layer + 1,
        };
        if !in_order {
            return Some("surfaces behind a region are not ordered by layer, mesh and source");
        }
        if surface.layer == 0 && (surface.mesh, surface.source) == (region.mesh, region.source) {
            return Some("a region lists its own source behind it");
        }
        // What occludes ends the stack: a cap, or a mesh with no see-through
        // triangle, lies in the last layer only.
        let occludes = is_cap(surface.source) || !mesh.occlusion.has_see_through();
        if occludes && surface.layer != last.layer {
            return Some("an occluding surface behind a region is not in the last layer");
        }
        if is_cap(surface.source) && !may_cap(request, mesh, surface.source) {
            return Some("a cap behind a region of a mesh that is not a solid cut by its plane");
        }
        previous = Some(key);
    }
    None
}

fn validate_outcome(
    backend: BackendId,
    request: &VisibleFaceRequest<'_>,
    outcome: &VisibleFaceOutcome,
) -> Result<(), HiddenLineError> {
    let violation = |detail: &str| contract_violation(backend, detail);
    let limits = request.limits;
    if outcome.view != request.view {
        return Err(violation("provider changed the requested view"));
    }
    if outcome.regions.len() > limits.max_regions {
        return Err(GeomError::BudgetExceeded {
            resource: "visible-face regions",
        }
        .into());
    }
    let mut vertices = 0usize;
    let mut caps = 0usize;
    let mut behind = 0usize;
    let mut previous: Option<(usize, FaceSource, &[Point2], &[BehindSurface])> = None;
    for region in &outcome.regions {
        let Some(position) = request
            .meshes
            .iter()
            .position(|entry| entry.id == region.mesh)
        else {
            return Err(violation("region names a mesh that is not in the request"));
        };
        let entry: &HiddenLineMesh<'_> = &request.meshes[position];
        for ring in std::iter::once(&region.outer).chain(&region.holes) {
            if ring.len() < 3 {
                return Err(violation("region ring has fewer than three points"));
            }
            if ring.iter().any(|p| !p.is_finite()) {
                return Err(violation("region ring contains a non-finite point"));
            }
            if ring
                .iter()
                .zip(ring.iter().cycle().skip(1))
                .any(|(a, b)| a == b)
            {
                return Err(violation("region ring repeats a point in a row"));
            }
            vertices = vertices.saturating_add(ring.len());
        }
        let count = entry.mesh.triangle_count();
        if region.triangles.windows(2).any(|w| w[0] >= w[1]) {
            return Err(violation("region triangles are not strictly ascending"));
        }
        if region.triangles.iter().any(|&t| t as usize >= count) {
            return Err(violation("region triangle is not in its mesh"));
        }
        match region.source {
            FaceSource::Group(group) => {
                // A planar group depends on the geometry, which the registry
                // does not recompute: it checks the structure only. The id
                // is the smallest triangle of the group, so it is a triangle
                // of the mesh and no later than any triangle it lists.
                let outside = if entry.groups == FaceGroups::Planar {
                    group.0 as usize >= count || region.triangles.iter().any(|&t| group.0 > t)
                } else {
                    region
                        .triangles
                        .iter()
                        .any(|&t| entry.groups.of(t as usize) != group)
                };
                if outside {
                    return Err(violation("region triangle is not in the region's group"));
                }
            }
            FaceSource::Cap | FaceSource::ClipCap | FaceSource::FurtherClipCap(_) => {
                if !may_cap(request, entry, region.source) {
                    return Err(violation(
                        "cap region of a mesh that is not a solid cut by its plane",
                    ));
                }
                if !region.triangles.is_empty() {
                    return Err(violation("cap region lists triangles"));
                }
                caps += 1;
            }
            _ => return Err(violation("region has an unknown face source")),
        }
        behind_fault(request, region, entry).map_or(Ok(()), |detail| Err(violation(detail)))?;
        behind = behind.saturating_add(region.behind.len());
        if behind > limits.max_behind_surfaces {
            return Err(GeomError::BudgetExceeded {
                resource: "visible-face behind surfaces",
            }
            .into());
        }
        if let Some((last_position, last_source, last_outer, last_behind)) = previous {
            let order = last_position
                .cmp(&position)
                .then(last_source.cmp(&region.source))
                .then_with(|| sequence_order(last_outer, &region.outer));
            // Regions equal in all of that differ in what lies behind them.
            let order = order.then_with(|| behind_order(request, last_behind, &region.behind));
            if order.is_ge() {
                return Err(violation(
                    "regions are not ordered by mesh, source and outer ring",
                ));
            }
        }
        previous = Some((position, region.source, &region.outer, &region.behind));
    }
    if vertices > limits.max_region_vertices {
        return Err(GeomError::BudgetExceeded {
            resource: "visible-face region vertices",
        }
        .into());
    }
    let evidence = &outcome.evidence;
    if evidence.candidate_pairs > limits.max_candidate_pairs {
        return Err(GeomError::BudgetExceeded {
            resource: "visible-face candidate pairs",
        }
        .into());
    }
    let triangles = request
        .meshes
        .iter()
        .try_fold(0usize, |t, m| t.checked_add(m.mesh.triangle_count()));
    if !evidence.is_derived_from_input_mesh()
        || evidence.source_meshes != request.meshes.len()
        || Some(evidence.source_triangles) != triangles
        || evidence.regions != outcome.regions.len()
        || evidence.cap_regions != caps
        || evidence.behind_surfaces != behind
        || evidence.see_through_triangles != see_through_triangles(request.meshes)
    {
        return Err(violation(
            "visible-face evidence does not match input/output counts",
        ));
    }
    Ok(())
}
