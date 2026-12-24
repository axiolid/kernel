//! Mending exact B-reps: sewing loose faces, uniting what is split for nothing, and dropping edges too
//! short to be any (#137, ADR 0121).
//!
//! Nothing is fitted and no surface moves. Sewing makes edges within the tolerance of each other one, the
//! first of them; what it moved by at most is told. Uniting takes away only edges between faces of one
//! surface and corners along one curve, so the solid is the same point set after it.

use std::collections::HashMap;

use axiolid_brep::{ExactBRep, ExactBRepBuilder, FaceName};
use axiolid_core::{Interval, Point2, Point3, Scalar, Tolerance};
use axiolid_curve::{Curve2, Curve3, Line3};
use axiolid_evaluate::curve::{evaluate2, locate3};
use axiolid_evaluate::evaluate3;
use axiolid_evaluate::surface::evaluate as on_surface;
use axiolid_surface::Surface;
use axiolid_topology::{Edge, EdgeUse, Face, FaceBound, Loop, Orientation, Shell, Solid, Vertex};

use crate::form::FormError;
use crate::section::SectionEdge;
use crate::split::pcurve_on;
use crate::support::{periods, same_support};
use crate::{report, BooleanError};

/// Faces sewn together.
#[derive(Debug, Clone)]
pub struct Sewn {
    /// The result: a solid for each shell that closed, and the open shells as sheets.
    pub body: ExactBRep,
    /// How many edges have a face on one side only.
    pub free: usize,
    /// How far at most a point of an edge or a corner was moved to make two one.
    pub gap: Scalar,
}

/// Sew faces along their free edges.
///
/// Corners within the tolerance of each other become one, an edge that others meet between its ends is
/// divided there, and free edges that then run alike within the tolerance become one. Faces turned the
/// other way than their neighbours are turned round, and a closed shell that encloses less than nothing
/// is turned out. Edges shorter than the tolerance are dropped, and faces that are then between two
/// edges running alike: a bevel narrower than the tolerance is the edge again.
///
/// ```
/// use axiolid_brep_boolean::mend::{loose, sew};
/// use axiolid_construct::extrude::extrude_profile_exact;
/// use axiolid_core::{Tolerance, Vec3};
/// use axiolid_profile::{CircleProfile, Profile};
///
/// let round = Profile::Circle(CircleProfile { radius: 1.0, thickness: None });
/// let pin = extrude_profile_exact(&round, Vec3::Z, 3.0, Tolerance::METRE)?;
/// // Taken apart into its faces, and put together again.
/// let sewn = sew(&loose(&pin)?, Tolerance::METRE)?;
/// assert_eq!((sewn.free, sewn.body.topology().solids().len()), (0, 1));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`FormError::Boolean`] with [`BooleanError::NearCoincidence`] where corners lie within the tolerance
/// of each other in a chain longer than it; [`FormError::Invalid`] where more than two free edges run
/// alike or faces cannot all be turned one way; and geometry that cannot be evaluated.
pub fn sew(sheets: &[ExactBRep], tolerance: Tolerance) -> Result<Sewn, FormError> {
    let mut parts = Parts::default();
    for sheet in sheets {
        parts.read(sheet)?;
    }
    let eps = tolerance.linear();
    let mut gap = parts.weld(eps)?;
    parts.drop_short(eps)?;
    parts.drop_slivers(eps)?;
    parts.divide(eps)?;
    gap = gap.max(parts.join(eps)?);
    parts.turn_alike()?;
    parts.enclose(tolerance)?;
    let free = parts.uses().iter().filter(|u| u.len() == 1).count();
    Ok(Sewn {
        body: parts.written()?,
        free,
        gap,
    })
}

/// Each face of a B-rep as a sheet by itself.
///
/// # Errors
///
/// [`FormError::Boolean`] for a B-rep with handles that lead nowhere.
pub fn loose(body: &ExactBRep) -> Result<Vec<ExactBRep>, FormError> {
    let mut all = Parts::default();
    all.read(body)?;
    let one = |face: &Patch| {
        let shells = vec![vec![0]];
        Parts {
            corners: all.corners.clone(),
            rims: all.rims.clone(),
            patches: vec![face.clone()],
            shells,
            solids: Vec::new(),
        }
        .written()
    };
    all.patches.iter().map(one).collect()
}

/// Make one face of faces that go on in each other on one surface, and one edge of edges that go on in
/// each other on one curve.
///
/// Booleans and importers leave such faces and edges. A face that would go all the way round a cylinder,
/// cone, ball or torus keeps the edge it has there, for a seam, and so do faces that would touch
/// themselves in a corner.
///
/// # Errors
///
/// [`FormError::Boolean`] for geometry that cannot be evaluated.
pub fn unify(body: &ExactBRep, tolerance: Tolerance) -> Result<ExactBRep, FormError> {
    let mut parts = Parts::default();
    parts.read(body)?;
    parts.unite_faces(tolerance)?;
    parts.unite_edges(tolerance)?;
    parts.written()
}

/// One use of an edge by a face, the way the loop runs.
#[derive(Debug, Clone)]
struct Along {
    rim: usize,
    forward: bool,
    pcurve: Curve2,
    span: Interval,
}

#[derive(Debug, Clone)]
struct Rim {
    curve: Curve3,
    span: Interval,
    ends: [usize; 2],
}

impl Rim {
    fn at(&self, part: Scalar) -> Result<Point3, BooleanError> {
        let t = self.span.start + (self.span.end - self.span.start) * part;
        evaluate3(&self.curve, t).map_err(|_| BooleanError::Evaluation)
    }
}

#[derive(Debug, Clone)]
struct Patch {
    surface: Surface,
    orientation: Orientation,
    /// The outer loop first.
    loops: Vec<Vec<Along>>,
    name: Option<FaceName>,
}

/// A B-rep to be changed: corners, edges and faces by number, and which faces make a shell.
#[derive(Debug, Clone, Default)]
struct Parts {
    corners: Vec<Point3>,
    rims: Vec<Rim>,
    patches: Vec<Patch>,
    shells: Vec<Vec<usize>>,
    /// The shells of each solid, the outer one first.
    solids: Vec<Vec<usize>>,
}

fn other(way: Orientation) -> Orientation {
    match way {
        Orientation::Forward => Orientation::Reversed,
        Orientation::Reversed => Orientation::Forward,
    }
}

impl Patch {
    /// The face facing the other way. The flag says so alone: loops turned too would undo it.
    fn turn(&mut self) {
        self.orientation = other(self.orientation);
    }

    /// Whether an edge is used forward seen from outside.
    fn uses_forward(&self, along: &Along) -> bool {
        along.forward == (self.orientation == Orientation::Forward)
    }

    /// The same face, facing as it does, written with its loops the other way round.
    fn rewrite(&mut self) {
        self.turn();
        self.loops.iter_mut().for_each(|ring| turn_loop(ring));
    }
}

/// A loop the other way round.
fn turn_loop(ring: &mut [Along]) {
    ring.reverse();
    for along in ring {
        along.forward = !along.forward;
        along.span = Interval::new(along.span.end, along.span.start);
    }
}

impl Parts {
    fn read(&mut self, body: &ExactBRep) -> Result<(), FormError> {
        let lost = || BooleanError::DanglingReference;
        let topology = body.topology();
        let (corners, rims) = (self.corners.len(), self.rims.len());
        let (patches, shells) = (self.patches.len(), self.shells.len());
        self.corners
            .extend(topology.vertices().iter().map(|v| v.position));
        for (k, edge) in topology.edges().iter().enumerate() {
            let ends = [edge.start, edge.end].map(|v| corners + v.index());
            let id = topology.edge_id_at(k).ok_or_else(lost)?;
            let (curve, span) = match edge.curve.and_then(|c| body.curves3().get(c.index())) {
                Some(curve) => (curve.clone(), body.edge_interval(id).ok_or_else(lost)?),
                None => {
                    let [from, to] = ends.map(|v| self.corners[v]);
                    (
                        Curve3::Line(Line3 {
                            origin: from,
                            direction: to - from,
                        }),
                        Interval::new(0.0, 1.0),
                    )
                }
            };
            self.rims.push(Rim { curve, span, ends });
        }
        // A shell may use a face from its other side: here every face is as it is used.
        let mut sense = vec![Orientation::Forward; topology.faces().len()];
        for shell in topology.shells() {
            for &(face, way) in &shell.faces {
                sense[face.index()] = way;
            }
            self.shells.push(
                shell
                    .faces
                    .iter()
                    .map(|(f, _)| patches + f.index())
                    .collect(),
            );
        }
        for solid in topology.solids() {
            let all = std::iter::once(&solid.outer).chain(&solid.voids);
            self.solids.push(all.map(|s| shells + s.index()).collect());
        }
        for (k, face) in topology.faces().iter().enumerate() {
            let surface = face
                .surface
                .and_then(|s| body.surfaces().get(s.index()))
                .ok_or_else(lost)?;
            let mut bounds: Vec<&FaceBound> = face.bounds.iter().collect();
            bounds.sort_by_key(|b| !b.outer);
            let mut loops = Vec::with_capacity(bounds.len());
            for bound in bounds {
                let mut ring = Vec::new();
                for (n, used) in topology.loops()[bound.loop_id.index()]
                    .edges
                    .iter()
                    .enumerate()
                {
                    let pcurve = used
                        .pcurve
                        .and_then(|c| body.curves2().get(c.index()))
                        .ok_or_else(lost)?;
                    ring.push(Along {
                        rim: rims + used.edge.index(),
                        forward: used.orientation == Orientation::Forward,
                        pcurve: pcurve.clone(),
                        span: body.pcurve_interval(bound.loop_id, n).ok_or_else(lost)?,
                    });
                }
                if bound.orientation == Orientation::Reversed {
                    turn_loop(&mut ring);
                }
                loops.push(ring);
            }
            let name = topology
                .face_id_at(k)
                .and_then(|id| body.face_name(id))
                .cloned();
            let mut patch = Patch {
                surface: surface.clone(),
                orientation: face.orientation,
                loops,
                name,
            };
            if sense[k] == Orientation::Reversed {
                patch.turn();
            }
            // Outer loops all go round the one way, so that the flag tells how a face faces.
            if matches!(patch.loops.first(), Some(ring) if enclosed(ring)?.is_some_and(|a| a < 0.0))
            {
                patch.rewrite();
            }
            self.patches.push(patch);
        }
        Ok(())
    }

    fn written(&self) -> Result<ExactBRep, FormError> {
        let mut to = ExactBRepBuilder::default();
        let mut corners = HashMap::new();
        let mut rims = HashMap::new();
        let mut faces = Vec::with_capacity(self.patches.len());
        for patch in &self.patches {
            let mut bounds = Vec::with_capacity(patch.loops.len());
            for (n, ring) in patch.loops.iter().enumerate() {
                let mut edges = Vec::with_capacity(ring.len());
                for along in ring {
                    let edge = *rims.entry(along.rim).or_insert_with(|| {
                        let rim = &self.rims[along.rim];
                        let [start, end] = rim.ends.map(|v| {
                            *corners.entry(v).or_insert_with(|| {
                                to.topology_mut().add_vertex(Vertex {
                                    position: self.corners[v],
                                })
                            })
                        });
                        let curve = Some(to.add_curve3(rim.curve.clone()));
                        let id = to.topology_mut().add_edge(Edge { start, end, curve });
                        to.set_edge_interval(id, rim.span);
                        id
                    });
                    let orientation = if along.forward {
                        Orientation::Forward
                    } else {
                        Orientation::Reversed
                    };
                    let pcurve = Some(to.add_curve2(along.pcurve.clone()));
                    edges.push(EdgeUse {
                        edge,
                        orientation,
                        pcurve,
                    });
                }
                let loop_id = to.topology_mut().add_loop(Loop { edges });
                for (k, along) in ring.iter().enumerate() {
                    to.set_pcurve_interval(loop_id, k, along.span);
                }
                bounds.push(FaceBound {
                    loop_id,
                    orientation: Orientation::Forward,
                    outer: n == 0,
                });
            }
            let surface = Some(to.add_surface(patch.surface.clone()));
            let face = to.topology_mut().add_face(Face {
                surface,
                bounds,
                orientation: patch.orientation,
            });
            if let Some(name) = &patch.name {
                to.set_face_name(face, name.clone());
            }
            faces.push(face);
        }
        let uses = self.uses();
        let mut shells = Vec::with_capacity(self.shells.len());
        for shell in &self.shells {
            let rims = shell
                .iter()
                .flat_map(|&f| self.patches[f].loops.iter().flatten());
            let closed = rims.into_iter().all(|a| uses[a.rim].len() == 2);
            let faces = shell
                .iter()
                .map(|&f| (faces[f], Orientation::Forward))
                .collect();
            shells.push(to.topology_mut().add_shell(Shell { faces, closed }));
        }
        for solid in &self.solids {
            to.topology_mut().add_solid(Solid {
                outer: shells[solid[0]],
                voids: solid[1..].iter().map(|&s| shells[s]).collect(),
            });
        }
        Ok(to.finish().map_err(|_| BooleanError::Assembly)?)
    }

    /// Per edge the uses of it: face, loop and place.
    fn uses(&self) -> Vec<Vec<[usize; 3]>> {
        let mut out = vec![Vec::new(); self.rims.len()];
        for (f, patch) in self.patches.iter().enumerate() {
            for (l, ring) in patch.loops.iter().enumerate() {
                for (k, along) in ring.iter().enumerate() {
                    out[along.rim].push([f, l, k]);
                }
            }
        }
        out
    }

    /// Make corners of free edges within `eps` of each other one; the farthest of them.
    fn weld(&mut self, eps: Scalar) -> Result<Scalar, FormError> {
        let mut loose = vec![false; self.corners.len()];
        for (rim, uses) in self.rims.iter().zip(self.uses()) {
            if uses.len() == 1 {
                rim.ends.iter().for_each(|&v| loose[v] = true);
            }
        }
        let mut order: Vec<usize> = (0..loose.len()).filter(|&v| loose[v]).collect();
        order.sort_by(|&a, &b| {
            self.corners[a]
                .x
                .total_cmp(&self.corners[b].x)
                .then(a.cmp(&b))
        });
        let mut to: Vec<usize> = (0..self.corners.len()).collect();
        let mut most: Scalar = 0.0;
        for (k, &v) in order.iter().enumerate() {
            let near = order[..k]
                .iter()
                .rev()
                .take_while(|&&w| self.corners[v].x - self.corners[w].x <= eps);
            for &w in near.filter(|&&w| self.corners[v].distance(self.corners[w]) <= eps) {
                let (a, b) = (to[v], to[w]);
                let (keep, drop) = (a.min(b), a.max(b));
                to.iter_mut()
                    .filter(|t| **t == drop)
                    .for_each(|t| *t = keep);
            }
        }
        for &v in &order {
            let apart = self.corners[v].distance(self.corners[to[v]]);
            if apart > eps {
                // A chain: no one place is near them all.
                return Err(BooleanError::NearCoincidence.into());
            }
            most = most.max(apart);
        }
        self.rims
            .iter_mut()
            .for_each(|r| r.ends = r.ends.map(|v| to[v]));
        Ok(most)
    }

    /// Drop edges between one corner that are no longer than `eps`.
    fn drop_short(&mut self, eps: Scalar) -> Result<(), FormError> {
        let mut short = Vec::with_capacity(self.rims.len());
        for rim in &self.rims {
            let mut long = 0.0;
            for k in 0..8 {
                long += rim
                    .at(Scalar::from(k) / 8.0)?
                    .distance(rim.at(Scalar::from(k + 1) / 8.0)?);
            }
            short.push(rim.ends[0] == rim.ends[1] && long <= eps);
        }
        for patch in &mut self.patches {
            patch
                .loops
                .iter_mut()
                .for_each(|ring| ring.retain(|a| !short[a.rim]));
            patch.loops.retain(|ring| !ring.is_empty());
        }
        Ok(())
    }

    /// Drop faces with nothing between their two edges, or with none left.
    fn drop_slivers(&mut self, eps: Scalar) -> Result<(), FormError> {
        let uses = self.uses();
        let mut keep = Vec::with_capacity(self.patches.len());
        for patch in &self.patches {
            let thin = match patch.loops.as_slice() {
                [] => true,
                [ring] => match ring.as_slice() {
                    [a, b]
                        if a.rim != b.rim && uses[a.rim].len() == 1 && uses[b.rim].len() == 1 =>
                    {
                        runs_alike(&self.rims[a.rim], &self.rims[b.rim], eps)?.is_some()
                    }
                    _ => false,
                },
                _ => false,
            };
            keep.push(!thin);
        }
        // The shells are told anew after sewing.
        let mut keep = keep.into_iter();
        self.patches.retain(|_| keep.next().unwrap_or(true));
        Ok(())
    }

    /// Divide free edges at the corners of others that lie on them.
    fn divide(&mut self, eps: Scalar) -> Result<(), FormError> {
        let uses = self.uses();
        let free: Vec<usize> = (0..self.rims.len())
            .filter(|&r| uses[r].len() == 1)
            .collect();
        let mut corners: Vec<usize> = free.iter().flat_map(|&r| self.rims[r].ends).collect();
        corners.sort_unstable();
        corners.dedup();
        for &r in &free {
            let rim = self.rims[r].clone();
            let mut cuts = Vec::new();
            for &v in corners.iter().filter(|v| !rim.ends.contains(v)) {
                let p = self.corners[v];
                if let Some(t) = inside(&rim, p, eps)? {
                    cuts.push((t, v));
                }
            }
            if cuts.is_empty() {
                continue;
            }
            let forward = rim.span.end > rim.span.start;
            cuts.sort_by(|a, b| {
                if forward {
                    a.0.total_cmp(&b.0)
                } else {
                    b.0.total_cmp(&a.0)
                }
            });
            let [f, l, k] = uses[r][0];
            let k = self.patches[f].loops[l]
                .iter()
                .position(|a| a.rim == r)
                .unwrap_or(k);
            let along = self.patches[f].loops[l][k].clone();
            let surface = self.patches[f].surface.clone();
            let mut pieces = Vec::with_capacity(cuts.len() + 1);
            let (mut from, mut start) = (rim.span.start, rim.ends[0]);
            // Where the pcurve is at the edge's start, whichever way the loop runs.
            let ends = if along.forward {
                along.span
            } else {
                Interval::new(along.span.end, along.span.start)
            };
            let mut at = ends.start;
            for (t, v) in cuts.into_iter().chain([(rim.span.end, rim.ends[1])]) {
                let last = v == rim.ends[1] && t == rim.span.end;
                let to = if last {
                    ends.end
                } else {
                    nearest(
                        &along.pcurve,
                        Interval::new(at, ends.end),
                        &surface,
                        self.corners[v],
                    )?
                };
                self.rims.push(Rim {
                    curve: rim.curve.clone(),
                    span: Interval::new(from, t),
                    ends: [start, v],
                });
                let span = if along.forward {
                    Interval::new(at, to)
                } else {
                    Interval::new(to, at)
                };
                pieces.push(Along {
                    rim: self.rims.len() - 1,
                    span,
                    ..along.clone()
                });
                (from, start, at) = (t, v, to);
            }
            if !along.forward {
                pieces.reverse();
            }
            self.patches[f].loops[l].splice(k..=k, pieces);
        }
        Ok(())
    }

    /// Make one edge of two free ones that run alike within `eps`; the farthest between any two.
    fn join(&mut self, eps: Scalar) -> Result<Scalar, FormError> {
        let uses = self.uses();
        let mut alike: HashMap<[usize; 2], Vec<usize>> = HashMap::new();
        let mut most: Scalar = 0.0;
        let mut to: Vec<Option<(usize, bool)>> = vec![None; self.rims.len()];
        for r in (0..self.rims.len()).filter(|&r| uses[r].len() == 1) {
            let [a, b] = self.rims[r].ends;
            let near = alike.entry([a.min(b), a.max(b)]).or_default();
            let mut found = None;
            for &q in near.iter() {
                if let Some((apart, same)) = runs_alike(&self.rims[q], &self.rims[r], eps)? {
                    if to.iter().flatten().any(|(t, _)| *t == q) {
                        return Err(FormError::Invalid("more than two free edges run alike"));
                    }
                    most = most.max(apart);
                    found = Some((q, same));
                    break;
                }
            }
            if found.is_none() {
                near.push(r);
            }
            to[r] = found;
        }
        for along in self
            .patches
            .iter_mut()
            .flat_map(|p| p.loops.iter_mut().flatten())
        {
            if let Some((rim, same)) = to[along.rim] {
                along.rim = rim;
                along.forward = along.forward == same;
            }
        }
        Ok(most)
    }

    /// Turn faces so that neighbours use the edge between them both ways, and tell the shells anew.
    fn turn_alike(&mut self) -> Result<(), FormError> {
        let uses = self.uses();
        let mut shell_of = vec![usize::MAX; self.patches.len()];
        self.shells.clear();
        self.solids.clear();
        for first in 0..self.patches.len() {
            if shell_of[first] != usize::MAX {
                continue;
            }
            shell_of[first] = self.shells.len();
            let mut all = vec![first];
            let mut next = 0;
            while next < all.len() {
                let f = all[next];
                next += 1;
                let around: Vec<(usize, bool)> = self.patches[f]
                    .loops
                    .iter()
                    .flatten()
                    .map(|a| (a.rim, self.patches[f].uses_forward(a)))
                    .collect();
                for (rim, forward) in around {
                    let Some(&[g, ..]) = uses[rim].iter().find(|u| u[0] != f) else {
                        continue;
                    };
                    let theirs = self.patches[g]
                        .loops
                        .iter()
                        .flatten()
                        .find(|a| a.rim == rim);
                    let same = theirs.is_some_and(|a| self.patches[g].uses_forward(a) == forward);
                    if shell_of[g] == usize::MAX {
                        if same {
                            self.patches[g].turn();
                        }
                        shell_of[g] = self.shells.len();
                        all.push(g);
                    } else if same {
                        return Err(FormError::Invalid("the faces cannot all be turned one way"));
                    }
                }
            }
            self.shells.push(all);
        }
        Ok(())
    }

    /// Make a solid of every closed shell, its faces turned out.
    fn enclose(&mut self, tolerance: Tolerance) -> Result<(), FormError> {
        let uses = self.uses();
        for s in 0..self.shells.len() {
            let faces = self.shells[s].clone();
            let mut rims = faces
                .iter()
                .flat_map(|&f| self.patches[f].loops.iter().flatten());
            if !rims.all(|a| uses[a.rim].len() == 2) {
                continue;
            }
            let alone = Parts {
                corners: self.corners.clone(),
                rims: self.rims.clone(),
                patches: faces.iter().map(|&f| self.patches[f].clone()).collect(),
                shells: vec![(0..faces.len()).collect()],
                solids: vec![vec![0]],
            };
            let measured = axiolid_measure::exact_properties(&alone.written()?, tolerance)
                .map_err(BooleanError::Measure)?;
            if measured.signed_volume < 0.0 {
                faces.iter().for_each(|&f| self.patches[f].turn());
            }
            self.solids.push(vec![s]);
        }
        Ok(())
    }

    fn unite_faces(&mut self, tolerance: Tolerance) -> Result<(), FormError> {
        // Two at a time, so that what cannot be one leaves the rest.
        let mut rim = 0;
        while rim < self.rims.len() {
            let uses = self.uses();
            if let [[a, ..], [b, ..]] = *uses[rim].as_slice() {
                if a != b && self.one_surface(a, b, tolerance) {
                    if let Some(patch) = self.united(a.min(b), a.max(b), tolerance)? {
                        self.patches[a.min(b)] = patch;
                        self.forget(a.max(b));
                    }
                }
            }
            rim += 1;
        }
        Ok(())
    }

    /// Whether two faces lie on one surface and face one way.
    fn one_surface(&self, a: usize, b: usize, tolerance: Tolerance) -> bool {
        let (a, b) = (&self.patches[a], &self.patches[b]);
        if a.surface == b.surface {
            return a.orientation == b.orientation;
        }
        // Of planes alone the way they face can be told from their frames.
        let (Surface::Plane(p), Surface::Plane(q)) = (&a.surface, &b.surface) else {
            return false;
        };
        let along = p.frame.z.dot(q.frame.z) > 0.0;
        along == (a.orientation == b.orientation) && same_support(&a.surface, &b.surface, tolerance)
    }

    fn forget(&mut self, face: usize) {
        self.patches.remove(face);
        for shell in &mut self.shells {
            shell.retain(|&f| f != face);
            shell
                .iter_mut()
                .filter(|f| **f > face)
                .for_each(|f| *f -= 1);
        }
    }

    /// One face of two, without the edges between them; none where its loops cannot be told or do not
    /// close on the surface.
    fn united(&self, a: usize, b: usize, tolerance: Tolerance) -> Result<Option<Patch>, FormError> {
        let (one, two) = (&self.patches[a], &self.patches[b]);
        let on_first = |along: &Along| -> Result<Along, FormError> {
            if one.surface == two.surface {
                return Ok(along.clone());
            }
            let (pcurve, span) = self.pcurve(&one.surface, along.rim, tolerance)?;
            // On a plane whose normal points the other way its loops go the other way.
            let forward = along.forward == (one.orientation == two.orientation);
            let span = if forward {
                span
            } else {
                Interval::new(span.end, span.start)
            };
            Ok(Along {
                rim: along.rim,
                forward,
                pcurve,
                span,
            })
        };
        let theirs = |patch: &Patch, rim: usize| {
            patch
                .loops
                .iter()
                .flatten()
                .filter(|a| a.rim == rim)
                .count()
        };
        let between = |rim: usize| theirs(one, rim) == 1 && theirs(two, rim) == 1;
        let mut left: Vec<Along> = one
            .loops
            .iter()
            .flatten()
            .filter(|a| !between(a.rim))
            .cloned()
            .collect();
        for along in two.loops.iter().flatten().filter(|a| !between(a.rim)) {
            left.push(on_first(along)?);
        }
        let ends = |a: &Along| {
            let [from, to] = self.rims[a.rim].ends;
            if a.forward {
                [from, to]
            } else {
                [to, from]
            }
        };
        let mut loops: Vec<(Vec<Along>, Scalar)> = Vec::new();
        while let Some(first) = left.pop() {
            let start = ends(&first)[0];
            let mut ring = vec![first];
            loop {
                let to = ends(&ring[ring.len() - 1])[1];
                if to == start {
                    break;
                }
                let mut next = (0..left.len()).filter(|&k| ends(&left[k])[0] == to);
                let (Some(k), None) = (next.next(), next.next()) else {
                    return Ok(None);
                };
                ring.push(left.remove(k));
            }
            // A corner met twice: which way on is not told by the corners.
            if left
                .iter()
                .any(|a| ring.iter().any(|r| ends(a)[0] == ends(r)[0]))
            {
                return Ok(None);
            }
            let Some(area) = enclosed(&ring)? else {
                return Ok(None);
            };
            loops.push((ring, area));
        }
        loops.sort_by(|x, y| y.1.abs().total_cmp(&x.1.abs()));
        let Some((_, outer)) = loops.first() else {
            return Ok(None);
        };
        // The holes go round the other way.
        if loops[1..].iter().any(|(_, area)| area * outer >= 0.0) {
            return Ok(None);
        }
        let name = if one.name == two.name {
            one.name.clone()
        } else {
            None
        };
        Ok(Some(Patch {
            loops: loops.into_iter().map(|l| l.0).collect(),
            name,
            ..one.clone()
        }))
    }

    /// An edge's pcurve on a surface, the way the edge runs.
    fn pcurve(
        &self,
        surface: &Surface,
        rim: usize,
        tolerance: Tolerance,
    ) -> Result<(Curve2, Interval), FormError> {
        let rim = &self.rims[rim];
        let section = SectionEdge::alone(
            rim.curve.clone(),
            rim.span,
            rim.ends.map(|v| self.corners[v]),
            surface,
        );
        let wide = Point2::splat(Scalar::MAX);
        let session = report::open(&[], tolerance);
        let made = pcurve_on(surface, surface, &section, -wide, wide, tolerance);
        drop(session);
        Ok(made?)
    }

    fn unite_edges(&mut self, tolerance: Tolerance) -> Result<(), FormError> {
        for corner in 0..self.corners.len() {
            let uses = self.uses();
            let here: Vec<usize> = (0..self.rims.len())
                .filter(|&r| !uses[r].is_empty() && self.rims[r].ends.contains(&corner))
                .collect();
            let &[a, b] = here.as_slice() else { continue };
            if self.rims[a].ends[0] == self.rims[a].ends[1]
                || self.rims[b].ends[0] == self.rims[b].ends[1]
            {
                continue;
            }
            let faces = |r: usize| {
                let mut all: Vec<usize> = uses[r].iter().map(|u| u[0]).collect();
                all.sort_unstable();
                all
            };
            if faces(a) != faces(b) || uses[a].len() > 2 {
                continue;
            }
            self.unite_at(corner, a, b, tolerance)?;
        }
        Ok(())
    }

    /// Make one edge of two that meet at a corner, where they are of one curve and every loop goes from
    /// one straight on to the other.
    fn unite_at(
        &mut self,
        corner: usize,
        a: usize,
        b: usize,
        tolerance: Tolerance,
    ) -> Result<(), FormError> {
        let Some((span, ends, same)) = self.one_curve(corner, a, b, tolerance)? else {
            return Ok(());
        };
        let long = Rim {
            curve: self.rims[a].curve.clone(),
            span,
            ends,
        };
        self.rims.push(long);
        let new = self.rims.len() - 1;
        let mut made = Vec::new();
        for (f, patch) in self.patches.iter().enumerate() {
            for (l, ring) in patch.loops.iter().enumerate() {
                let count = ring.len();
                for k in (0..count).filter(|&k| ring[k].rim == a) {
                    let (before, after) = ((k + count - 1) % count, (k + 1) % count);
                    // The other edge follows where this one runs to the corner, or came before.
                    let to_corner = self.rims[a].ends[usize::from(ring[k].forward)] == corner;
                    let beside = if to_corner { after } else { before };
                    let fits =
                        ring[beside].rim == b && (ring[beside].forward == ring[k].forward) == same;
                    let first = if to_corner { k } else { before };
                    let joined = joined(&ring[first], &ring[(first + 1) % count]);
                    let along = match (fits, joined) {
                        (true, Some((pcurve, span))) => Along {
                            rim: new,
                            forward: ring[k].forward,
                            pcurve,
                            span,
                        },
                        (true, None) => {
                            let Ok((pcurve, span)) = self.pcurve(&patch.surface, new, tolerance)
                            else {
                                self.rims.pop();
                                return Ok(());
                            };
                            if periods(&patch.surface) != (false, false) {
                                self.rims.pop();
                                return Ok(());
                            }
                            let span = if ring[k].forward {
                                span
                            } else {
                                Interval::new(span.end, span.start)
                            };
                            Along {
                                rim: new,
                                forward: ring[k].forward,
                                pcurve,
                                span,
                            }
                        }
                        (false, _) => {
                            self.rims.pop();
                            return Ok(());
                        }
                    };
                    made.push((f, l, first, along));
                }
            }
        }
        for (f, l, first, along) in made {
            let ring = &mut self.patches[f].loops[l];
            let second = (first + 1) % ring.len();
            ring[first] = along;
            ring.remove(second);
        }
        Ok(())
    }

    /// The span and ends of two edges together on the first one's curve, and whether they run one way.
    #[allow(clippy::type_complexity)]
    fn one_curve(
        &self,
        corner: usize,
        a: usize,
        b: usize,
        tolerance: Tolerance,
    ) -> Result<Option<(Interval, [usize; 2], bool)>, FormError> {
        let (one, two) = (&self.rims[a], &self.rims[b]);
        let whole = core::f64::consts::TAU;
        let round = matches!(one.curve, Curve3::Circle(_) | Curve3::Ellipse(_));
        let line = matches!(one.curve, Curve3::Line(_));
        if !(round || line)
            || core::mem::discriminant(&one.curve) != core::mem::discriminant(&two.curve)
        {
            return Ok(None);
        }
        // Enough points of a conic to tell it from any other.
        for part in [0.0, 0.17, 0.31, 0.5, 0.74, 1.0] {
            let p = two.at(part)?;
            let near = (1e-12 * (1.0 + p.length())).max(1e-3 * tolerance.linear());
            let Ok(t) = locate3(
                &one.curve,
                p,
                Tolerance::new(near, 0.0).unwrap_or(tolerance),
            ) else {
                return Ok(None);
            };
            if evaluate3(&one.curve, t)
                .map_err(|_| BooleanError::Evaluation)?
                .distance(p)
                > near
            {
                return Ok(None);
            }
        }
        // On from the corner.
        let ends_here = one.ends[1] == corner;
        let same = (two.ends[0] == corner) == ends_here;
        let from = if ends_here {
            one.span.end
        } else {
            one.span.start
        };
        let far = if two.ends[0] == corner { 1.0 } else { 0.0 };
        let at = |part: Scalar| -> Result<Scalar, FormError> {
            Ok(locate3(&one.curve, two.at(part)?, tolerance)
                .map_err(|_| BooleanError::Evaluation)?)
        };
        let (middle, mut to) = (at(0.5)?, at(far)?);
        let forward = one.span.end > one.span.start;
        // Which way it goes on: past the corner the way this edge came, or turned back.
        let ahead = forward == ends_here;
        if round {
            let on = |t: Scalar| {
                if ahead {
                    from + (t - from).rem_euclid(whole)
                } else {
                    from - (from - t).rem_euclid(whole)
                }
            };
            to = on(to);
            let middle = on(middle);
            let between = if ahead { middle < to } else { middle > to };
            if !between || (to - from).abs() < 1e-9 {
                return Ok(None);
            }
        } else if (to > from) != ahead {
            return Ok(None);
        }
        let last = if two.ends[0] == corner {
            two.ends[1]
        } else {
            two.ends[0]
        };
        Ok(Some(if ends_here {
            (Interval::new(one.span.start, to), [one.ends[0], last], same)
        } else {
            (Interval::new(to, one.span.end), [last, one.ends[1]], same)
        }))
    }
}

/// One pcurve of two that follow each other on one line.
fn joined(first: &Along, second: &Along) -> Option<(Curve2, Interval)> {
    let (Curve2::Line(a), Curve2::Line(b)) = (&first.pcurve, &second.pcurve) else {
        return None;
    };
    let at = |l: &axiolid_curve::Line2, t: Scalar| l.origin + l.direction * t;
    let (from, turn, to) = (
        at(a, first.span.start),
        at(a, first.span.end),
        at(b, second.span.end),
    );
    let slack = 1e-9 * (1.0 + turn.abs().max_element());
    if turn.distance(at(b, second.span.start)) > slack {
        return None;
    }
    let along = (to - from).normalize_or_zero();
    if (turn - from).perp_dot(along).abs() > slack || (turn - from).dot(to - turn) <= 0.0 {
        return None;
    }
    let end = (to - a.origin).dot(a.direction) / a.direction.length_squared();
    Some((first.pcurve.clone(), Interval::new(first.span.start, end)))
}

/// Twice the area a loop goes round in its face's parameters, or none if it does not close there.
fn enclosed(ring: &[Along]) -> Result<Option<Scalar>, FormError> {
    let mut points: Vec<Point2> = Vec::with_capacity(16 * ring.len());
    for along in ring {
        let at = |k: u32| {
            let t = along.span.start + (along.span.end - along.span.start) * Scalar::from(k) / 16.0;
            evaluate2(&along.pcurve, t).map_err(|_| BooleanError::Evaluation)
        };
        let from = at(0)?;
        if let Some(last) = points.last() {
            if last.distance(from) > 1e-6 * (1.0 + from.length()) {
                return Ok(None);
            }
        }
        for k in 0..=16 {
            points.push(at(k)?);
        }
    }
    if points[0].distance(points[points.len() - 1]) > 1e-6 * (1.0 + points[0].length()) {
        return Ok(None);
    }
    let start = points[0];
    let turn = points
        .windows(2)
        .map(|p| (p[0] - start).perp_dot(p[1] - start));
    Ok(Some(turn.sum()))
}

/// Where a point lies on an edge between its ends, within `eps` of it.
fn inside(rim: &Rim, p: Point3, eps: Scalar) -> Result<Option<Scalar>, FormError> {
    let whole = core::f64::consts::TAU;
    let tolerance = Tolerance::new(eps, 0.0)
        .map_err(|_| FormError::Invalid("a tolerance to sew by must be positive"))?;
    let Ok(t) = locate3(&rim.curve, p, tolerance) else {
        return Ok(None);
    };
    let (lo, hi) = (
        rim.span.start.min(rim.span.end),
        rim.span.start.max(rim.span.end),
    );
    let round = matches!(rim.curve, Curve3::Circle(_) | Curve3::Ellipse(_));
    let t = if round {
        lo + (t - lo).rem_euclid(whole)
    } else {
        t
    };
    if t <= lo || t >= hi {
        return Ok(None);
    }
    let on = evaluate3(&rim.curve, t).map_err(|_| BooleanError::Evaluation)?;
    let clear = rim.at(0.0)?.distance(on).min(rim.at(1.0)?.distance(on)) > eps;
    Ok((clear && on.distance(p) <= eps).then_some(t))
}

/// The parameter of a pcurve whose place on the surface is nearest a point.
fn nearest(
    pcurve: &Curve2,
    span: Interval,
    surface: &Surface,
    p: Point3,
) -> Result<Scalar, FormError> {
    let off = |t: Scalar| -> Result<Scalar, FormError> {
        let uv = evaluate2(pcurve, t).map_err(|_| BooleanError::Evaluation)?;
        Ok(on_surface(surface, uv.x, uv.y)
            .map_err(|_| BooleanError::Evaluation)?
            .distance(p))
    };
    let at = |k: Scalar| span.start + (span.end - span.start) * k;
    let mut best = (Scalar::INFINITY, 0.0);
    for k in 0..=64 {
        let k = Scalar::from(k) / 64.0;
        let there = off(at(k))?;
        if there < best.0 {
            best = (there, k);
        }
    }
    let (mut lo, mut hi) = (
        (best.1 - 1.0 / 64.0).max(0.0),
        (best.1 + 1.0 / 64.0).min(1.0),
    );
    for _ in 0..90 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if off(at(a))? < off(at(b))? {
            hi = b;
        } else {
            lo = a;
        }
    }
    Ok(at(0.5 * (lo + hi)))
}

/// How far two edges between the same corners are apart at most, if within `eps`, and whether they run
/// one way.
fn runs_alike(one: &Rim, two: &Rim, eps: Scalar) -> Result<Option<(Scalar, bool)>, FormError> {
    let closed = one.ends[0] == one.ends[1];
    let ways = [one.ends == two.ends, closed || one.ends != two.ends];
    for (same, _) in [(true, ()), (false, ())]
        .into_iter()
        .zip(ways)
        .filter(|(_, w)| *w)
        .map(|(s, _)| s)
    {
        let mut most: Scalar = 0.0;
        for k in 0..=16 {
            let part = Scalar::from(k) / 16.0;
            let p = two.at(if same { part } else { 1.0 - part })?;
            most = most.max(one.at(part)?.distance(p));
        }
        if most <= eps {
            return Ok(Some((most, same)));
        }
    }
    Ok(None)
}
