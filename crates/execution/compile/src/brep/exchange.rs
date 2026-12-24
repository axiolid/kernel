//! Faces read with their parameters exchanged (#499, #502).
//!
//! The tessellator reads a pole as a line `v = v_pole` ([`super::pole`]). A B-spline surface may
//! as well end in a point along `u`: its control points at the first or the last `u` are one
//! point. Such a face is read on `S'(u, v) = S(v, u)`, the same surface, and its pcurves with
//! their coordinates exchanged. Its normal `S'_u x S'_v` is the other way round, and so is the
//! way its loops run in the parameters: a face whose side its flag tells has the flag turned,
//! one whose side its loop tells keeps it.
//!
//! A ruled surface whose first or last ruling has no length ends in a point along `u` too: its
//! two sides meet there (#502). It is read the same way, `S'(u, v) = (1 - u) A(v) + u B(v)`, by
//! its [`Support`] and its inverter, with no surface of its own.

use super::support::{collapsed_ends, collapsed_rulings, Support};
use crate::ruled::Side;
use crate::surface_relation::RelationSurface;
use axiolid_core::{Frame2, Point2, Vec2};
use axiolid_curve::{Circle2, Curve2, Ellipse2, Line2};
use axiolid_surface::{BSplineSurface, Surface};
use axiolid_topology::BRep;
use std::collections::{HashMap, HashSet};
use std::hash::Hash;

/// What a support that ends in a point along `u` is read as.
#[derive(Debug)]
pub(crate) enum Read {
    /// Another B-spline surface.
    Surface(Surface),
    /// The same relation, [`Support::exchanged`].
    Relation,
}

impl Read {
    /// `None` for a surface that ends in no point along `u`, or in one along `v`.
    pub(crate) fn of_surface(surface: &Surface) -> Option<Self> {
        let Surface::BSpline(spline) = surface else {
            return None;
        };
        if collapsed_ends(spline).iter().any(Option::is_some) {
            return None;
        }
        let other = exchanged_surface(spline);
        let ends = collapsed_ends(&other).iter().any(Option::is_some);
        ends.then_some(Self::Surface(Surface::BSpline(other)))
    }

    /// `None` for a relation but a ruled one, with a ruling of no length at an end and no
    /// apex, which is a pole along `v`.
    pub(crate) fn of_relation(support: Support<'_>) -> Option<Self> {
        let Support::Relation {
            surface: RelationSurface::Ruled { sides },
            ..
        } = support
        else {
            return None;
        };
        let apex = sides.iter().any(|side| matches!(side, Side::Apex(_)));
        let ends = collapsed_rulings(&sides).iter().any(Option::is_some);
        (ends && !apex).then_some(Self::Relation)
    }
}

/// The surfaces, by handle, and the pcurves, by loop and use, of the faces read exchanged.
pub(crate) struct Exchanged<S> {
    faces: HashSet<usize>,
    surfaces: HashMap<S, Read>,
    pcurves: HashMap<(usize, usize), Curve2>,
}

impl<S: Copy + Eq + Hash> Exchanged<S> {
    /// The faces of `brep` on a surface `read` another way, whose pcurves can all be exchanged.
    pub(crate) fn of<'a, C3, C2: Copy>(
        brep: &BRep<C3, C2, S>,
        read: impl Fn(S) -> Option<Read>,
        pcurve: impl Fn(C2) -> Option<&'a Curve2>,
    ) -> Self {
        let mut out = Self {
            faces: HashSet::new(),
            surfaces: HashMap::new(),
            pcurves: HashMap::new(),
        };
        for (index, face) in brep.faces().iter().enumerate() {
            let Some(id) = face.surface else { continue };
            let Some(other) = read(id) else {
                continue;
            };
            let mut pcurves = Vec::new();
            for bound in &face.bounds {
                let at = bound.loop_id.index();
                let uses = brep.loops().get(at).map_or(&[][..], |wire| &wire.edges);
                for (k, use_) in uses.iter().enumerate() {
                    if let Some(id) = use_.pcurve {
                        pcurves.push(((at, k), pcurve(id).and_then(exchanged_curve)));
                    }
                }
            }
            if pcurves.iter().any(|(_, curve)| curve.is_none()) {
                continue;
            }
            let pcurves = pcurves.into_iter();
            out.pcurves
                .extend(pcurves.filter_map(|(at, curve)| Some((at, curve?))));
            out.surfaces.insert(id, other);
            out.faces.insert(index);
        }
        out
    }

    /// What the face at `index` is read on, where that is exchanged.
    pub(crate) fn surface(&self, index: usize, id: S) -> Option<&Read> {
        let read = self.faces.contains(&index);
        read.then(|| self.surfaces.get(&id)).flatten()
    }

    /// The pcurve use `k` of the loop at `index` is read with, where that is an exchanged one.
    pub(crate) fn pcurve(&self, index: usize, k: usize) -> Option<&Curve2> {
        self.pcurves.get(&(index, k))
    }
}

fn exchanged_surface(s: &BSplineSurface) -> BSplineSurface {
    let across = s.control_points.first().map_or(0, Vec::len);
    let row = |j: usize| {
        s.control_points
            .iter()
            .filter_map(move |row| row.get(j).copied())
    };
    let weights = s.weights.as_ref().map(|w| {
        let row = |j: usize| w.iter().filter_map(move |row| row.get(j).copied());
        (0..across).map(|j| row(j).collect()).collect()
    });
    BSplineSurface {
        u_degree: s.v_degree,
        v_degree: s.u_degree,
        control_points: (0..across).map(|j| row(j).collect()).collect(),
        u_knots: s.v_knots.clone(),
        u_multiplicities: s.v_multiplicities.clone(),
        v_knots: s.u_knots.clone(),
        v_multiplicities: s.u_multiplicities.clone(),
        weights,
        knot_spec: s.knot_spec,
        u_closed: s.v_closed,
        v_closed: s.u_closed,
        self_intersect: s.self_intersect,
    }
}

/// The curve with its coordinates exchanged, for the kinds a producer trims a B-spline with.
fn exchanged_curve(curve: &Curve2) -> Option<Curve2> {
    let vector = |p: Vec2| Vec2::new(p.y, p.x);
    let points = |points: &[Point2]| points.iter().map(|&p| vector(p)).collect();
    let frame = |f: Frame2| Frame2 {
        origin: vector(f.origin),
        x: vector(f.x),
        y: vector(f.y),
    };
    Some(match curve {
        Curve2::Line(l) => Curve2::Line(Line2 {
            origin: vector(l.origin),
            direction: vector(l.direction),
        }),
        Curve2::Circle(c) => Curve2::Circle(Circle2 {
            frame: frame(c.frame),
            ..*c
        }),
        Curve2::Ellipse(e) => Curve2::Ellipse(Ellipse2 {
            frame: frame(e.frame),
            ..*e
        }),
        Curve2::Polyline(p) => {
            let mut p = p.clone();
            p.points = points(&p.points);
            Curve2::Polyline(p)
        }
        Curve2::BSpline(b) => {
            let mut b = b.clone();
            b.control_points = points(&b.control_points);
            Curve2::BSpline(b)
        }
        _ => return None,
    })
}
