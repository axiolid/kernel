//! The arrangement of segments and circular arcs in the plane (#157).
//!
//! [`arrange_curves`] takes any segments and arcs, crossing, touching and lying
//! on each other as they like, and gives the vertices, the edges between them
//! and the faces they cut the plane into: rooms from wall lines, the cells of a
//! drawing, the parts of overlapping outlines. Every decision is the exact sign
//! of an expression in the input doubles, as in [`crate::overlay_arcs`]; places
//! are rounded once, when they are given out.

use axiolid_core::Point2;

use crate::arc::{arc_ring_area, ArcRing, ArcVertex};
use crate::exact_arc::curves::{arrange, Plane, Spot};
use crate::exact_arc::{Edge, XPoint};
use crate::OverlayError;

/// A segment, or an arc by its bulge: `tan(angle / 4)`, positive when it turns
/// counter-clockwise from `from` to `to`, as in [`ArcVertex`]. A full circle is
/// two of them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlaneCurve {
    /// Where it starts.
    pub from: Point2,
    /// Where it ends, elsewhere.
    pub to: Point2,
    /// Zero for a segment.
    pub bulge: f64,
}

impl PlaneCurve {
    /// A straight one.
    #[must_use]
    pub const fn segment(from: Point2, to: Point2) -> Self {
        Self {
            from,
            to,
            bulge: 0.0,
        }
    }

    /// An arc.
    #[must_use]
    pub const fn arc(from: Point2, to: Point2, bulge: f64) -> Self {
        Self { from, to, bulge }
    }

    /// The edges of a ring.
    #[must_use]
    pub fn of_ring(ring: &ArcRing) -> Vec<Self> {
        let count = ring.vertices.len();
        let edge = |k: usize| Self {
            from: ring.vertices[k].point,
            to: ring.vertices[(k + 1) % count].point,
            bulge: ring.vertices[k].bulge,
        };
        (0..count).map(edge).collect()
    }
}

/// An edge of an arrangement: a stretch of one or more input curves that no
/// other one meets between its ends.
#[derive(Debug, Clone, PartialEq)]
pub struct ArrangedEdge {
    /// Its vertices, where it starts and ends.
    pub vertices: [usize; 2],
    /// Its own bulge from the one to the other.
    pub bulge: f64,
    /// The input curves that run along it, ascending, each with whether it runs
    /// the same way.
    pub sources: Vec<(usize, bool)>,
    /// The face to its left.
    pub left: usize,
    /// The face to its right, the same one for an edge that parts nothing.
    pub right: usize,
}

/// A walk along edges with the face to the left: each edge, and whether it is
/// walked the way it runs. An edge that ends free is walked there and back.
pub type EdgeLoop = Vec<(usize, bool)>;

/// A face of an arrangement.
#[derive(Debug, Clone, PartialEq)]
pub struct ArrangedFace {
    /// The loop round it, counter-clockwise; none round the unbounded face.
    pub outer: Option<EdgeLoop>,
    /// The loops round the parts that lie in it, clockwise. A part may enclose
    /// nothing, as a lone segment does.
    pub inner: Vec<EdgeLoop>,
}

/// Where a point lies in an arrangement.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ArrangedPlace {
    /// At this vertex.
    Vertex(usize),
    /// On this edge, not at its ends.
    Edge(usize),
    /// Inside this face.
    Face(usize),
}

/// The plane cut up by segments and arcs; see [`arrange_curves`].
#[derive(Debug, Clone)]
pub struct CurveArrangement {
    /// The vertices, rounded once: ends of curves, and where curves meet.
    pub vertices: Vec<Point2>,
    /// The edges, in the order of their first sources and along them.
    pub edges: Vec<ArrangedEdge>,
    /// The faces; the first is the unbounded one.
    pub faces: Vec<ArrangedFace>,
    plane: Plane,
}

impl CurveArrangement {
    /// Where a point lies, decided exactly against the curves as given, not
    /// against the rounded vertices.
    ///
    /// # Errors
    ///
    /// [`OverlayError::NonFinitePoint`].
    pub fn locate(&self, point: Point2) -> Result<ArrangedPlace, OverlayError> {
        if !point.is_finite() {
            return Err(OverlayError::NonFinitePoint);
        }
        Ok(match self.plane.locate(point) {
            Spot::Vertex(v) => ArrangedPlace::Vertex(v),
            Spot::Cut(e) => ArrangedPlace::Edge(e),
            Spot::Face(f) => ArrangedPlace::Face(f),
        })
    }

    /// The area of a face from its rounded vertices, without what lies in it;
    /// `None` for the unbounded face and for one that is not there.
    #[must_use]
    pub fn area(&self, face: usize) -> Option<f64> {
        let face = self.faces.get(face)?;
        let outer = self.ring_area(face.outer.as_ref()?);
        let inner = face.inner.iter().map(|l| self.ring_area(l));
        Some(outer + inner.sum::<f64>())
    }

    /// The corners and bulges of a loop, in order.
    #[must_use]
    pub fn ring(&self, walk: &EdgeLoop) -> ArcRing {
        let corner = |&(edge, along): &(usize, bool)| {
            let edge = &self.edges[edge];
            let (start, bulge) = if along {
                (edge.vertices[0], edge.bulge)
            } else {
                (edge.vertices[1], -edge.bulge)
            };
            ArcVertex::bulged(self.vertices[start], bulge)
        };
        ArcRing::new(walk.iter().map(corner).collect())
    }

    fn ring_area(&self, walk: &EdgeLoop) -> f64 {
        arc_ring_area(&self.ring(walk))
    }
}

/// Cut the plane up by segments and arcs.
///
/// ```
/// use axiolid_core::Point2;
/// use axiolid_overlay::{arrange_curves, ArrangedPlace, PlaneCurve};
///
/// // A round table under a line: two halves.
/// let (a, b) = (Point2::new(-1.0, 0.0), Point2::new(1.0, 0.0));
/// let curves = [
///     PlaneCurve::arc(a, b, 1.0),
///     PlaneCurve::arc(b, a, 1.0),
///     PlaneCurve::segment(Point2::new(-3.0, 0.0), Point2::new(3.0, 0.0)),
/// ];
/// let cut = arrange_curves(&curves)?;
/// assert_eq!((cut.vertices.len(), cut.edges.len(), cut.faces.len()), (4, 5, 3));
/// let ArrangedPlace::Face(upper) = cut.locate(Point2::new(0.0, 0.5))? else {
///     panic!("inside");
/// };
/// assert!((cut.area(upper).unwrap() - 0.5 * std::f64::consts::PI).abs() < 1e-12);
/// # Ok::<(), axiolid_overlay::OverlayError>(())
/// ```
///
/// Curves that lie on each other share edges, each of which names all of them.
/// The arcs of one circle written with other ends or bulges lie on each other
/// only where rounding left them one circle, exactly.
///
/// # Errors
///
/// [`OverlayError::NonFinitePoint`] for a coordinate or bulge that is not finite,
/// and [`OverlayError::RepeatedVertex`] for a curve that ends where it starts.
///
/// The work grows with the square of the number of curves.
pub fn arrange_curves(curves: &[PlaneCurve]) -> Result<CurveArrangement, OverlayError> {
    let finite = |c: &PlaneCurve| c.from.is_finite() && c.to.is_finite() && c.bulge.is_finite();
    if !curves.iter().all(finite) {
        return Err(OverlayError::NonFinitePoint);
    }
    let exact: Vec<Edge> = curves
        .iter()
        .map(|c| {
            let ends = (XPoint::from_f64(c.from), XPoint::from_f64(c.to));
            Edge::with_ends(c.from, c.to, c.bulge, ends.0, ends.1)
        })
        .collect();
    let bulges: Vec<f64> = curves.iter().map(|c| c.bulge).collect();
    let plane = arrange(&exact, &bulges)?;
    let walk = |ring: &Vec<usize>| ring.iter().map(|h| (h / 2, h % 2 == 0)).collect();
    Ok(CurveArrangement {
        vertices: plane.vertices.iter().map(XPoint::rounded).collect(),
        edges: plane
            .cuts
            .iter()
            .map(|c| ArrangedEdge {
                vertices: c.ends,
                bulge: c.bulge,
                sources: c.sources.clone(),
                left: c.sides[0],
                right: c.sides[1],
            })
            .collect(),
        faces: plane
            .faces
            .iter()
            .map(|(outer, inner)| ArrangedFace {
                outer: outer.as_ref().map(walk),
                inner: inner.iter().map(walk).collect(),
            })
            .collect(),
        plane,
    })
}
