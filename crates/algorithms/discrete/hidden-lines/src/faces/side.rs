//! Signs of affine forms in the image at the points just beside a piece.
//!
//! [`Beside`] decides them, exactly and for both sides at once: `Equal` only
//! when the form vanishes identically beside the piece, which for a difference
//! of two depths means a true tie. Most pieces run along edges of the
//! triangles around them, where the form is zero at the piece's ends, which
//! the interval filter can never show. A form therefore names the vertices it
//! vanishes at ([`VertexForm::zero_at`]): an end of the piece that is such a vertex
//! needs no arithmetic.

use std::cmp::Ordering;

use axiolid_contracts::GeomResult;
use axiolid_exact::{Arith, Dyadic, Enclosed};
use axiolid_exact_arrangement::{Affine, Beside, ExactPoints, PointId};
use axiolid_guarantees::Sign;

use crate::view::Vert;

/// An affine form in the image that may know some of its zeros.
pub(crate) trait VertexForm: Affine {
    /// Whether the form is zero at the image of the vertex `v` by identity:
    /// it is an end of the line, or a corner of both planes. `false` says
    /// nothing.
    fn zero_at(&self, _v: u32) -> bool {
        false
    }
}

/// An affine form with its coefficients worked out.
#[derive(Debug, Clone)]
pub(crate) struct Form {
    coeffs: [Enclosed; 3],
    /// The vertices of an image line.
    line: Option<[u32; 2]>,
}

impl Affine for Form {
    fn coeffs<T: Arith>(&self) -> [T; 3] {
        self.coeffs.each_ref().map(T::from_enclosed)
    }
}

impl VertexForm for Form {
    fn zero_at(&self, v: u32) -> bool {
        self.line.is_some_and(|line| line.contains(&v))
    }
}

fn signed<T: Arith>(negative: bool, coeffs: [T; 3]) -> [T; 3] {
    if negative {
        coeffs.map(|c| c.neg())
    } else {
        coeffs
    }
}

impl Form {
    pub(crate) fn new(alpha: Dyadic, beta: Dyadic, gamma: Dyadic) -> Self {
        Self {
            coeffs: [alpha, beta, gamma].map(Enclosed::new),
            line: None,
        }
    }

    /// `±orient2d(p, q, P)` for the image line `p'q'`.
    pub(crate) fn orient(verts: &[Vert], p: u32, q: u32) -> Self {
        // TODO(#387): affine image coordinates.
        let c = |v: u32, axis: usize| verts[v as usize].affine(axis).value();
        let alpha = c(p, 1).sub(c(q, 1));
        let beta = c(q, 0).sub(c(p, 0));
        let gamma = alpha.mul(c(p, 0)).add(&beta.mul(c(p, 1))).neg();
        Self {
            line: Some([p, q]),
            ..Self::new(alpha, beta, gamma)
        }
    }

    /// The kept side of a clip plane seen edge-on, `d - n·P`, from its row
    /// ([`Vert::clip_plane`]).
    pub(crate) fn of_clip(row: &Vert) -> Self {
        let value = |k: usize| row.exact[k].value();
        Self::new(value(0).neg(), value(1).neg(), value(3).clone())
    }

    /// `coordinate - bound` (lower) or `bound - coordinate` (upper).
    pub(crate) fn bound(axis: usize, upper: bool, bound: f64) -> Self {
        let (one, zero) = (Dyadic::from_f64(1.0), Dyadic::zero());
        let bound = Dyadic::from_f64(bound);
        let (mut alpha, mut beta) = (zero.clone(), zero);
        let coefficient = if upper { one.neg() } else { one };
        if axis == 0 {
            alpha = coefficient;
        } else {
            beta = coefficient;
        }
        let gamma = if upper { bound } else { bound.neg() };
        Self::new(alpha, beta, gamma)
    }
}

/// The plane of a triangle with nonzero image area, `W = N(U, V) / n_w` with
/// `N = c - n_u·U - n_v·V` and `n = (t1 - t0) × (t2 - t0)` in view space.
///
/// `n_w` is the image orientation of the triangle, so its sign is the
/// triangle's `sigma`.
#[derive(Debug, Clone)]
pub(crate) struct Plane {
    n: [Enclosed; 3],
    c: Enclosed,
    corners: [u32; 3],
    /// The three edge forms, `orient2d(t_i, t_{i+1}, P)`.
    pub sides: [Form; 3],
    /// Whether `n_w` is negative (the triangle is clockwise in the image).
    clockwise: bool,
}

impl Plane {
    /// The plane of the triangle `t`; `clockwise` is its image orientation.
    pub(crate) fn new(verts: &[Vert], t: [u32; 3], clockwise: bool) -> Self {
        // TODO(#387): the plane of a triangle in affine `U, V, W`.
        let c = |v: u32, axis: usize| verts[v as usize].affine(axis).value();
        let d = |to: u32, axis: usize| c(to, axis).sub(c(t[0], axis));
        let (a, b) = (
            [d(t[1], 0), d(t[1], 1), d(t[1], 2)],
            [d(t[2], 0), d(t[2], 1), d(t[2], 2)],
        );
        let n = [
            a[1].mul(&b[2]).sub(&a[2].mul(&b[1])),
            a[2].mul(&b[0]).sub(&a[0].mul(&b[2])),
            a[0].mul(&b[1]).sub(&a[1].mul(&b[0])),
        ];
        let at_t0 = n[0]
            .mul(c(t[0], 0))
            .add(&n[1].mul(c(t[0], 1)))
            .add(&n[2].mul(c(t[0], 2)));
        let sides = [(0, 1), (1, 2), (2, 0)].map(|(i, j)| Form::orient(verts, t[i], t[j]));
        Self {
            n: n.map(Enclosed::new),
            c: at_t0.into(),
            corners: t,
            sides,
            clockwise,
        }
    }

    /// The clip plane `n·P = d` of a row ([`Vert::clip_plane`]), of which only
    /// the depth is asked for; `None` when it is seen edge-on.
    pub(crate) fn of_clip(row: &Vert) -> Option<Self> {
        let clockwise = match row.exact[2].value().sign()? {
            Sign::Zero => return None,
            sign => sign == Sign::Negative,
        };
        let [u, v, w, d] = row.exact.clone();
        let none = Form::new(Dyadic::zero(), Dyadic::zero(), Dyadic::zero());
        Some(Self {
            n: [u, v, w],
            c: d,
            // No vertex has this number.
            corners: [u32::MAX; 3],
            sides: [none.clone(), none.clone(), none],
            clockwise,
        })
    }

    /// `n·P - c` at the vertex `at`: `det[t1 - t0, t2 - t0, P - t0]`, zero on
    /// the plane.
    pub(crate) fn offset<T: Arith>(&self, at: &Vert) -> T {
        let term =
            |axis: usize| T::from_enclosed(&self.n[axis]).mul(&T::from_enclosed(at.affine(axis)));
        term(0)
            .add(&term(1))
            .add(&term(2))
            .sub(&T::from_enclosed(&self.c))
    }

    /// `bound - W` as a form (positive: the plane is below `bound`).
    pub(crate) fn below(&self, bound: f64) -> Against<'_> {
        Against {
            plane: self,
            bound,
            above: false,
        }
    }

    /// `W - bound` as a form.
    pub(crate) fn above(&self, bound: f64) -> Against<'_> {
        Against {
            plane: self,
            bound,
            above: true,
        }
    }

    /// `W_self - W_other` as a form (positive: `self` is in front).
    pub(crate) fn in_front_of<'a>(&'a self, other: &'a Self) -> InFront<'a> {
        InFront { x: self, y: other }
    }
}

/// A plane's depth against a constant, times `|n_w|`.
pub(crate) struct Against<'a> {
    plane: &'a Plane,
    bound: f64,
    above: bool,
}

impl Affine for Against<'_> {
    fn coeffs<T: Arith>(&self) -> [T; 3] {
        let Plane { n, c, .. } = self.plane;
        let gamma = T::from_f64(self.bound)
            .mul(&T::from_enclosed(&n[2]))
            .sub(&T::from_enclosed(c));
        // `sign(n_w) · f` has the sign of the quantity `f / n_w`.
        signed(
            self.plane.clockwise != self.above,
            [T::from_enclosed(&n[0]), T::from_enclosed(&n[1]), gamma],
        )
    }
}

impl VertexForm for Against<'_> {}

/// The depth of one plane over another's, times `|n_w|` of both.
pub(crate) struct InFront<'a> {
    x: &'a Plane,
    y: &'a Plane,
}

impl Affine for InFront<'_> {
    fn coeffs<T: Arith>(&self) -> [T; 3] {
        let (x, y) = (self.x, self.y);
        let (xw, yw) = (T::from_enclosed(&x.n[2]), T::from_enclosed(&y.n[2]));
        let minor = |p: &Enclosed, q: &Enclosed| {
            T::from_enclosed(p)
                .mul(&yw)
                .sub(&T::from_enclosed(q).mul(&xw))
        };
        signed(
            x.clockwise != y.clockwise,
            [
                minor(&x.n[0], &y.n[0]).neg(),
                minor(&x.n[1], &y.n[1]).neg(),
                minor(&x.c, &y.c),
            ],
        )
    }
}

impl VertexForm for InFront<'_> {
    fn zero_at(&self, v: u32) -> bool {
        self.x.corners.contains(&v) && self.y.corners.contains(&v)
    }
}

/// The points beside one piece.
#[derive(Debug, Clone)]
pub(crate) struct SidePoints {
    beside: Beside,
    /// The mesh vertices at the piece's ends, where known.
    vertices: [Option<u32>; 2],
}

/// Which side of a piece.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Side {
    Left = 0,
    Right = 1,
}

impl SidePoints {
    /// The points beside the piece `from -> to`, whose ends are the mesh
    /// vertices `vertices` where known.
    pub(crate) fn new(
        points: &ExactPoints,
        [from, to]: [PointId; 2],
        vertices: [Option<u32>; 2],
    ) -> Self {
        Self {
            beside: Beside::new(points, from, to),
            vertices,
        }
    }
}

/// The signs of `form` at the left and the right side point, as orderings
/// against zero.
pub(crate) fn signs_at(
    side: &SidePoints,
    form: &impl VertexForm,
    escalations: &mut usize,
) -> GeomResult<[Ordering; 2]> {
    let zero = side
        .vertices
        .map(|vertex| vertex.is_some_and(|v| form.zero_at(v)));
    // Zero at the start, and with the end too along the piece.
    let known = usize::from(zero[0]) + usize::from(zero[0] && zero[1]);
    side.beside.signs(form, known, escalations)
}

/// The sign of `form` at one of the side points.
pub(crate) fn sign_at(
    (points, side): (&SidePoints, Side),
    form: &impl VertexForm,
    escalations: &mut usize,
) -> GeomResult<Ordering> {
    signs_at(points, form, escalations).map(|signs| signs[side as usize])
}

#[cfg(test)]
mod tests {
    use axiolid_core::Point2;
    use axiolid_mesh_hidden_lines_contract::MeshRole::Sheet;

    use super::*;
    use crate::faces::testing::{p, plan, sheet, Setup};
    use axiolid_mesh::TriMesh;

    #[test]
    fn depth_ties_are_equal_only_for_coplanar_triangles() {
        // Triangles 0 and 2 are coplanar (z = 0); triangle 4 is a ramp that
        // meets z = 0 along y = 2.
        let ramp = TriMesh::new(
            vec![
                p(0.0, 0.0, -1.0),
                p(4.0, 0.0, -1.0),
                p(4.0, 4.0, 1.0),
                p(0.0, 4.0, 1.0),
            ],
            vec![0, 1, 2, 0, 2, 3],
        );
        let setup = Setup::new(
            &[
                (Sheet, sheet(0.0, 0.0, 4.0, 4.0, 0.0)),
                (Sheet, sheet(1.0, 1.0, 3.0, 3.0, 0.0)),
                (Sheet, ramp),
            ],
            plan(),
            None,
        );
        let mut work = setup.work(usize::MAX);
        let faces = setup.faces(&mut work);
        let plane = |t: usize| faces.planes[t].as_ref().expect("plane");
        let mut points = setup.points();
        let a = points.store.push_flat(Point2::new(1.5, 2.0)).expect("a");
        let b = points.store.push_flat(Point2::new(2.5, 2.0)).expect("b");
        let points = SidePoints::new(&points.store, [a, b], [None; 2]);
        let side = (&points, Side::Left);
        let mut escalations = 0;
        // Meshes: 0 -> triangles 0, 1; 1 -> 2, 3; 2 -> 4, 5.
        let coplanar = sign_at(side, &plane(0).in_front_of(plane(2)), &mut escalations);
        assert_eq!(coplanar.expect("sign"), Ordering::Equal);
        // Along y = 2 the ramp and the sheet agree on the line but not
        // beside it.
        let crossing =
            sign_at(side, &plane(0).in_front_of(plane(4)), &mut escalations).expect("sign");
        assert_ne!(crossing, Ordering::Equal);
        let reverse = sign_at(side, &plane(4).in_front_of(plane(0)), &mut escalations);
        assert_eq!(reverse.expect("sign"), crossing.reverse());
    }
}
