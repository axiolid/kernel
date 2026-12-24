//! The view's affine map and the per-vertex view-space data.
//!
//! A model point `p` maps to `U = (p - o)·x`, `V = (p - o)·y`, depth
//! `W = (p - o)·z`: exact polynomials of the binary64 inputs. Every vertex
//! keeps its exact value (the exact tier) and an enclosure (bounding boxes
//! only; a decision never reads the enclosure directly). The image of an
//! orthographic vertex is `(U, V)`; that of a perspective vertex, the eye
//! being the origin, is `(U, V) / -W` (ADR 0107).

use axiolid_contracts::{BackendId, GeomError, Operation};
use axiolid_core::{Frame3, Point3};
use axiolid_exact::{Arith, Dyadic, Enclosed, Interval};
use axiolid_guarantees::Sign;
use axiolid_mesh_hidden_lines_contract::{ClipPlane, HiddenLineError, View, ViewProjection};

/// The refusal of a view this crate does not draw, by name. The providers
/// leave `supports_projection` and `supports_clip` at their defaults, so a registry does not reach
/// them with such a view (ADR 0107); a direct call is refused here.
pub(crate) fn require_plain(
    view: &View,
    backend: BackendId,
    operation: Operation,
) -> Result<(), HiddenLineError> {
    let input = if view.projection != ViewProjection::Orthographic {
        "perspective view"
    } else if view.clip.is_some() {
        "view with a clip plane"
    } else {
        return Ok(());
    };
    Err(GeomError::UnsupportedInput {
        backend,
        operation,
        input,
    }
    .into())
}

/// One vertex in view space.
///
/// The exact coordinates are homogeneous (ADR 0107): `[U, V, W, h]` stands
/// for the point `(U / h, V / h, W / h)`. The first three are the view
/// coordinates themselves. An orthographic view has `h = 1`; a perspective
/// view has `h = -W`, so the point is its central projection onto the plane
/// `W = -1` and `U / h`, `V / h` are the image coordinates.
///
/// A constructed point ([`Vert::constructed`]) is rational: its coordinates
/// are `U`, `V`, `W` over its `scale`, and all four are given times it. It is
/// an end of an edge only, never a corner of a triangle.
#[derive(Debug, Clone)]
pub(crate) struct Vert {
    /// Exact `[U, V, W, h]`, times `scale` where there is one.
    pub exact: [Enclosed; 4],
    /// The positive common denominator of a constructed point; `None` for one.
    pub scale: Option<Enclosed>,
    /// Sound enclosures of the image coordinates and the depth: `[U, V, W]`
    /// of an orthographic vertex, `[U / h, V / h, W]` of a perspective one
    /// (the whole line for the image when `h` is not certainly positive).
    pub enc: [Interval; 3],
}

/// The homogeneous weight of an orthographic vertex.
pub(crate) fn one() -> Enclosed {
    Dyadic::from_parts(1.into(), 0).into()
}

/// `[U, V, W]` of `p` evaluated in arithmetic `T`.
pub(crate) fn project<T: Arith>(p: Point3, frame: &Frame3) -> [T; 3] {
    let d = [
        T::from_f64(p.x).sub(&T::from_f64(frame.origin.x)),
        T::from_f64(p.y).sub(&T::from_f64(frame.origin.y)),
        T::from_f64(p.z).sub(&T::from_f64(frame.origin.z)),
    ];
    let along = |axis: axiolid_core::Vec3| {
        d[0].mul(&T::from_f64(axis.x))
            .add(&d[1].mul(&T::from_f64(axis.y)))
            .add(&d[2].mul(&T::from_f64(axis.z)))
    };
    [along(frame.x), along(frame.y), along(frame.z)]
}

impl Vert {
    /// Whether the weight `h` is exactly one, as in every orthographic view.
    pub(crate) fn is_affine(&self) -> bool {
        // A point enclosure holds one value, so this is exact.
        self.exact[3].enclosure() == Interval::point(1.0)
    }

    /// The coordinate `axis` (0 to 2) as an affine value `U`, `V` or `W`.
    ///
    /// TODO(#387): the visible-face path reads the image coordinates as if
    /// `h` were one (P4). The assertion makes a perspective vertex fail in a
    /// debug build there, and the hidden-line path never calls this for one.
    pub(crate) fn affine(&self, axis: usize) -> &Enclosed {
        debug_assert!(self.is_affine(), "a site that assumes h == 1 met h != 1");
        &self.exact[axis]
    }

    /// The view-space vertex for a finite model point.
    pub(crate) fn new(p: Point3, frame: &Frame3) -> Self {
        let exact = project::<Dyadic>(p, frame).map(Enclosed::new);
        let enc = exact.each_ref().map(Enclosed::enclosure);
        let [u, v, w] = exact;
        Self {
            exact: [u, v, w, one()],
            scale: None,
            enc,
        }
    }

    /// The point `space / scale` of view space, `scale` positive.
    pub(crate) fn constructed(space: [Dyadic; 3], scale: Dyadic, perspective: bool) -> Self {
        let [u, v, w] = space;
        let h = if perspective { w.neg() } else { scale.clone() };
        let exact = [u, v, w, h].map(Enclosed::new);
        let scale = Enclosed::new(scale);
        let over = |x: &Enclosed, by: &Enclosed| {
            if by.enclosure().lo() > 0.0 {
                x.enclosure().quotient(by.enclosure())
            } else {
                Interval::WHOLE
            }
        };
        let enc = [
            over(&exact[0], &exact[3]),
            over(&exact[1], &exact[3]),
            over(&exact[2], &scale),
        ];
        Self {
            exact,
            scale: Some(scale),
            enc,
        }
    }

    /// The view-space vertex for a finite model point of a perspective view:
    /// `h = -W`, which is positive exactly where the point is in front of the
    /// eye.
    pub(crate) fn perspective(p: Point3, frame: &Frame3) -> Self {
        let [u, v, w] = project::<Dyadic>(p, frame);
        let exact = [u, v, w.clone(), w.neg()].map(Enclosed::new);
        let h_enc = exact[3].enclosure();
        let image = |x: &Enclosed| {
            if h_enc.lo() > 0.0 {
                x.enclosure().quotient(h_enc)
            } else {
                Interval::WHOLE
            }
        };
        let enc = [image(&exact[0]), image(&exact[1]), exact[2].enclosure()];
        Self {
            exact,
            scale: None,
            enc,
        }
    }

    /// A clip plane as a row of the vertex list, which every sign question
    /// reads: `[n, d]` with `g(X) = d - n·X`, positive on the kept side.
    ///
    /// The view's axes are orthonormal only but for rounding, so the plane's
    /// normal is written in them exactly, times their positive determinant.
    pub(crate) fn clip_plane(clip: &ClipPlane, frame: &Frame3) -> Self {
        let vector = |v: axiolid_core::Vec3| [v.x, v.y, v.z].map(Dyadic::from_f64);
        let cross = |a: &[Dyadic; 3], b: &[Dyadic; 3]| {
            [(1, 2), (2, 0), (0, 1)].map(|(i, j)| a[i].mul(&b[j]).sub(&a[j].mul(&b[i])))
        };
        let dot = |a: &[Dyadic; 3], b: &[Dyadic; 3]| {
            a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
        };
        let (x, y, z) = (vector(frame.x), vector(frame.y), vector(frame.z));
        let normal = vector(clip.normal);
        let (yz, zx, xy) = (cross(&y, &z), cross(&z, &x), cross(&x, &y));
        let whole = dot(&x, &yz);
        let (at, eye) = (vector(clip.point), vector(frame.origin));
        let from_eye = [0, 1, 2].map(|k| at[k].sub(&eye[k]));
        let exact = [
            dot(&normal, &yz),
            dot(&normal, &zx),
            dot(&normal, &xy),
            whole.mul(&dot(&normal, &from_eye)),
        ]
        .map(Enclosed::new);
        Self {
            exact,
            scale: None,
            enc: [Interval::WHOLE; 3],
        }
    }

    /// Whether the clip plane in this row is seen from its removed side. Only
    /// then can what lies in front of a kept point be removed.
    pub(crate) fn faces_viewer(&self, perspective: bool) -> bool {
        if perspective {
            self.exact[3].value().sign() == Some(Sign::Negative)
        } else {
            self.exact[2].value().sign() == Some(Sign::Positive)
        }
    }

    /// The vertex of `p` in `view`.
    pub(crate) fn in_view(p: Point3, view: &View) -> Self {
        match view.projection {
            ViewProjection::Perspective => Self::perspective(p, &view.frame),
            _ => Self::new(p, &view.frame),
        }
    }
}

/// A closed box in view space, enclosing a set of vertices.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Bounds {
    pub lo: [f64; 3],
    pub hi: [f64; 3],
}

impl Bounds {
    /// The box around both.
    pub(crate) fn union(&self, other: &Self) -> Self {
        let mut all = *self;
        for axis in 0..3 {
            all.lo[axis] = all.lo[axis].min(other.lo[axis]);
            all.hi[axis] = all.hi[axis].max(other.hi[axis]);
        }
        all
    }

    /// Whether the closed boxes share a point.
    pub(crate) fn overlaps(&self, other: &Self) -> bool {
        (0..3).all(|axis| self.lo[axis] <= other.hi[axis] && other.lo[axis] <= self.hi[axis])
    }

    /// The box enclosing `ids`; `ids` is never empty.
    pub(crate) fn of(verts: &[Vert], ids: &[u32]) -> Self {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for &id in ids {
            for axis in 0..3 {
                let e = verts[id as usize].enc[axis];
                lo[axis] = lo[axis].min(e.lo());
                hi[axis] = hi[axis].max(e.hi());
            }
        }
        Self { lo, hi }
    }

    /// Whether the image rectangles share a point (closed).
    pub(crate) fn image_overlaps(&self, other: &Self) -> bool {
        self.lo[0] <= other.hi[0]
            && other.lo[0] <= self.hi[0]
            && self.lo[1] <= other.hi[1]
            && other.lo[1] <= self.hi[1]
    }
}
