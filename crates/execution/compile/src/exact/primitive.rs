//! Exact B-reps of primitives (#559), where the mesh compiler puts them.
//!
//! A block and a cylinder are extrusions, a cone, a sphere and a torus full
//! turns, and a pyramid and a wedge bodies of flat faces. A turn is made
//! about `y` in the profile's plane and stood up onto `z`, which only swaps
//! coordinates and so rounds nothing.

use axiolid_brep::ExactBRep;
use axiolid_construct::extrude::extrude_profile_exact;
use axiolid_construct::revolve_exact::revolve_profile_exact;
use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::{
    Frame2, Interval, Mat3, Point2, Point3, Scalar, Tolerance, Transform3, Vec2, Vec3,
};
use axiolid_curve::{Circle2, Curve2, Line2};
use axiolid_primitive::Primitive;
use axiolid_profile::{
    CircleProfile, Contour, ContourProfile, Profile, ProfileSegment, RectangleProfile,
};

use super::{polyhedral, remap_construction_error, unsupported};

/// The exact body of a primitive.
pub(super) fn compile(primitive: &Primitive, tolerance: Tolerance) -> GeomResult<ExactBRep> {
    match *primitive {
        Primitive::Block { x, y, z } => {
            let section = Profile::Rectangle(RectangleProfile {
                x: positive(x, "block x")?,
                y: positive(y, "block y")?,
                thickness: None,
                outer_radius: None,
                inner_radius: None,
            });
            let z = positive(z, "block z")?;
            let block = extrude_profile_exact(&section, Vec3::Z, z, tolerance)
                .map_err(remap_construction_error)?;
            moved(&block, Transform3::from_translation(Vec3::Z * (-0.5 * z)))
        }
        Primitive::Cylinder { radius, height } => {
            let section = circle(positive(radius, "cylinder radius")?);
            let height = positive(height, "cylinder height")?;
            extrude_profile_exact(&section, Vec3::Z, height, tolerance)
                .map_err(remap_construction_error)
        }
        Primitive::Cone { radius, height } => {
            let radius = positive(radius, "cone radius")?;
            let height = positive(height, "cone height")?;
            let corners = [
                Point2::ZERO,
                Point2::new(radius, 0.0),
                Point2::new(0.0, height),
            ];
            let sides = (0..3).map(|k| line(corners[k], corners[(k + 1) % 3]));
            turned(&outline(sides.collect()), Point3::ZERO, tolerance)
        }
        Primitive::Sphere { radius } => {
            let radius = positive(radius, "sphere radius")?;
            let quarter = core::f64::consts::FRAC_PI_2;
            let round = ProfileSegment {
                curve: Curve2::Circle(Circle2 {
                    frame: Frame2 {
                        origin: Point2::ZERO,
                        x: Vec2::X,
                        y: Vec2::Y,
                    },
                    radius,
                }),
                domain: Interval::new(-quarter, quarter),
                same_sense: true,
            };
            let axis = line(Point2::new(0.0, radius), Point2::new(0.0, -radius));
            turned(&outline(vec![round, axis]), Point3::ZERO, tolerance)
        }
        Primitive::Torus {
            major_radius,
            minor_radius,
        } => {
            let major = positive(major_radius, "torus major radius")?;
            let minor = positive(minor_radius, "torus minor radius")?;
            if minor >= major {
                return Err(GeomError::InvalidInput(format!(
                    "torus minor radius {minor} must be below major radius {major}"
                )));
            }
            let axis = Point3::new(-major, 0.0, 0.0);
            let ring = turned(&circle(minor), axis, tolerance)?;
            moved(&ring, Transform3::from_translation(Vec3::X * major))
        }
        Primitive::Pyramid { x, y, height } => {
            let (x, y) = (positive(x, "pyramid x")?, positive(y, "pyramid y")?);
            let height = positive(height, "pyramid height")?;
            let base = [[-0.5 * x, 0.5 * x], [-0.5 * y, 0.5 * y]];
            tapered(base, [[0.0; 2]; 2], height)
        }
        Primitive::Wedge {
            x,
            y,
            height,
            top_x_min,
            top_x_max,
            top_y_min,
            top_y_max,
        } => {
            let (x, y) = (positive(x, "wedge x")?, positive(y, "wedge y")?);
            let height = positive(height, "wedge height")?;
            let top = [[top_x_min, top_x_max], [top_y_min, top_y_max]];
            if !top
                .iter()
                .all(|[a, b]| a.is_finite() && b.is_finite() && a <= b)
            {
                return Err(GeomError::InvalidInput(format!(
                    "wedge top must be finite with min <= max, got x {top_x_min}..{top_x_max}, \
                     y {top_y_min}..{top_y_max}"
                )));
            }
            tapered([[0.0, x], [0.0, y]], top, height)
        }
        // Non-exhaustive: a new family is refused until it is built here.
        _ => Err(unsupported("primitive")),
    }
}

fn positive(value: Scalar, what: &str) -> GeomResult<Scalar> {
    if value.is_finite() && value > 0.0 {
        Ok(value)
    } else {
        Err(GeomError::InvalidInput(format!(
            "{what} must be positive and finite, got {value}"
        )))
    }
}

fn circle(radius: Scalar) -> Profile {
    Profile::Circle(CircleProfile {
        radius,
        thickness: None,
    })
}

fn line(from: Point2, to: Point2) -> ProfileSegment {
    ProfileSegment {
        curve: Curve2::Line(Line2 {
            origin: from,
            direction: to - from,
        }),
        domain: Interval::UNIT,
        same_sense: true,
    }
}

fn outline(segments: Vec<ProfileSegment>) -> Profile {
    Profile::Contour(ContourProfile {
        outer: Contour::new(segments),
        holes: Vec::new(),
    })
}

fn moved(solid: &ExactBRep, by: Transform3) -> GeomResult<ExactBRep> {
    solid
        .transformed(&by)
        .map_err(|error| GeomError::InvalidInput(format!("primitive: {error}")))
}

/// A full turn about `y` through `axis`, stood up onto `z`.
fn turned(section: &Profile, axis: Point3, tolerance: Tolerance) -> GeomResult<ExactBRep> {
    let round = core::f64::consts::TAU;
    let solid = revolve_profile_exact(section, axis, Vec3::Y, round, tolerance)
        .map_err(remap_construction_error)?;
    let up = Mat3::from_cols(Vec3::X, Vec3::Z, -Vec3::Y);
    moved(&solid, Transform3::from_mat3(up))
}

/// The body between a rectangle at `z = 0` and one at `height`, the upper
/// perhaps a segment or a point; each is `[[x, x], [y, y]]`.
fn tapered(base: [[Scalar; 2]; 2], top: [[Scalar; 2]; 2], height: Scalar) -> GeomResult<ExactBRep> {
    let mut positions: Vec<Point3> = Vec::with_capacity(8);
    let mut corners = [0_u32; 8];
    for (k, corner) in corners.iter_mut().enumerate() {
        let ([x, y], z) = if k < 4 { (base, 0.0) } else { (top, height) };
        let p = Point3::new(x[usize::from(matches!(k % 4, 1 | 2))], y[k % 4 / 2], z);
        // A top that is no rectangle has corners in one place.
        let at = positions.iter().position(|q| *q == p);
        *corner = at.unwrap_or(positions.len()) as u32;
        if at.is_none() {
            positions.push(p);
        }
    }
    const FACES: [[usize; 4]; 6] = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    let mut rings = Vec::with_capacity(6);
    for face in FACES {
        let mut ring: Vec<u32> = face.iter().map(|&k| corners[k]).collect();
        ring.dedup();
        if ring.len() > 1 && ring.first() == ring.last() {
            ring.pop();
        }
        if ring.len() > 2 {
            rings.push(ring);
        }
    }
    polyhedral::from_rings(&positions, &rings)
}
