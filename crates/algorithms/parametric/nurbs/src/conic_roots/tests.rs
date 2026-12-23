//! The closed form against the Rolle chain, and against the line itself.

use super::*;
use crate::implicit_ops::{roots_along, trace_section_pcurves};
use axiolid_core::{Frame3, Point3, Vec3};
use axiolid_curve::Carrier;
use axiolid_surface::{Cone, Cylinder, Plane as PlaneSurface, Surface};

fn noise() -> impl FnMut() -> Scalar {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as Scalar / (1_u64 << 52) as Scalar - 1.0
    }
}

fn frame(origin: Point3, z: Vec3) -> Frame3 {
    let z = z.normalize();
    let x = z.any_orthonormal_vector();
    Frame3 {
        origin,
        x,
        y: z.cross(x),
        z,
    }
}

fn plane(origin: Point3, normal: Vec3) -> Surface {
    Surface::Plane(PlaneSurface {
        frame: frame(origin, normal),
    })
}

/// The stretches of the section of `surface` by `first` over `v` in `[lo, hi]`, with the
/// field of `second`.
fn stretches(
    surface: &Surface,
    first: &Surface,
    second: &Surface,
    (lo, hi): (Scalar, Scalar),
) -> (RuledCarrier, Vec<ImplicitCurve2>, Field2) {
    let carrier = crate::field::carrier_of(surface).unwrap();
    let curves =
        trace_section_pcurves(surface, first, (Point2::new(0.0, lo), Point2::new(TAU, hi)))
            .unwrap_or_default();
    let other = crate::field::section_field(&carrier, second).unwrap();
    let Carrier::Ruled(ruled) = carrier else {
        panic!("a ruled carrier")
    };
    (ruled, curves, other)
}

/// Random planes on cones and cylinders in random frames: where the closed form decides,
/// the chain that decides too finds the same roots, all simple, and it decides nearly
/// always.
#[test]
fn it_finds_what_the_chain_finds() {
    let mut random = noise();
    let mut vector = |scale: Scalar| Vec3::new(random(), random(), random()) * scale;
    let (mut decided, mut compared, mut roots) = (0, 0, 0);
    for case in 0..400 {
        let at = frame(vector(5.0), vector(1.0));
        let shape = vector(1.0);
        let radius = 0.3 + shape.x.abs();
        let surface = if case % 3 == 0 {
            Surface::Cylinder(Cylinder { frame: at, radius })
        } else {
            Surface::Cone(Cone {
                frame: at,
                radius,
                semi_angle: 0.9 * shape.y,
            })
        };
        let near = |v: Vec3| at.origin + v;
        let first = plane(near(vector(0.6)), vector(1.0));
        let second = plane(near(vector(0.6)), vector(1.0));
        let (carrier, curves, other) = stretches(&surface, &first, &second, (-3.0, 3.0));
        for own in &curves {
            let closed = own.closure(true, false).is_some();
            let chain = roots_along(own, &other, closed);
            let Some(found) = along_plane_section(&carrier, own, &other) else {
                continue;
            };
            decided += 1;
            roots += found.len();
            for &t in &found {
                let p = own.point(t).unwrap();
                assert!(other.value(p).abs() < 1e-9, "{case}: {t}");
            }
            let Ok(chain) = chain else { continue };
            compared += 1;
            assert_eq!(chain.len(), found.len(), "{case}: {chain:?} {found:?}");
            for ((t, m), &got) in chain.iter().zip(&found) {
                assert_eq!(*m, 1);
                assert!((t - got).abs() < 1e-7, "{case}: {t} {got}");
            }
        }
    }
    assert!(
        decided > 300 && compared > 300 && roots > 200,
        "{decided} {compared} {roots}"
    );
}

/// The planes `x = d` and `z = d` on a cone about `y` whose apex is at `y = 2` (#521): they
/// meet the cone at `sqrt 2 d` of its axis, on either side of the apex, and only the one on
/// the near nappe is on the wall below it. The chain decides none of them from a hundredth
/// of a millimetre on.
#[test]
fn planes_a_nanometre_past_an_apex_are_told_apart() {
    let slope = 0.75;
    let cone = Surface::Cone(Cone {
        frame: Frame3 {
            origin: Point3::ZERO,
            x: Vec3::Z,
            y: Vec3::X,
            z: Vec3::Y,
        },
        radius: 1.5,
        semi_angle: -(slope as Scalar).atan(),
    });
    for d in [1e-1, 1e-3, 1e-5, 1e-7, 1e-9] {
        let first = plane(Point3::new(d, 0.0, 0.0), Vec3::X);
        let second = plane(Point3::new(0.0, 0.0, d), Vec3::Z);
        let (carrier, curves, other) = stretches(&cone, &first, &second, (0.0, 3.0));
        let mut heights: Vec<Scalar> = curves
            .iter()
            .flat_map(|own| {
                along_plane_section(&carrier, own, &other)
                    .unwrap_or_else(|| panic!("{d}: undecided"))
                    .into_iter()
                    .map(|t| own.point(t).unwrap().y)
            })
            .collect();
        heights.sort_by(Scalar::total_cmp);
        let off = d * core::f64::consts::SQRT_2 / slope;
        assert_eq!(heights.len(), 2, "{d}: {heights:?}");
        for (got, want) in heights.iter().zip([2.0 - off, 2.0 + off]) {
            assert!((got - want).abs() < 1e-14 + 1e-6 * off, "{d}: {got} {want}");
        }
    }
}

/// A line that touches the cylinder, and planes that are nearly one, are the chain's to
/// decide; a line that misses it has no root.
#[test]
fn what_is_not_certain_is_left_to_the_chain() {
    let cylinder = Surface::Cylinder(Cylinder {
        frame: Frame3 {
            origin: Point3::ZERO,
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        },
        radius: 1.0,
    });
    let level = plane(Point3::ZERO, Vec3::Z);
    let along = |x: Scalar| {
        let other = plane(Point3::new(x, 0.0, 0.0), Vec3::X);
        let (carrier, curves, other) = stretches(&cylinder, &level, &other, (-1.0, 1.0));
        assert_eq!(curves.len(), 1);
        along_plane_section(&carrier, &curves[0], &other)
    };
    assert_eq!(along(1.0), None);
    assert_eq!(along(1.0 + 1e-15), None);
    assert_eq!(along(1.1), Some(Vec::new()));
    let two = along(0.5).unwrap();
    assert_eq!(two.len(), 2);
    // One plane twice, to rounding, is not decided, and two parallel ones do not meet.
    let beside = |z: Scalar, tilt: Scalar| {
        let other = plane(Point3::new(0.0, 0.0, z), Vec3::new(tilt, 0.0, 1.0));
        let (carrier, curves, other) = stretches(&cylinder, &level, &other, (-1.0, 1.0));
        along_plane_section(&carrier, &curves[0], &other)
    };
    assert_eq!(beside(0.0, 1e-16), None);
    assert_eq!(beside(1e-16, 0.0), None);
    assert_eq!(beside(1e-9, 0.0), Some(Vec::new()));
    assert_eq!(beside(0.5, 1e-16), Some(Vec::new()));
}

/// Two parallel planes a nanometre apart meet a cone's section nowhere.
#[test]
fn parallel_planes_have_no_root_along_a_cone() {
    let cone = Surface::Cone(Cone {
        frame: frame(Point3::new(1.0, -2.0, 0.5), Vec3::new(0.2, 0.3, 1.0)),
        radius: 1.5,
        semi_angle: -0.6,
    });
    let normal = Vec3::new(1.0, 0.1, 0.2).normalize();
    let first = plane(Point3::new(1.1, -2.0, 0.5), normal);
    for gap in [1e-9, 1.0, -0.4] {
        let second = plane(Point3::new(1.1, -2.0, 0.5) + normal * gap, normal);
        let (carrier, curves, other) = stretches(&cone, &first, &second, (0.0, 4.0));
        assert!(!curves.is_empty());
        for own in &curves {
            assert_eq!(
                along_plane_section(&carrier, own, &other),
                Some(Vec::new()),
                "{gap}"
            );
        }
    }
}

/// A line parallel to a ruling meets a cone once; its other root, at no finite height, is
/// off every stretch.
#[test]
fn a_line_parallel_to_a_ruling_meets_a_cone_once() {
    let cone = Surface::Cone(Cone {
        frame: Frame3 {
            origin: Point3::ZERO,
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        },
        radius: 1.0,
        semi_angle: core::f64::consts::FRAC_PI_4,
    });
    // `y = 0.25`, and the plane through the ruling's direction `(1, 0, 1)` at `x = z`: the
    // line `(w, 0.25, w)` meets `x^2 + y^2 = (1 + z)^2` where `0.0625 = 1 + 2 w`.
    let first = plane(Point3::new(0.0, 0.25, 0.0), Vec3::Y);
    let second = plane(Point3::ZERO, Vec3::new(1.0, 0.0, -1.0));
    let (carrier, curves, other) = stretches(&cone, &first, &second, (-0.9, 3.0));
    let found: Vec<Point2> = curves
        .iter()
        .flat_map(|own| {
            along_plane_section(&carrier, own, &other)
                .expect("decided")
                .into_iter()
                .map(|t| own.point(t).unwrap())
        })
        .collect();
    assert_eq!(found.len(), 1, "{found:?}");
    assert!((found[0].y + 0.46875).abs() < 1e-12, "{found:?}");
}

/// A root at the end of a stretch is reported there, and one past it is not.
#[test]
fn a_root_at_the_end_of_a_stretch_is_reported_at_it() {
    let cylinder = Surface::Cylinder(Cylinder {
        frame: Frame3 {
            origin: Point3::ZERO,
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        },
        radius: 1.0,
    });
    // `z = x` over a turn, cut to where `x` is between the roots of `x = 0.5`.
    let first = plane(Point3::ZERO, Vec3::new(1.0, 0.0, -1.0));
    let second = plane(Point3::new(0.5, 0.0, 0.0), Vec3::X);
    let (carrier, curves, other) = stretches(&cylinder, &first, &second, (-2.0, 2.0));
    let whole = &curves[0];
    let roots = along_plane_section(&carrier, whole, &other).unwrap();
    assert_eq!(roots.len(), 2);
    let between = whole.sub(roots[0], roots[1], None).unwrap();
    assert_eq!(
        along_plane_section(&carrier, &between, &other)
            .unwrap()
            .iter()
            .map(|t| (t / between.end()).round())
            .collect::<Vec<_>>(),
        [0.0, 1.0]
    );
    let inner = whole.sub(roots[0] + 1e-3, roots[1] - 1e-3, None).unwrap();
    assert_eq!(
        along_plane_section(&carrier, &inner, &other),
        Some(Vec::new())
    );
}

/// A stretch traced ten turns on has its roots ten turns on, and one longer than a turn,
/// which could pass a root twice, is left to the chain.
#[test]
fn a_stretch_is_read_on_its_own_turns() {
    let cylinder = Surface::Cylinder(Cylinder {
        frame: frame(Point3::ZERO, Vec3::Z),
        radius: 1.0,
    });
    let first = plane(Point3::ZERO, Vec3::new(1.0, 0.0, -1.0));
    let second = plane(Point3::new(0.5, 0.0, 0.0), Vec3::X);
    let (carrier, curves, other) = stretches(&cylinder, &first, &second, (-2.0, 2.0));
    let own = &curves[0];
    let roots = along_plane_section(&carrier, own, &other).unwrap();
    let shifted = |own: &ImplicitCurve2, turns: Scalar| {
        let mut own = own.clone();
        for cell in &mut own.cells {
            match cell.axis {
                Axis::U => {
                    cell.from += turns * TAU;
                    cell.to += turns * TAU;
                }
                Axis::V => {
                    cell.low += turns * TAU;
                    cell.high += turns * TAU;
                }
            }
        }
        own
    };
    for turns in [-10.0, -1.0, 10.0] {
        let there = along_plane_section(&carrier, &shifted(own, turns), &other).unwrap();
        assert_eq!(there.len(), 2, "{turns}");
        for (a, b) in there.iter().zip(&roots) {
            assert!((a - b).abs() < 1e-9, "{turns}: {a} {b}");
        }
    }
    let onwards = (own.point(own.end()).unwrap().x - own.point(0.0).unwrap().x).signum();
    let mut twice = own.clone();
    twice.cells.extend(shifted(own, onwards).cells);
    assert_eq!(along_plane_section(&carrier, &twice, &other), None);
}

/// The level section of the unit cylinder, and the section by `x = 0.5`'s field.
fn level_section() -> (RuledCarrier, ImplicitCurve2, Field2) {
    let cylinder = Surface::Cylinder(Cylinder {
        frame: frame(Point3::ZERO, Vec3::Z),
        radius: 1.0,
    });
    let level = plane(Point3::ZERO, Vec3::Z);
    let second = plane(Point3::new(0.5, 0.0, 0.0), Vec3::X);
    let (carrier, mut curves, other) = stretches(&cylinder, &level, &second, (-1.0, 1.0));
    (carrier, curves.remove(0), other)
}

/// What is not two planes on a round cone or a cylinder, along whole cells, is not read as
/// if it were.
#[test]
fn only_planes_on_a_round_carrier_are_read() {
    let (cylinder, own, other) = level_section();
    assert!(along_plane_section(&cylinder, &own, &other).is_some());
    let Field2::Series(series) = &other else {
        panic!("a series")
    };
    // A harmonic that grows along a cylinder.
    let mut growing = series.clone();
    growing.coefficients[1].resize(2, 0.0);
    growing.coefficients[1][1] = 0.3;
    assert_eq!(
        along_plane_section(&cylinder, &own, &Field2::Series(growing)),
        None
    );
    // A stretch that runs into a crossing on a bridge.
    let mut bridged = own.clone();
    bridged.cells.last_mut().unwrap().bridge = Some((0.0, 0.0));
    assert_eq!(along_plane_section(&cylinder, &bridged, &other), None);

    let cone = Surface::Cone(Cone {
        frame: frame(Point3::ZERO, Vec3::Z),
        radius: 1.0,
        semi_angle: 0.5,
    });
    let level = plane(Point3::ZERO, Vec3::Z);
    let second = plane(Point3::new(0.5, 0.0, 0.0), Vec3::X);
    let (carrier, curves, other) = stretches(&cone, &level, &second, (-1.0, 1.0));
    assert!(along_plane_section(&carrier, &curves[0], &other).is_some());
    let mut elliptic = carrier;
    elliptic.y_radius = 1.2;
    assert_eq!(along_plane_section(&elliptic, &curves[0], &other), None);
    // A harmonic whose two parts are of two cones.
    let Field2::Series(mut two) = other else {
        panic!("a series")
    };
    let harmonic = if two.coefficients[1][0].abs() > 0.1 {
        1
    } else {
        2
    };
    two.coefficients[harmonic][0] *= 1.1;
    assert_eq!(
        along_plane_section(&carrier, &curves[0], &Field2::Series(two)),
        None
    );
}

/// Two planes parallel to rounding that meet a kilometre up are not apart.
#[test]
fn nearly_parallel_planes_that_meet_on_the_stretch_are_not_apart() {
    let cylinder = Surface::Cylinder(Cylinder {
        frame: frame(Point3::ZERO, Vec3::Z),
        radius: 1.0,
    });
    let first = plane(Point3::new(0.5, 0.0, 0.0), Vec3::X);
    let second = plane(
        Point3::new(0.5 + 1e-12, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 3e-15),
    );
    let (carrier, curves, other) = stretches(&cylinder, &first, &second, (-1e3, 1e3));
    assert!(!curves.is_empty());
    for own in &curves {
        assert_eq!(along_plane_section(&carrier, own, &other), None);
    }
}

/// The plane tangent to a cone along a ruling touches every section that crosses the
/// ruling: a double root, which is the chain's.
#[test]
fn a_tangent_plane_of_a_cone_is_left_to_the_chain() {
    let cone = Surface::Cone(Cone {
        frame: frame(Point3::ZERO, Vec3::Z),
        radius: 1.0,
        semi_angle: core::f64::consts::FRAC_PI_4,
    });
    let first = plane(Point3::new(0.0, 0.0, 0.2), Vec3::new(-0.1, -0.3, 1.0));
    let tangent = plane(Point3::X, Vec3::new(1.0, 0.0, -1.0));
    let (carrier, curves, other) = stretches(&cone, &first, &tangent, (-0.9, 3.0));
    assert!(!curves.is_empty());
    for own in &curves {
        assert_eq!(along_plane_section(&carrier, own, &other), None);
    }
}

/// The other root of a line parallel to a ruling is past every point of a stretch, but not
/// of one as tall as the rounding of the line's direction reaches.
#[test]
fn a_line_parallel_to_a_ruling_is_not_followed_past_its_rounding() {
    let cone = Surface::Cone(Cone {
        frame: frame(Point3::ZERO, Vec3::Z),
        radius: 1.0,
        semi_angle: core::f64::consts::FRAC_PI_4,
    });
    let first = plane(Point3::new(0.0, 0.25, 0.0), Vec3::Y);
    let second = plane(Point3::ZERO, Vec3::new(1.0, 0.0, -1.0));
    let (carrier, curves, other) = stretches(&cone, &first, &second, (-0.9, 3.0));
    let own = curves
        .iter()
        .find(|own| along_plane_section(&carrier, own, &other).is_some_and(|r| r.len() == 1))
        .expect("the stretch with the root");
    let root = along_plane_section(&carrier, own, &other).unwrap()[0];
    let mut tall = own.clone();
    let far = tall
        .cells
        .iter_mut()
        .enumerate()
        .find(|(i, cell)| cell.axis == Axis::U && (*i as Scalar + 0.5 - root).abs() > 1.0)
        .expect("a cell without the root")
        .1;
    far.high = 1e18;
    assert_eq!(along_plane_section(&carrier, &tall, &other), None);
}

/// A place is on the stretch, or off it, only where its error leaves no doubt.
#[test]
fn a_place_in_doubt_is_no_place() {
    let (carrier, own, _) = level_section();
    let (sin, cos) = 1.0_f64.sin_cos();
    let at = |z: Scalar, across: Scalar, up: Scalar| {
        let q = [
            I::around(cos, across),
            I::around(sin, across),
            I::around(z, up),
        ];
        place(&carrier, &own, q)
    };
    assert!(matches!(at(0.0, 1e-12, 1e-12), Some(Some(_))));
    assert_eq!(at(0.1, 1e-12, 1e-12), Some(None));
    // Beside the curve by less than a point off it is.
    assert_eq!(at(1e-8, 1e-12, 1e-12), None);
    // Of no certain height, and of no certain direction.
    assert_eq!(at(0.0, 1e-12, 0.1), None);
    assert_eq!(at(0.0, 0.01, 1e-12), None);
}
