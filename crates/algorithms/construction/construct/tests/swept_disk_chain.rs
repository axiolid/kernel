//! Exact swept disks along chains (#122): their volume is the disk's area by the length of the chain, and
//! their area the disk's girth by it, and the caps (Pappus), whatever the bends.

use std::f64::consts::{FRAC_PI_2, PI};

use axiolid_brep_audit::geometric_audit;
use axiolid_construct::pipe::{pipe_plan, PathPiece};
use axiolid_construct::swept_disk_chain::{swept_disk_along_chain_exact, DiskChain};
use axiolid_contracts::{GeomError, GeomResult};
use axiolid_core::{Mat3, Point3, Scalar, Tolerance, Vec3};
use axiolid_measure::exact_properties;

const TOL: Tolerance = Tolerance::METRE;

/// A chain laid out step by step: straight on, or round a bend of a radius about an axis.
struct Path {
    at: Point3,
    along: Vec3,
    pieces: Vec<PathPiece>,
    long: Scalar,
}

impl Path {
    fn new(at: Point3, along: Vec3) -> Self {
        Self {
            at,
            along: along.normalize(),
            pieces: Vec::new(),
            long: 0.0,
        }
    }

    fn on(mut self, long: Scalar) -> Self {
        let end = self.at + self.along * long;
        self.pieces.push(PathPiece::Segment {
            start: self.at,
            end,
        });
        (self.at, self.long) = (end, self.long + long);
        self
    }

    /// On another way from here, by a corner.
    fn turn(mut self, along: Vec3) -> Self {
        self.along = along.normalize();
        self
    }

    /// To the left about `axis` for a turn over zero.
    fn bend(mut self, axis: Vec3, radius: Scalar, angle: Scalar) -> Self {
        let axis = (axis - self.along * axis.dot(self.along)).normalize();
        let centre = self.at + axis.cross(self.along) * radius * angle.signum();
        self.pieces.push(PathPiece::Arc {
            centre,
            axis,
            start: self.at,
            angle,
        });
        let by = Mat3::from_axis_angle(axis, angle);
        self.at = centre + by * (self.at - centre);
        self.along = by * self.along;
        self.long += radius * angle.abs();
        self
    }

    fn sweep(&self, closed: bool, radius: Scalar, bore: Option<Scalar>) -> GeomResult<DiskChain> {
        swept_disk_along_chain_exact(&self.pieces, closed, radius, bore, TOL)
    }
}

fn check(what: &str, path: &Path, closed: bool, radius: Scalar, bore: Option<Scalar>) {
    let chain = path
        .sweep(closed, radius, bore)
        .unwrap_or_else(|e| panic!("{what}: {e}"));
    let solid = &chain.solid;
    let audit = geometric_audit(solid, TOL);
    assert!(audit.is_consistent(), "{what}: {:?}", audit.defects());
    let walls = 2 * path.pieces.len() * (1 + usize::from(bore.is_some()));
    let caps = if closed { 0 } else { 2 };
    assert_eq!(solid.topology().faces().len(), walls + caps, "{what}");
    let inner = bore.unwrap_or(0.0);
    let disk = PI * (radius * radius - inner * inner);
    let girth = 2.0 * PI * (radius + inner);
    let (volume, area) = (disk * path.long, girth * path.long + caps as Scalar * disk);
    let got = exact_properties(solid, TOL).expect("measured");
    assert!(
        (got.signed_volume / volume - 1.0).abs() < 1e-9,
        "{what}: {got:?} {volume}"
    );
    assert!(
        (got.area / area - 1.0).abs() < 1e-7,
        "{what}: {got:?} {area}"
    );
    assert!(chain.moved < 1e-11, "{what}: {}", chain.moved);
}

fn hook() -> Path {
    Path::new(Point3::new(1.0, 2.0, 3.0), Vec3::X)
        .on(1.0)
        .bend(Vec3::Z, 0.1, FRAC_PI_2)
        .on(0.6)
        .bend(Vec3::Z, 0.05, PI)
        .on(0.2)
}

#[test]
fn bent_bars_have_the_volume_of_their_length() {
    check("hook", &hook(), false, 0.01, None);
    check("pipe", &hook(), false, 0.03, Some(0.02));
    // Out of a plane, right and left, by angles that are not round, and two bends in a row.
    let odd = Path::new(Point3::new(-300.0, 40.0, 5.0), Vec3::new(1.0, 2.0, -0.5))
        .on(0.7)
        .bend(Vec3::new(0.3, -0.2, 1.0), 0.2, 0.8)
        .bend(Vec3::new(1.0, 0.1, 0.4), 0.15, -1.9)
        .on(0.4)
        .bend(Vec3::new(-0.6, 1.0, 0.2), 0.3, 4.0);
    check("odd", &odd, false, 0.02, None);
    check("odd pipe", &odd, false, 0.02, Some(0.013));
    // Two segments in one line, and one alone.
    check(
        "line",
        &Path::new(Point3::ZERO, Vec3::Y).on(1.0).on(0.5),
        false,
        0.1,
        None,
    );
    check(
        "one",
        &Path::new(Point3::ZERO, Vec3::Y).on(1.0),
        false,
        0.1,
        Some(0.05),
    );
}

/// Corners are mitred: what one side loses the other gains.
#[test]
fn corners_are_mitred() {
    let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
    let zigzag = Path::new(Point3::new(3.0, -1.0, 7.0), x)
        .on(0.5)
        .turn(y)
        .on(0.4)
        .turn(Vec3::new(1.0, 0.3, 2.0))
        .on(0.7)
        .turn(Vec3::new(-0.8, 0.5, 0.4))
        .on(0.6);
    check("zigzag", &zigzag, false, 0.03, None);
    check("angled pipe", &zigzag, false, 0.05, Some(0.04));
    // With a bend further on, and a corner after it.
    let both = Path::new(Point3::ZERO, z)
        .on(0.5)
        .turn(Vec3::new(1.0, 0.0, 1.0))
        .on(0.5)
        .bend(y, 0.2, 1.3)
        .on(0.5)
        .turn(y)
        .on(0.5);
    check("corner and bend", &both, false, 0.04, Some(0.01));
    // Frames of four sides, and one round a cube, which brings the disk back as it was.
    let mut frame = Path::new(Point3::new(1.0, 1.0, 0.0), x);
    for (way, long) in [(x, 0.8), (z, 0.5), (-x, 0.8), (-z, 0.5)] {
        frame = frame.turn(way).on(long);
    }
    check("frame", &frame, true, 0.02, None);
    check("hollow frame", &frame, true, 0.05, Some(0.03));
    let mut cube = Path::new(Point3::ZERO, x);
    for way in [x, y, z, -x, -y, -z] {
        cube = cube.turn(way).on(1.0);
    }
    check("round a cube", &cube, true, 0.03, None);
}

#[test]
fn stirrups_close_without_caps() {
    let mut stirrup = Path::new(Point3::new(0.1, 0.0, 0.0), Vec3::X);
    for long in [0.3, 0.5, 0.3, 0.5] {
        stirrup = stirrup.on(long).bend(Vec3::Z, 0.04, FRAC_PI_2);
    }
    check("stirrup", &stirrup, true, 0.006, None);
    check("hollow stirrup", &stirrup, true, 0.02, Some(0.01));
    let two = Path::new(Point3::ZERO, Vec3::X)
        .bend(Vec3::Y, 0.5, PI)
        .bend(Vec3::Y, 0.5, PI);
    check("ring of two", &two, true, 0.1, None);
}

#[test]
fn what_is_no_smooth_chain_is_refused() {
    let named = |result: GeomResult<DiskChain>, what: &str| match result {
        Err(GeomError::UnsupportedInput { input, .. }) => assert!(input.contains(what), "{input}"),
        Err(GeomError::InvalidInput(text)) => assert!(text.contains(what), "{text}"),
        other => panic!("{what}: {other:?}"),
    };
    let line = || Path::new(Point3::ZERO, Vec3::X).on(1.0);
    let beside = line().turn(Vec3::Y).bend(Vec3::Z, 0.5, 1.0);
    named(beside.sweep(false, 0.1, None), "corner beside an arc");
    let beside = line().bend(Vec3::Z, 0.5, 1.0).turn(Vec3::Z).on(1.0);
    named(beside.sweep(false, 0.1, None), "corner beside an arc");
    named(
        line().turn(-Vec3::X).on(0.5).sweep(false, 0.1, None),
        "turns back",
    );
    // The mitres of two corners a right angle each reach in by the radius on one side.
    let step = |long: Scalar| line().turn(Vec3::Y).on(long).turn(-Vec3::X).on(1.0);
    named(step(0.19).sweep(false, 0.1, None), "mitres meet");
    assert!(step(0.21).sweep(false, 0.1, None).is_ok());
    let mut gap = Path::new(Point3::ZERO, Vec3::X).on(1.0);
    gap.at.x += 0.01;
    named(gap.on(1.0).sweep(false, 0.1, None), "gap");
    named(hook().sweep(false, 0.05, None), "axis");
    named(hook().sweep(true, 0.01, None), "gap");
    named(hook().sweep(false, 0.01, Some(0.02)), "inner radius");
    named(hook().sweep(false, 0.0, None), "radius");
    named(
        swept_disk_along_chain_exact(&[], false, 0.1, None, TOL),
        "pieces",
    );
    // An open turn of three quarters, closed by nothing but its ends' place, has a corner there.
    let mut open = Path::new(Point3::ZERO, Vec3::X);
    for _ in 0..3 {
        open = open.on(1.0).bend(Vec3::Z, 0.2, FRAC_PI_2);
    }
    let first = open.pieces[0].start_point();
    let last = PathPiece::Segment {
        start: open.at,
        end: first,
    };
    open.pieces.push(last);
    named(open.sweep(true, 0.01, None), "corner beside an arc");
}

/// Joints that turn or part by less than the tolerance are taken, and by how much is told.
#[test]
fn joints_within_the_tolerance_are_told() {
    let radius = 0.02;
    let mut bar = Path::new(Point3::ZERO, Vec3::X).on(1.0);
    bar.along = Vec3::new(1.0, 1e-5, 0.0).normalize();
    let turned = bar.on(1.0).sweep(false, radius, None).expect("a bar");
    assert!(
        (turned.moved / (radius * 1e-5) - 1.0).abs() < 1e-3,
        "{}",
        turned.moved
    );
    let mut bar = Path::new(Point3::ZERO, Vec3::X).on(1.0);
    bar.at.y += 3e-7;
    let parted = bar.on(1.0).sweep(false, radius, None).expect("a bar");
    assert!((parted.moved - 3e-7).abs() < 1e-12, "{}", parted.moved);
}

/// Round a loop out of a plane the disk mostly comes back turned, and its walls would not meet.
#[test]
fn loops_that_turn_the_disk_are_refused() {
    // Along three edges of a cube and back across it, the corners rounded.
    let corners = [Vec3::ZERO, Vec3::X, Vec3::new(1.0, 1.0, 0.0), Vec3::ONE];
    let sides: Vec<PathPiece> = (0..4)
        .map(|k| PathPiece::Segment {
            start: corners[k],
            end: corners[(k + 1) % 4],
        })
        .collect();
    let plan = pipe_plan(&sides, true, 0.02, None, Some(0.1), 1e-3).expect("a plan");
    assert!(plan.twist.abs() > 0.1, "{}", plan.twist);
    match swept_disk_along_chain_exact(&plan.pieces, true, 0.02, None, TOL) {
        Err(GeomError::UnsupportedInput { input, .. }) => {
            assert!(input.contains("turned"), "{input}");
        }
        other => panic!("{other:?}"),
    }
    // Round six edges of a cube it comes back as it was, by a whole turn.
    let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
    let mut path = Path::new(Point3::new(0.2, 0.0, 0.0), x);
    for next in [y, z, -x, -y, -z, x] {
        let axis = path.along.cross(next);
        path = path.on(0.6).bend(axis, 0.2, FRAC_PI_2);
    }
    check("round a cube", &path, true, 0.02, Some(0.01));
}
