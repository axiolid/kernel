//! Runs of sections that meet themselves far away are refused (#407 part 2):
//! more than a turn on the flat, a ramp that does not rise by its own
//! height in a turn, and a later leg through an earlier one. The section planes
//! advance everywhere on all of them, so no fold says so.

use axiolid_contracts::{ExecutionOptions, GeomError};
use axiolid_core::{Frame2, Point2, Point3, Scalar, Tolerance, Vec2};
use axiolid_curve::{Circle2, Curve2, Curve3, Polyline2, Polyline3};
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::ReferenceMeshCompiler;
use axiolid_model::{
    GeometryGraphBuilder, GeometryNode, OpenProfile, SectionAtStation, SolidOperation, Station,
    StationFrame, StationedOpenSection, SurfaceRelation,
};
use axiolid_profile::{Profile, RectangleProfile};
use std::f64::consts::TAU;

const RADIUS: Scalar = 10.0;
const FRAMES: [StationFrame; 2] = [StationFrame::Section, StationFrame::Plan];

fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::MILLIMETRE)
        .with_chord_error(0.01)
        .unwrap()
}

#[derive(Clone, Copy, Debug)]
enum Kind {
    /// A solid, two wide and one high.
    Solid,
    /// A strip two wide, lying level.
    Sectioned,
    OpenSections,
}

const SHEETS: [Kind; 2] = [Kind::Sectioned, Kind::OpenSections];

/// A run of one section from distance 0 to `to`: why it is refused, if it is.
fn refusal(kind: Kind, basis: &GeometryNode, to: Scalar, frame: StationFrame) -> Option<String> {
    let mut b = GeometryGraphBuilder::new();
    let directrix = b.push(basis.clone()).unwrap();
    let strip = |b: &mut GeometryGraphBuilder| {
        let points = vec![Point2::new(-1.0, 0.0), Point2::new(1.0, 0.0)];
        let closed = false;
        let path = b
            .push_value(Curve2::Polyline(Polyline2 { points, closed }))
            .unwrap();
        b.push(GeometryNode::OpenProfile(OpenProfile { path }))
            .unwrap()
    };
    let distances = [0.0, to];
    let node = match kind {
        Kind::Solid => {
            let profile = b
                .push(GeometryNode::Profile(Profile::Rectangle(
                    RectangleProfile {
                        x: 2.0,
                        y: 1.0,
                        thickness: None,
                        outer_radius: None,
                        inner_radius: None,
                    },
                )))
                .unwrap();
            let place = |s: Scalar| SectionAtStation::new(profile, Station::at(s));
            GeometryNode::SolidOperation(SolidOperation::SectionsAtStations {
                directrix,
                sections: distances.map(place).to_vec(),
                frame,
            })
        }
        Kind::Sectioned => {
            let profile = strip(&mut b);
            let place = |s: Scalar| StationedOpenSection {
                profile,
                tags: vec![],
                station: Station::at(s),
            };
            GeometryNode::SurfaceRelation(SurfaceRelation::SectionedSurface {
                directrix,
                sections: distances.map(place).to_vec(),
                frame,
            })
        }
        Kind::OpenSections => {
            let profile = strip(&mut b);
            let place = |s: Scalar| SectionAtStation::new(profile, Station::at(s));
            GeometryNode::SurfaceRelation(SurfaceRelation::OpenSectionsAtStations {
                directrix,
                sections: distances.map(place).to_vec(),
                frame,
            })
        }
    };
    let root = b.push(node).unwrap();
    let graph = b.finish(vec![root]).unwrap();
    let detail = |error: GeomError| match error {
        GeomError::InvalidInput(detail) => detail,
        other => panic!("{kind:?}: not a refusal as invalid input: {other:?}"),
    };
    let compiler = ReferenceMeshCompiler::new(BoolmeshBoolean::new());
    let mesh = compiler.compile_mesh_with_deviation(&graph, root, &options());
    mesh.err().map(detail)
}

fn meets(kind: Kind, basis: &GeometryNode, to: Scalar, frame: StationFrame) {
    let detail = refusal(kind, basis, to, frame);
    let detail = detail.unwrap_or_else(|| panic!("{kind:?} {frame:?} {to}: not refused"));
    assert!(detail.contains("meet themselves"), "{kind:?}: {detail}");
}

fn stands(kind: Kind, basis: &GeometryNode, to: Scalar, frame: StationFrame) {
    assert_eq!(
        refusal(kind, basis, to, frame),
        None,
        "{kind:?} {frame:?} {to}"
    );
}

fn ring() -> Curve2 {
    Curve2::Circle(Circle2 {
        frame: Frame2 {
            origin: Point2::ZERO,
            x: Vec2::X,
            y: Vec2::Y,
        },
        radius: RADIUS,
    })
}

/// So many sides of a twelve-cornered coil that rises by `rise` in a turn, and
/// their length.
fn coil(sides: u32, rise: Scalar) -> (GeometryNode, Scalar) {
    let corner = |k: u32| {
        let part = Scalar::from(k) / 12.0;
        let (y, x) = (part * TAU).sin_cos();
        Point3::new(RADIUS * x, RADIUS * y, rise * part)
    };
    along((0..=sides).map(corner).collect())
}

fn along(points: Vec<Point3>) -> (GeometryNode, Scalar) {
    let long = points.windows(2).map(|w| w[0].distance(w[1])).sum();
    let line = Polyline3 {
        points,
        closed: false,
    };
    (GeometryNode::Curve3(Curve3::Polyline(line)), long)
}

/// Five straight legs, the last of them over the first at the height `lift`.
fn legs(lift: Scalar) -> (GeometryNode, Scalar) {
    let points = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(20.0, 0.0, 0.0),
        Point3::new(20.0, 10.0, 0.5 * lift),
        Point3::new(10.0, 10.0, lift),
        Point3::new(10.0, -10.0, lift),
    ];
    along(points)
}

#[test]
fn a_run_more_than_once_round_is_refused() {
    let circle = GeometryNode::Curve2(ring());
    for frame in FRAMES {
        for kind in [Kind::Solid, Kind::Sectioned, Kind::OpenSections] {
            stands(kind, &circle, 0.95 * TAU * RADIUS, frame);
            let (short, long) = coil(11, 0.0);
            stands(kind, &short, long, frame);
            let (over, long) = coil(15, 0.0);
            meets(kind, &over, long, frame);
        }
    }
}

#[test]
fn a_ramp_has_to_clear_itself_in_a_turn() {
    // The solid is one high; a strip has no height, so any rise will do.
    for frame in FRAMES {
        let (steep, long) = coil(26, 1.2);
        stands(Kind::Solid, &steep, long, frame);
        let (low, long) = coil(26, 0.8);
        meets(Kind::Solid, &low, long, frame);
        for kind in SHEETS {
            stands(kind, &low, long, frame);
        }
    }
}

#[test]
fn a_later_leg_through_an_earlier_one_is_refused() {
    for frame in FRAMES {
        let (flat, long) = legs(0.0);
        // To short of the first leg, and on over it.
        stands(Kind::Solid, &flat, long - 13.0, frame);
        meets(Kind::Solid, &flat, long, frame);
        let (over, long) = legs(1.5);
        stands(Kind::Solid, &over, long, frame);
        let (low, long) = legs(0.7);
        meets(Kind::Solid, &low, long, frame);
        for kind in SHEETS {
            let (flat, long) = legs(0.0);
            meets(kind, &flat, long, frame);
            let (low, long) = legs(0.7);
            stands(kind, &low, long, frame);
        }
    }
}
