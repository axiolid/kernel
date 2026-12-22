//! Every refusal, by name.

mod common;

use axiolid_contracts::{CancellationToken, GeomError};
use axiolid_core::{Point3, Vec2};
use axiolid_height_field::{
    HeightArrangement, HeightField, HeightFieldError, HeightLimits, PlanePatch,
};
use axiolid_mesh::TriMesh;
use common::{build, build_in, limits, options, p2, plane, rect};

fn refused(field: &TriMesh) -> HeightFieldError {
    build(&[HeightField::Surface(field)]).expect_err("a refusal")
}

fn v(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

#[test]
fn malformed_input_is_named() {
    assert_eq!(build(&[]).unwrap_err(), HeightFieldError::NoField);
    let tri = |z| vec![v(0.0, 0.0, z), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)];
    for (mesh, reason) in [
        (TriMesh::new(tri(f64::NAN), vec![0, 1, 2]), "not finite"),
        (TriMesh::new(tri(0.0), vec![0, 1, 3]), "out of range"),
    ] {
        let error = refused(&mesh);
        assert!(
            matches!(&error, HeightFieldError::InvalidField { field: 0, reason: r } if r.contains(reason)),
            "{error}"
        );
    }
}

#[test]
fn a_field_that_is_no_function_is_named() {
    let wall = TriMesh::new(
        vec![v(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(1.0, 0.0, 1.0)],
        vec![0, 1, 2],
    );
    assert_eq!(
        refused(&wall),
        HeightFieldError::Vertical {
            field: 0,
            triangle: 0
        }
    );
    let folded = TriMesh::new(
        vec![
            v(0.0, 0.0, 0.0),
            v(2.0, 0.0, 0.0),
            v(0.0, 2.0, 0.0),
            v(0.5, 0.5, 1.0),
        ],
        vec![0, 1, 2, 0, 1, 3],
    );
    assert_eq!(
        refused(&folded),
        HeightFieldError::NotAFunction {
            field: 0,
            pieces: [0, 1]
        }
    );
    // Also by a sliver no tolerance would see.
    let edge = 1.0 - f64::EPSILON;
    let patches = [
        plane(0.0, 0.0, 0.0, rect(0.0, 0.0, 1.0, 1.0)),
        plane(0.0, 0.0, 0.0, rect(edge, 0.0, 2.0, 1.0)),
    ];
    assert_eq!(
        build(&[HeightField::Planes(&patches)]).unwrap_err(),
        HeightFieldError::NotAFunction {
            field: 0,
            pieces: [0, 1]
        }
    );
}

#[test]
fn a_step_is_named_with_its_place_and_height() {
    // Two triangles meet along x = 1 at different heights.
    let torn = TriMesh::new(
        vec![
            v(0.0, 0.0, 0.0),
            v(1.0, 0.0, 0.0),
            v(1.0, 1.0, 0.0),
            v(1.0, 0.0, 0.0),
            v(2.0, 0.0, 0.0),
            v(1.0, 1.0, 0.25),
        ],
        vec![0, 1, 2, 3, 4, 5],
    );
    assert_eq!(
        refused(&torn),
        HeightFieldError::Discontinuous {
            field: 0,
            at: p2(1.0, 1.0),
            step: 0.25
        }
    );
    // A corner in the middle of the neighbour's edge, off it in height.
    let hanging = TriMesh::new(
        vec![
            v(0.0, 0.0, 0.0),
            v(2.0, 0.0, 0.0),
            v(1.0, 1.0, 0.0),
            v(1.0, 0.0, 0.5),
            v(1.0, -1.0, 0.0),
            v(3.0, -1.0, 0.0),
        ],
        vec![0, 1, 2, 3, 4, 5],
    );
    assert!(matches!(
        refused(&hanging),
        HeightFieldError::Discontinuous { field: 0, .. }
    ));
}

#[test]
fn patch_corners_meet_within_the_tolerance_or_are_refused() {
    let two = |step: f64| {
        [
            plane(0.0, 0.0, 0.0, rect(0.0, 0.0, 1.0, 1.0)),
            plane(step, 0.0, 0.0, rect(1.0, 0.0, 2.0, 1.0)),
        ]
    };
    let patches = two(5e-7);
    let overlay = build(&[HeightField::Planes(&patches)]).expect("within 1e-6");
    assert_eq!(overlay.evidence().height_displacement, 5e-7);
    let patches = two(5e-6);
    assert_eq!(
        build(&[HeightField::Planes(&patches)]).unwrap_err(),
        HeightFieldError::Discontinuous {
            field: 0,
            at: p2(1.0, 0.0),
            step: 5e-6
        }
    );
}

#[test]
fn a_region_that_is_not_convex_is_named() {
    let dart = vec![p2(0.0, 0.0), p2(2.0, 0.0), p2(0.5, 0.5), p2(0.0, 2.0)];
    let line = vec![p2(0.0, 0.0), p2(1.0, 0.0), p2(2.0, 0.0)];
    let bowtie = vec![p2(0.0, 0.0), p2(1.0, 1.0), p2(1.0, 0.0), p2(0.0, 1.0)];
    for region in [dart, line, bowtie, vec![p2(0.0, 0.0), p2(1.0, 0.0)]] {
        let patches = [
            plane(0.0, 0.0, 0.0, rect(5.0, 5.0, 6.0, 6.0)),
            plane(0.0, 0.0, 0.0, region),
        ];
        assert_eq!(
            build(&[HeightField::Planes(&patches)]).unwrap_err(),
            HeightFieldError::PatchNotConvex { field: 0, patch: 1 }
        );
    }
    // A corner on a straight edge is where a neighbour meets it.
    let hexagon = vec![
        p2(0.0, 0.0),
        p2(1.0, 0.0),
        p2(2.0, 0.0),
        p2(2.0, 1.0),
        p2(1.0, 1.0),
        p2(0.0, 1.0),
    ];
    let patches = [
        plane(0.0, 0.0, 0.0, hexagon),
        plane(
            0.0,
            0.0,
            1.0,
            vec![p2(0.0, 0.0), p2(1.0, 0.0), p2(0.5, -1.0)],
        ),
        plane(
            0.0,
            0.0,
            -1.0,
            vec![p2(1.0, 0.0), p2(2.0, 0.0), p2(1.5, -1.0)],
        ),
    ];
    build(&[HeightField::Planes(&patches)]).expect("patches that meet edge to edge");
    let endless = [PlanePatch {
        origin: Point3::ZERO,
        gradient: Vec2::new(f64::INFINITY, 0.0),
        region: rect(0.0, 0.0, 1.0, 1.0),
    }];
    assert!(matches!(
        build(&[HeightField::Planes(&endless)]).unwrap_err(),
        HeightFieldError::InvalidField { field: 0, .. }
    ));
}

#[test]
fn a_domain_must_be_simple_and_covered() {
    let ground = [plane(0.0, 0.0, 0.0, rect(0.0, 0.0, 4.0, 4.0))];
    let fields = [HeightField::Planes(&ground)];
    let wide = rect(1.0, 1.0, 5.0, 3.0);
    let error = build_in(&fields, &wide, &[]).unwrap_err();
    assert!(
        matches!(error, HeightFieldError::Uncovered { at } if at.x >= 4.0),
        "{error}"
    );
    let bowtie = [p2(0.0, 0.0), p2(1.0, 1.0), p2(1.0, 0.0), p2(0.0, 1.0)];
    for outer in [&bowtie[..], &bowtie[..2], &[]] {
        assert!(matches!(
            build_in(&fields, outer, &[]).unwrap_err(),
            HeightFieldError::InvalidDomain { .. }
        ));
    }
}

#[test]
fn limits_cancellation_and_unknown_pairs_are_refused() {
    let ground = [plane(0.0, 0.0, 0.0, rect(0.0, 0.0, 4.0, 4.0))];
    let fields = [HeightField::Planes(&ground), HeightField::Planes(&ground)];
    let with = |triangles, pairs| {
        HeightArrangement::build(
            &fields,
            None,
            HeightLimits::new(triangles, pairs),
            &options(),
        )
        .unwrap_err()
    };
    let over = |resource| HeightFieldError::Geometry(GeomError::BudgetExceeded { resource });
    assert_eq!(with(3, 1000), over("height-field triangles"));
    assert_eq!(with(4, 3), over("height-field candidate pairs"));
    // One triangle: itself for crossings, its three pairs of edges, and itself
    // again over its one face.
    let alone = TriMesh::new(
        vec![v(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)],
        vec![0, 1, 2],
    );
    let overlay = build(&[HeightField::Surface(&alone)]).unwrap();
    assert_eq!(overlay.evidence().candidate_pairs, 1 + 3 + 1);
    let token = CancellationToken::new();
    token.cancel();
    assert_eq!(
        HeightArrangement::build(&fields, None, limits(), &options().with_cancellation(token))
            .unwrap_err(),
        HeightFieldError::Geometry(GeomError::Cancelled)
    );
    let overlay = build(&fields).unwrap();
    for (lower, upper) in [(0, 0), (0, 2), (7, 1)] {
        assert_eq!(
            overlay.between(lower, upper, &options()).unwrap_err(),
            HeightFieldError::NoSuchPair { lower, upper }
        );
    }
}
