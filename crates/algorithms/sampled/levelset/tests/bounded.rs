//! A field of known steepness gives the plain grid's mesh from few samples
//! (#206).

use std::cell::Cell;

use axiolid_core::{Aabb, Point3, Vec3};
use axiolid_levelset::{level_set, level_set_bounded, LevelSetError};

fn cube(half: f64) -> Aabb {
    Aabb {
        min: Point3::splat(-half),
        max: Point3::splat(half),
    }
}

/// Both meshes, compared, and the samples each took.
fn both(
    field: impl Fn(Point3) -> f64,
    steepness: f64,
    bounds: Aabb,
    edge: f64,
    level: f64,
) -> (usize, usize) {
    let count = Cell::new(0);
    let counted = |p: Point3| {
        count.set(count.get() + 1);
        field(p)
    };
    let plain = level_set(counted, bounds, edge, level);
    let all = count.replace(0);
    let near = level_set_bounded(counted, steepness, bounds, edge, level);
    match (&plain, &near) {
        (Ok(a), Ok(b)) => {
            assert_eq!(a.positions, b.positions);
            assert_eq!(a.indices, b.indices);
        }
        (a, b) => assert_eq!(a.as_ref().err(), b.as_ref().err()),
    }
    (all, count.get())
}

#[test]
fn a_distance_gives_the_same_mesh() {
    let ball = |c: Vec3, r: f64| move |p: Point3| (p - c).length() - r;
    let (one, two) = (
        ball(Vec3::new(0.3, -0.2, 0.1), 0.7),
        ball(Vec3::new(-0.4, 0.3, 0.0), 0.5),
    );
    let block = |p: Point3| {
        let q = p.abs() - Vec3::new(0.6, 0.3, 0.8);
        q.max(Vec3::ZERO).length() + q.max_element().min(0.0)
    };
    for edge in [0.5, 0.11, 0.0625, 0.04] {
        for level in [0.0, 0.1, -0.2] {
            both(one, 1.0, cube(1.4), edge, level);
            both(|p| one(p).min(two(p)), 1.0, cube(1.4), edge, level);
            both(|p| one(p).max(-two(p)), 1.0, cube(1.4), edge, level);
            both(block, 1.0, cube(1.4), edge, level);
            // Three times as steep, and said so.
            both(|p| 3.0 * block(p), 3.0, cube(1.4), edge, level);
        }
    }
}

#[test]
fn a_surface_reaching_the_bounds_closes_as_on_the_plain_grid() {
    // The ball fills the bounds, or all but fills them: the outermost nodes read
    // as outside, so the mesh runs along the bounds.
    for radius in [1.0, 1.3, 1.7, 1.75, 5.0] {
        both(|p| p.length() - radius, 1.0, cube(1.0), 0.07, 0.0);
    }
    // Not a cube, and no power of two of cells.
    let slab = Aabb {
        min: Point3::new(-3.0, -0.2, 0.0),
        max: Point3::new(2.0, 0.9, 0.35),
    };
    both(|p| p.length() - 0.8, 1.0, slab, 0.05, 0.0);
    both(|p| p.z - 0.2, 1.0, slab, 0.05, 0.0);
    // Far from the origin, where a coordinate keeps few places.
    let away = Vec3::new(5e6, -3e6, 100.0);
    let far = Aabb {
        min: Point3::splat(-1.0) + away,
        max: Point3::splat(1.0) + away,
    };
    both(|p| (p - away).length() - 0.7, 1.0, far, 0.06, 0.0);
}

#[test]
fn few_samples_are_taken() {
    let (all, near) = both(|p| p.length() - 1.0, 1.0, cube(1.5), 0.02, 0.0);
    assert!(all > 3_400_000 && 15 * near < all, "{near} of {all}");
}

#[test]
fn what_is_refused() {
    let ball = |p: Point3| p.length() - 0.5;
    let ask = |steepness: f64, half: f64, edge: f64| {
        level_set_bounded(ball, steepness, cube(half), edge, 0.0).err()
    };
    assert_eq!(
        ask(-1.0, 1.0, 0.1),
        Some(LevelSetError::InvalidSteepness(-1.0))
    );
    assert!(matches!(
        ask(f64::NAN, 1.0, 0.1),
        Some(LevelSetError::InvalidSteepness(_))
    ));
    assert_eq!(
        ask(1.0, 1.0, 0.0),
        Some(LevelSetError::InvalidEdgeLength(0.0))
    );
    assert_eq!(ask(1.0, -1.0, 0.1), Some(LevelSetError::InvalidBounds));
    // A grid of 8e9 nodes, too many for the plain way.
    assert_eq!(ask(1.0, 100.0, 0.1), None);
    assert!(matches!(
        level_set(ball, cube(100.0), 0.1, 0.0),
        Err(LevelSetError::BudgetExceeded { .. })
    ));
    let missing = level_set_bounded(|p| p.length() + 1.0, 1.0, cube(1.0), 0.1, 0.0);
    assert_eq!(
        missing.err(),
        Some(LevelSetError::NoCrossing { level: 0.0 })
    );
    let holed = |p: Point3| {
        if p.length() < 0.6 {
            f64::NAN
        } else {
            p.length() - 0.5
        }
    };
    assert!(matches!(
        level_set_bounded(holed, 1.0, cube(1.0), 0.1, 0.0),
        Err(LevelSetError::NonFiniteSample { .. })
    ));
}
