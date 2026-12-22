//! Certified line of sight (#185): hidden needs a complete argument,
//! visible a checked ray, and a graze is never inverted.

use axiolid_core::Point3;
use axiolid_inspect::{line_of_sight, line_of_sight_within, Sight, SightError};
use axiolid_mesh::TriMesh;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn cuboid(min: [f64; 3], max: [f64; 3]) -> TriMesh {
    let [x0, y0, z0] = min;
    let [x1, y1, z1] = max;
    let positions = vec![
        p(x0, y0, z0),
        p(x1, y0, z0),
        p(x1, y1, z0),
        p(x0, y1, z0),
        p(x0, y0, z1),
        p(x1, y0, z1),
        p(x1, y1, z1),
        p(x0, y1, z1),
    ];
    let indices = vec![
        0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4, 1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6,
        3, 0, 4, 3, 4, 7,
    ];
    TriMesh::new(positions, indices)
}

/// A rectangle in the plane `x = at`, over `y` and `z` ranges, as two
/// triangles: a wall with no thickness.
fn wall(at: f64, y: (f64, f64), z: (f64, f64)) -> TriMesh {
    TriMesh::new(
        vec![
            p(at, y.0, z.0),
            p(at, y.1, z.0),
            p(at, y.1, z.1),
            p(at, y.0, z.1),
        ],
        vec![0, 1, 2, 0, 2, 3],
    )
}

const EYE: Point3 = Point3::new(0.0, 0.0, 0.0);

#[test]
fn a_target_behind_a_wall_is_hidden() {
    let target = cuboid([10.0, -1.0, -1.0], [11.0, 1.0, 1.0]);
    let w = wall(5.0, (-2.0, 2.0), (-2.0, 2.0));
    assert_eq!(
        line_of_sight(EYE, &target, &[&w]).unwrap(),
        Sight::Hidden { occluders: vec![0] }
    );
}

#[test]
fn a_target_in_front_of_the_wall_is_visible() {
    let target = cuboid([2.0, -0.5, -0.5], [3.0, 0.5, 0.5]);
    let w = wall(5.0, (-2.0, 2.0), (-2.0, 2.0));
    match line_of_sight(EYE, &target, &[&w]).unwrap() {
        Sight::Visible { through, .. } => assert!(through.x > 1.9 && through.x < 3.1),
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_target_is_seen_past_a_column_edge() {
    // The column hides the target's left part; its right part is in view.
    let target = cuboid([10.0, -1.0, -1.0], [11.0, 3.0, 1.0]);
    let column = cuboid([5.0, -1.0, -3.0], [6.0, 1.0, 3.0]);
    match line_of_sight(EYE, &target, &[&column]).unwrap() {
        Sight::Visible { through, triangle } => {
            // The witness ray passes the column on the right.
            let at_column = through * (5.0 / through.x);
            assert!(at_column.y > 1.0 || through.x < 5.0, "{through:?}");
            assert!(triangle < 12);
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_column_seen_obliquely_hides_what_is_behind_it() {
    // From the eye the column shows its front and a side; rays to the
    // target enter through the side. Neither face alone covers the view:
    // the column as a solid does.
    let column = cuboid([4.0, 1.0, -1.0], [6.0, 3.0, 1.0]);
    let target = cuboid([9.0, 2.05, -0.1], [9.2, 2.3, 0.1]);
    assert_eq!(
        line_of_sight(EYE, &target, &[&column]).unwrap(),
        Sight::Hidden { occluders: vec![0] }
    );
}

#[test]
fn a_graze_is_never_inverted() {
    // The graze plane runs through the eye and the wall's top edge:
    // z = 0.4 x. A flat target at x = 10 reaching exactly to it (z = 4)
    // is hidden or undecided -- never visible.
    let w = wall(5.0, (-2.0, 2.0), (-2.0, 2.0));
    let flat = wall(10.0, (-1.0, 1.0), (-1.0, 4.0));
    let seen = line_of_sight(EYE, &flat, &[&w]).unwrap();
    assert!(!matches!(seen, Sight::Visible { .. }), "{seen:?}");
    // A hair above the plane is visible or undecided -- never hidden.
    let above = wall(10.0, (-1.0, 1.0), (-1.0, 4.0 + 1e-9));
    let seen = line_of_sight(EYE, &above, &[&w]).unwrap();
    assert!(!matches!(seen, Sight::Hidden { .. }), "{seen:?}");
}

/// Two walls standing end to end hide what lies behind their seam (#516): no
/// single piece covers a cell on it however small, and the search once spent
/// any budget there.
#[test]
fn blockers_meeting_at_a_seam_hide_together() {
    let target = cuboid([10.0, -1.0, -1.0], [11.0, 1.0, 1.0]);
    let both = Sight::Hidden {
        occluders: vec![0, 1],
    };
    let left = wall(5.0, (-2.0, 0.0), (-2.0, 2.0));
    let right = wall(5.0, (0.0, 2.0), (-2.0, 2.0));
    let seen = line_of_sight_within(EYE, &target, &[&left, &right], 200).unwrap();
    assert_eq!(seen, both);
    // The issue's scene: thick walls, a target standing on the floor.
    let eye = p(0.0, 0.0, 1.5);
    let target = cuboid([5.0, -0.25, 0.0], [5.5, 0.25, 2.0]);
    let left = cuboid([3.0, -3.0, 0.0], [3.2, 0.0, 3.0]);
    let right = cuboid([3.0, 0.0, 0.0], [3.2, 3.0, 3.0]);
    let seen = line_of_sight_within(eye, &target, &[&left, &right], 1000).unwrap();
    assert_eq!(seen, both);
    // Overlapping walls at different depths hide together too.
    let right = cuboid([3.5, -0.1, 0.0], [3.7, 3.0, 3.0]);
    assert_eq!(line_of_sight(eye, &target, &[&left, &right]).unwrap(), both);
}

/// A box hides what lies past every one of its faces turned to the eye, not
/// what lies past one of them: this plate stands before the box and past the
/// plane of its side. A strip of it is in view, too thin for the spread points,
/// and was called hidden by the box behind it (#518).
#[test]
fn a_box_does_not_hide_what_stands_before_it() {
    let column = cuboid([4.0, 1.0, -1.0], [6.0, 3.0, 1.0]);
    let plate = wall(2.0, (1.05, 1.25), (-0.1, 0.1));
    let near = wall(1.0, (-2.0, 0.62), (-2.0, 2.0));
    for blockers in [[&near, &column], [&column, &near]] {
        match line_of_sight(EYE, &plate, &blockers).unwrap() {
            Sight::Visible { through, .. } => {
                assert!(through.y / through.x > 0.62, "{through:?}");
            }
            other => panic!("{other:?}"),
        }
    }
}

/// A budget too small for the parts is reported, not guessed past.
#[test]
fn a_spent_budget_is_undecided() {
    let target = cuboid([10.0, -1.0, -1.0], [11.0, 1.0, 1.0]);
    let left = wall(5.0, (-2.0, 0.0), (-2.0, 2.0));
    let right = wall(5.0, (0.0, 2.0), (-2.0, 2.0));
    for budget in [0, 1, 5] {
        assert_eq!(
            line_of_sight_within(EYE, &target, &[&left, &right], budget).unwrap(),
            Sight::Undecided
        );
    }
}

/// A gap of a micrometre between the two walls leaves a strip in view, far
/// thinner than the spread points: it is found, not guessed away.
#[test]
fn a_gap_between_two_walls_is_seen_through() {
    let eye = p(0.0, 0.0, 1.5);
    let target = cuboid([5.0, -0.25, 0.0], [5.5, 0.25, 2.0]);
    let left = cuboid([3.0, -3.0, 0.0], [3.2, 0.0, 3.0]);
    let right = cuboid([3.0, 1e-6, 0.0], [3.2, 3.0, 3.0]);
    match line_of_sight(eye, &target, &[&left, &right]).unwrap() {
        Sight::Visible { through, .. } => {
            let y = through.y * (3.0 / through.x);
            assert!(y > 0.0 && y < 1e-6, "{through:?}");
        }
        other => panic!("{other:?}"),
    }
}

/// A blocker that hides the target by itself is the one named, whichever
/// others hide parts of it too.
#[test]
fn one_blocker_that_suffices_is_named_alone() {
    let target = wall(10.0, (-1.0, 1.0), (-1.0, 1.0));
    let part = wall(3.0, (-2.0, 0.1), (-2.0, 2.0));
    let whole = wall(5.0, (-2.0, 2.0), (-2.0, 2.0));
    for (blockers, name) in [([&part, &whole], 1), ([&whole, &part], 0)] {
        assert_eq!(
            line_of_sight(EYE, &target, &blockers).unwrap(),
            Sight::Hidden {
                occluders: vec![name]
            }
        );
    }
}

/// Over invented scenes of boxes the answer is always decided and never
/// contradicts a dense bundle of rays: hidden, and no ray to a point on the
/// target passes every box; visible, and the ray named does.
#[test]
fn scenes_of_boxes_are_decided_as_rays_find_them() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = |lo: f64, hi: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        // A grid of 1/8: faces, edges and corners meet often.
        let steps = ((hi - lo) * 8.0) as u64 + 1;
        lo + (state % steps) as f64 / 8.0
    };
    let (mut hidden, mut visible) = (0, 0);
    for scene in 0..400 {
        let mut boxed = |x: (f64, f64), size: f64| {
            let min = [next(x.0, x.1), next(-2.0, 1.0), next(-2.0, 1.0)];
            let max = [0, 1, 2].map(|k| min[k] + next(0.125, if k == 0 { 1.0 } else { size }));
            (min, max)
        };
        // Behind the boxes, and in every other scene before or among them.
        let depth = if scene % 2 == 0 {
            (8.0, 9.0)
        } else {
            (2.0, 7.0)
        };
        let (min, max) = boxed(depth, 1.5);
        let walls: Vec<_> = (0..6).map(|_| boxed((1.5, 6.0), 3.0)).collect();
        let meshes: Vec<TriMesh> = walls.iter().map(|w| cuboid(w.0, w.1)).collect();
        let blockers: Vec<&TriMesh> = meshes.iter().collect();
        // Whether the segment from the eye to `at` meets a closed box.
        let blocked = |at: Point3| {
            walls.iter().any(|(lo, hi)| {
                let (mut from, mut to) = (0.0_f64, 1.0_f64);
                for k in 0..3 {
                    if at[k] == 0.0 {
                        if lo[k] > 0.0 || hi[k] < 0.0 {
                            return false;
                        }
                        continue;
                    }
                    let (a, b) = (lo[k] / at[k], hi[k] / at[k]);
                    from = from.max(a.min(b));
                    to = to.min(a.max(b));
                }
                from <= to
            })
        };
        let target = cuboid(min, max);
        match line_of_sight(EYE, &target, &blockers).unwrap() {
            Sight::Hidden { occluders } => {
                assert!(!occluders.is_empty());
                // Every point seen lies on a face turned to the eye; the near
                // one in x always is.
                for i in 1..40 {
                    for j in 1..40 {
                        let share =
                            |k: usize, n: usize| min[k] + (max[k] - min[k]) * (n as f64 / 40.0);
                        let at = p(min[0], share(1, i), share(2, j));
                        assert!(blocked(at), "scene {scene}: {at:?} is in view");
                    }
                }
                hidden += 1;
            }
            Sight::Visible { through, .. } => {
                // Short of the target by a rounding: the box holds its own hit.
                assert!(!blocked(through * (1.0 - 1e-9)), "scene {scene}");
                visible += 1;
            }
            other => panic!("scene {scene}: {other:?}"),
        }
    }
    assert!(
        hidden > 40 && visible > 40,
        "{hidden} hidden, {visible} visible"
    );
}

/// The same over single triangles, near, beyond and through the target: where a
/// hidden target is claimed, no point of it is clearly in view.
#[test]
fn scenes_of_triangles_are_decided_as_rays_find_them() {
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = |lo: f64, hi: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let steps = ((hi - lo) * 8.0) as u64 + 1;
        lo + (state % steps) as f64 / 8.0
    };
    let (mut hidden, mut visible) = (0, 0);
    for scene in 0..3000 {
        let mut corners = |x: (f64, f64), reach: f64| {
            [0, 1, 2].map(|_| {
                p(
                    next(x.0, x.1),
                    next(-reach, reach) + 0.01,
                    next(-reach, reach) - 0.02,
                )
            })
        };
        let target = corners((7.0, 9.0), 1.0);
        let walls: Vec<[Point3; 3]> = (0..7).map(|_| corners((2.0, 9.0), 4.0)).collect();
        let normal = (target[1] - target[0]).cross(target[2] - target[0]);
        if normal.length() < 1e-3 {
            continue;
        }
        let mesh = |t: &[Point3; 3]| TriMesh::new(t.to_vec(), vec![0, 1, 2]);
        let meshes: Vec<TriMesh> = walls.iter().map(mesh).collect();
        let blockers: Vec<&TriMesh> = meshes.iter().collect();
        // Clearly in view: the segment to `at` misses every wall by a margin.
        let clear = |at: Point3| {
            walls.iter().all(|&[a, b, c]| {
                let n = (b - a).cross(c - a);
                let (from, to) = (-n.dot(a), n.dot(at - a));
                let share = from / (from - to);
                if !(1e-9..=1.0 + 1e-9).contains(&share) {
                    return true;
                }
                let hit = at * share;
                let turn = |p: Point3, q: Point3| (q - p).cross(hit - p).dot(n);
                turn(a, b).min(turn(b, c)).min(turn(c, a)) < -1e-9
            })
        };
        match line_of_sight(EYE, &mesh(&target), &blockers).unwrap() {
            Sight::Hidden { .. } => {
                for i in 0..=40 {
                    for j in 0..=40 - i {
                        let (u, v) = (f64::from(i) / 40.0, f64::from(j) / 40.0);
                        let at = target[0] * u + target[1] * v + target[2] * (1.0 - u - v);
                        assert!(!clear(at), "scene {scene}: {at:?} is in view");
                    }
                }
                hidden += 1;
            }
            Sight::Visible { .. } => visible += 1,
            // Only a target seen edge-on.
            other => assert!(
                normal.dot(target[0]).abs() < 1e-9,
                "scene {scene}: {other:?}"
            ),
        }
    }
    assert!(
        hidden > 200 && visible > 200,
        "{hidden} hidden, {visible} visible"
    );
}

#[test]
fn nothing_in_the_way() {
    let target = cuboid([10.0, -1.0, -1.0], [11.0, 1.0, 1.0]);
    let none: [&TriMesh; 0] = [];
    assert!(matches!(
        line_of_sight(EYE, &target, &none).unwrap(),
        Sight::Visible { .. }
    ));
}

#[test]
fn malformed_input_is_refused() {
    let target = cuboid([10.0, -1.0, -1.0], [11.0, 1.0, 1.0]);
    let none: [&TriMesh; 0] = [];
    assert_eq!(
        line_of_sight(p(f64::NAN, 0.0, 0.0), &target, &none),
        Err(SightError::NonFinite)
    );
    let empty = TriMesh::new(vec![p(1.0, 0.0, 0.0)], Vec::new());
    assert_eq!(
        line_of_sight(EYE, &empty, &none),
        Err(SightError::EmptyTarget)
    );
}

#[test]
fn a_sliver_in_view_is_not_called_hidden() {
    // A near plate hides all of the target plate but a strip 0.02 wide
    // along its edge, too thin for the sample rays. A far wall behind the
    // target covers it from the eye but cannot hide it: it is behind.
    let target = wall(10.0, (-1.0, 1.0), (-1.0, 1.0));
    let near = wall(5.0, (-2.0, 0.49), (-2.0, 2.0));
    let far = wall(20.0, (-10.0, 10.0), (-10.0, 10.0));
    let seen = line_of_sight_within(EYE, &target, &[&near, &far], 4000).unwrap();
    assert!(!matches!(seen, Sight::Hidden { .. }), "{seen:?}");
}

#[test]
fn a_column_seen_corner_on_hides_as_a_solid() {
    // Seen along its diagonal, the column's near faces meet at an edge in
    // the middle of the view, and so do its far faces: no single face
    // covers the cones across that plane, the column as a solid does.
    let column = cuboid([4.0, 4.0, -1.0], [6.0, 6.0, 1.0]);
    let target = cuboid([9.8, 9.8, -0.2], [10.2, 10.2, 0.2]);
    assert_eq!(
        line_of_sight(EYE, &target, &[&column]).unwrap(),
        Sight::Hidden { occluders: vec![0] }
    );
}
