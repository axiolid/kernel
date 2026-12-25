//! Whether a mesh is the boolean of others away from their surfaces (#513):
//! right results at every reach, and wrong ones found, however thin or hidden.

use axiolid_core::{BooleanOperator, Point3, Vec3};
use axiolid_inspect::{boolean_agreement, AgreementError, BooleanOperand};
use axiolid_mesh::TriMesh;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The solid between `z0` and `z1` over an outer ring (counter-clockwise) with
/// at most one hole (clockwise) of as many points, or none.
fn extrusion(outer: &[(f64, f64)], hole: &[(f64, f64)], z: [f64; 2]) -> TriMesh {
    let mut mesh = TriMesh::default();
    let n = outer.len() as u32;
    for ring in [outer, hole] {
        let base = mesh.positions.len() as u32;
        let count = ring.len() as u32;
        for h in z {
            mesh.positions.extend(ring.iter().map(|&(x, y)| p(x, y, h)));
        }
        for i in 0..count {
            let j = (i + 1) % count;
            let [a, b, c, d] = [i, j, count + j, count + i].map(|k| base + k);
            mesh.indices.extend([a, b, c, a, c, d]);
        }
    }
    // The caps: a fan, or the band between the rings.
    for (level, up) in [(0, false), (n, true)] {
        let mut cap = |mut t: [u32; 3]| {
            if !up {
                t.swap(1, 2);
            }
            mesh.indices.extend(t.map(|k| k + level));
        };
        if hole.is_empty() {
            (1..n - 1).for_each(|i| cap([0, i, i + 1]));
        } else {
            // The hole runs the other way: its point facing outer `i` is `-i`.
            let inner = |i: u32| 2 * n + (n - i % n) % n;
            for i in 0..n {
                let j = (i + 1) % n;
                cap([i, j, inner(j)]);
                cap([i, inner(j), inner(i)]);
            }
        }
    }
    mesh
}

fn circle(centre: (f64, f64), r: f64, n: usize, sense: f64) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let t = sense * core::f64::consts::TAU * i as f64 / n as f64;
            (centre.0 + r * t.cos(), centre.1 + r * t.sin())
        })
        .collect()
}

fn square(lo: (f64, f64), hi: (f64, f64)) -> [(f64, f64); 4] {
    [lo, (hi.0, lo.1), hi, (lo.0, hi.1)]
}

/// A square with a square opening, between two levels.
fn framed(outer: [(f64, f64); 4], opening: [(f64, f64); 4], z: [f64; 2]) -> TriMesh {
    let [a, b, c, d] = opening;
    extrusion(&outer, &[a, d, c, b], z)
}

fn cuboid(lo: Point3, hi: Point3) -> TriMesh {
    extrusion(&square((lo.x, lo.y), (hi.x, hi.y)), &[], [lo.z, hi.z])
}

fn both(mut a: TriMesh, b: &TriMesh) -> TriMesh {
    let base = a.positions.len() as u32;
    a.positions.extend(&b.positions);
    a.indices.extend(b.indices.iter().map(|i| i + base));
    a
}

fn inside_out(mesh: &TriMesh) -> TriMesh {
    let mut out = mesh.clone();
    for t in out.indices.as_chunks_mut::<3>().0 {
        t.swap(1, 2);
    }
    out
}

fn moved(mesh: &TriMesh, f: impl Fn(Point3) -> Point3) -> TriMesh {
    let mut out = mesh.clone();
    out.positions.iter_mut().for_each(|q| *q = f(*q));
    out
}

fn solid(mesh: &TriMesh) -> BooleanOperand<'_> {
    BooleanOperand::Solid(mesh)
}

fn of<'a>(
    operator: BooleanOperator,
    left: BooleanOperand<'a>,
    right: BooleanOperand<'a>,
) -> BooleanOperand<'a> {
    BooleanOperand::Boolean {
        operator,
        left: Box::new(left),
        right: Box::new(right),
    }
}

use BooleanOperator::{Difference, Intersection, SymmetricDifference, Union};

/// A drilled plate against its closed form, built with no boolean: accepted at
/// every reach, at the origin and at a site, square and turned, and the distance
/// is the reach's own.
#[test]
fn a_drilled_plate_is_the_plate_less_the_drill() {
    let n = 48;
    let plate = extrusion(&circle((0.0, 0.0), 2.0, n, 1.0), &[], [0.0, 0.3]);
    let drill = extrusion(&circle((0.0, 0.0), 0.5, n, 1.0), &[], [-1.0, 1.0]);
    let drilled = extrusion(
        &circle((0.0, 0.0), 2.0, n, 1.0),
        &circle((0.0, 0.0), 0.5, n, -1.0),
        [0.0, 0.3],
    );
    let (sin, cos) = 0.7_f64.sin_cos();
    let site = move |q: Point3| {
        p(
            600_300.0 + q.x * cos - q.z * sin,
            5_600_700.0 + q.y,
            q.x * sin + q.z * cos,
        )
    };
    for at_site in [false, true] {
        let place = |m: &TriMesh| if at_site { moved(m, site) } else { m.clone() };
        let (plate, drill, drilled) = (place(&plate), place(&drill), place(&drilled));
        let cut = of(Difference, solid(&plate), solid(&drill));
        for reach in [1e-5, 1e-3, 0.05] {
            let distance = boolean_agreement(&drilled, &cut, reach).expect("agrees");
            assert!(
                (1.7 * reach..=1.7321 * reach + 1e-9).contains(&distance),
                "{distance} for {reach}"
            );
            // The plate undrilled, or the drill hole alone, is neither.
            for wrong in [&plate, &drill] {
                assert!(matches!(
                    boolean_agreement(wrong, &cut, reach),
                    Err(AgreementError::Differs { .. } | AgreementError::Stray { .. })
                ));
            }
        }
    }
}

/// Every operator over two boxes that overlap in a corner, against the results
/// assembled from boxes; and each result is refused for every other operator.
#[test]
fn each_operator_is_told_from_the_others() {
    let a = cuboid(p(0.0, 0.0, 0.0), p(2.0, 2.0, 2.0));
    let b = cuboid(p(1.0, 1.0, 1.0), p(3.0, 3.0, 3.0));
    let shared = cuboid(p(1.0, 1.0, 1.0), p(2.0, 2.0, 2.0));
    // As chains: the shells touch along faces, and windings add up.
    let less = both(a.clone(), &inside_out(&shared));
    let other = both(b.clone(), &inside_out(&shared));
    let results = [
        (Intersection, shared.clone()),
        (Difference, less.clone()),
        (Union, both(less.clone(), &b)),
        (SymmetricDifference, both(less, &other)),
    ];
    for (operator, _) in &results {
        let operands = of(*operator, solid(&a), solid(&b));
        for (made, result) in &results {
            let verdict = boolean_agreement(result, &operands, 1e-3);
            if made == operator {
                assert!(verdict.is_ok(), "{made:?}: {verdict:?}");
            } else {
                let Err(AgreementError::Differs { at }) = verdict else {
                    panic!("{made:?} as {operator:?}: {verdict:?}");
                };
                // The point it names is one they disagree about.
                let within = |lo: f64, hi: f64| {
                    at.cmpgt(Point3::splat(lo)).all() && at.cmplt(Point3::splat(hi)).all()
                };
                let (in_a, in_b) = (within(0.0, 2.0), within(1.0, 3.0));
                let holds = |o: BooleanOperator| match o {
                    Union => in_a || in_b,
                    Intersection => in_a && in_b,
                    Difference => in_a && !in_b,
                    _ => in_a != in_b,
                };
                assert_ne!(holds(*operator), holds(*made), "{at:?}");
            }
        }
    }
}

/// Defects a distance between surfaces would call small or not see: a wall kept
/// or lost whose faces both lie on an operand's, a sliver of a gap thicker than
/// the reach, a void, a doubled shell. One thinner than the reach is accepted:
/// that is what the distance says.
#[test]
fn defects_are_found_down_to_the_reach() {
    let wall = cuboid(p(0.0, 0.0, 0.0), p(5.0, 3.0, 0.2));
    let window = cuboid(p(1.0, 1.0, -1.0), p(2.0, 2.0, 1.0));
    let opened = |to: f64| {
        framed(
            square((0.0, 0.0), (5.0, 3.0)),
            square((1.0, 1.0), (to, 2.0)),
            [0.0, 0.2],
        )
    };
    let cut = of(Difference, solid(&wall), solid(&window));
    assert!(boolean_agreement(&opened(2.0), &cut, 1e-4).is_ok());
    // An opening too narrow or too wide by 3 mm.
    for off in [-0.003, 0.003] {
        let result = opened(2.0 + off);
        assert!(matches!(
            boolean_agreement(&result, &cut, 1e-4),
            Err(AgreementError::Stray { .. })
        ));
        assert!(boolean_agreement(&result, &cut, 0.004).is_ok());
    }
    // The piece of wall left standing in the opening: its faces are all on the
    // operands'.
    let kept = both(opened(2.0), &cuboid(p(1.0, 1.0, 0.0), p(2.0, 2.0, 0.2)));
    assert!(matches!(
        boolean_agreement(&kept, &cut, 1e-3),
        Err(AgreementError::Differs { .. })
    ));
    // The wall twice over, and nothing at all.
    let doubled = both(opened(2.0), &opened(2.0));
    for wrong in [&doubled, &TriMesh::default()] {
        assert!(matches!(
            boolean_agreement(wrong, &cut, 1e-3),
            Err(AgreementError::Differs { .. })
        ));
    }
    // A void in the wall, away from every operand.
    let void = inside_out(&cuboid(p(1.4, 2.4, 0.09), p(1.5, 2.5, 0.11)));
    assert!(matches!(
        boolean_agreement(&both(opened(2.0), &void), &cut, 1e-3),
        Err(AgreementError::Stray { .. } | AgreementError::Differs { .. })
    ));
}

/// Cells too thin to notice: a skin `t` thick between a pocket's floor and the
/// far face, present in the operands' boolean and missing from the result.
#[test]
fn a_missing_skin_is_found_when_thicker_than_the_prisms() {
    let block = cuboid(p(0.0, 0.0, 0.0), p(1.0, 1.0, 1.0));
    let through = framed(
        square((0.0, 0.0), (1.0, 1.0)),
        square((0.25, 0.25), (0.75, 0.75)),
        [0.0, 1.0],
    );
    for t in [0.1, 1e-3, 1e-5] {
        let pocket = cuboid(p(0.25, 0.25, t), p(0.75, 0.75, 2.0));
        let cut = of(Difference, solid(&block), solid(&pocket));
        let verdict = boolean_agreement(&through, &cut, 0.3 * t);
        assert!(
            matches!(
                verdict,
                Err(AgreementError::Differs { .. } | AgreementError::Stray { .. })
            ),
            "{t}: {verdict:?}"
        );
        assert!(boolean_agreement(&through, &cut, 0.6 * t).is_ok(), "{t}");
    }
}

/// Clips by planes, and chains of them; a boolean with no end is refused.
#[test]
fn half_spaces_clip() {
    let beam = cuboid(p(0.0, 0.0, 0.0), p(4.0, 0.3, 0.3));
    let above = |x: f64| BooleanOperand::HalfSpace {
        point: p(x, 7.0, -3.0),
        outward: Vec3::new(-2.0, 0.0, 0.0),
    };
    let short = cuboid(p(0.0, 0.0, 0.0), p(2.5, 0.3, 0.3));
    let cut = of(Difference, solid(&beam), above(2.5));
    assert!(boolean_agreement(&short, &cut, 1e-4).is_ok());
    let kept = of(Intersection, above(2.5), solid(&beam));
    assert!(matches!(
        boolean_agreement(&short, &kept, 1e-4),
        Err(AgreementError::Differs { .. })
    ));
    let slot = of(
        Difference,
        solid(&beam),
        of(
            Intersection,
            above(1.0),
            BooleanOperand::HalfSpace {
                point: p(2.0, 0.0, 0.0),
                outward: Vec3::X,
            },
        ),
    );
    let two = both(
        cuboid(p(0.0, 0.0, 0.0), p(1.0, 0.3, 0.3)),
        &cuboid(p(2.0, 0.0, 0.0), p(4.0, 0.3, 0.3)),
    );
    assert!(boolean_agreement(&two, &slot, 1e-4).is_ok());
    for operator in [Union, SymmetricDifference] {
        assert_eq!(
            boolean_agreement(&beam, &of(operator, solid(&beam), above(9.0)), 1e-4),
            Err(AgreementError::Unbounded)
        );
    }
}

/// An operand with a rim of its own in a plane: the plane is covered beside the
/// opening and not across it, so a lid over the opening, or a patch missing from
/// the covered part, shows, and only there.
#[test]
fn a_plane_is_covered_up_to_its_rim() {
    let outer = square((0.0, 0.0), (8.0, 8.0));
    let ring = framed(outer, square((2.0, 2.0), (6.0, 6.0)), [0.0, 1.0]);
    let far = cuboid(p(20.0, 0.0, 0.0), p(21.0, 1.0, 1.0));
    let operands = of(Difference, solid(&ring), solid(&far));
    assert!(boolean_agreement(&ring, &operands, 1e-3).is_ok());
    // A thin lid flush with the top: closed, in the slab of the top's plane, and
    // away from the ring's own triangles.
    let lid = cuboid(p(3.0, 3.0, 0.9995), p(5.0, 5.0, 1.0004));
    let lidded = both(ring.clone(), &lid);
    let Err(AgreementError::Stray { at }) = boolean_agreement(&lidded, &operands, 1e-3) else {
        panic!("a lid across the opening");
    };
    assert!(
        (2.9..5.1).contains(&at.x) && (2.9..5.1).contains(&at.y),
        "{at}"
    );
    // The ring filled in.
    assert!(
        boolean_agreement(&cuboid(p(0.0, 0.0, 0.0), p(8.0, 8.0, 1.0)), &operands, 1e-3).is_err()
    );
    // A pit in the top, deeper than the reach.
    let pit = inside_out(&cuboid(p(0.5, 0.5, 0.99), p(1.0, 1.0, 1.0)));
    let pitted = both(ring.clone(), &pit);
    assert!(matches!(
        boolean_agreement(&pitted, &operands, 1e-3),
        Err(AgreementError::Stray { .. })
    ));
}

/// A small pit in, and a small bump on, a wide round face of a hundred triangles,
/// away from its rim: the space on both sides of it is looked at.
#[test]
fn both_sides_of_a_wide_face_are_looked_at() {
    let disc = extrusion(&circle((0.0, 0.0), 32.0, 96, 1.0), &[], [0.0, 8.0]);
    let whole = solid(&disc);
    assert!(boolean_agreement(&disc, &whole, 1e-3).is_ok());
    let pit = inside_out(&cuboid(p(-3.0, 9.0, 7.0), p(-2.0, 10.0, 8.0)));
    let bump = cuboid(p(-3.0, 9.0, 8.0), p(-2.0, 10.0, 9.0));
    for defect in [pit, bump] {
        let Err(AgreementError::Stray { at }) =
            boolean_agreement(&both(disc.clone(), &defect), &whole, 1e-3)
        else {
            panic!("a defect on a wide face");
        };
        assert!((at - p(-2.5, 9.5, 8.0)).length() < 1.5, "{at}");
    }
}

/// A fin without thickness is part of no body, and covers its plane up to its
/// own rim only: a plate beside it shows.
#[test]
fn a_fin_does_not_cover_its_plane() {
    let block = cuboid(p(0.0, 0.0, 0.0), p(1.0, 1.0, 1.0));
    let fin = TriMesh::new(
        vec![p(5.0, 0.0, 0.5), p(9.0, 0.0, 0.5), p(5.0, 4.0, 0.5)],
        vec![0, 1, 2, 0, 2, 1],
    );
    let finned = both(block.clone(), &fin);
    let operand = solid(&finned);
    assert!(boolean_agreement(&block, &operand, 1e-3).is_ok());
    let plate = cuboid(p(6.0, 0.5, 0.4996), p(8.5, 3.0, 0.5004));
    assert!(matches!(
        boolean_agreement(&both(block, &plate), &operand, 1e-3),
        Err(AgreementError::Stray { .. })
    ));
}

/// Results made of the operands' own triangles, whole shells of them: right for one
/// operator, and wrong by a shell that is missing, turned round, doubled or too many.
#[test]
fn shells_taken_from_the_operands_are_not_taken_on_trust() {
    let ball = |x: f64, r: f64| {
        let body = extrusion(&circle((0.0, 0.0), 1.0, 9, 1.0), &[], [-1.0, 1.0]);
        moved(&body, move |q| {
            p(x, 0.3, 0.1) + q.normalize() * r + p(0.0, 0.0, 0.01 * q.x)
        })
    };
    let nothing = || TriMesh::new(Vec::new(), Vec::new());
    let (a, apart, within) = (ball(0.0, 2.0), ball(5.0, 1.0), ball(0.1, 1.0));
    let out = inside_out;
    let shells = |b: &TriMesh| {
        [
            ("nothing", nothing()),
            ("a", a.clone()),
            ("b", b.clone()),
            ("both", both(a.clone(), b)),
            ("a less b", both(a.clone(), &out(b))),
            ("b turned", out(b)),
            ("a turned", out(&a)),
            ("b less a", both(out(&a), b)),
            ("b twice", both(both(a.clone(), b), b)),
        ]
    };
    for (b, right) in [
        // Side by side, and one in the other.
        (
            &apart,
            [
                (Union, "both"),
                (Difference, "a"),
                (Intersection, "nothing"),
                (SymmetricDifference, "both"),
            ],
        ),
        (
            &within,
            [
                (Union, "a"),
                (Difference, "a less b"),
                (Intersection, "b"),
                (SymmetricDifference, "a less b"),
            ],
        ),
    ] {
        for (operator, right) in right {
            let operands = of(operator, solid(&a), solid(b));
            for (name, result) in shells(b) {
                let verdict = boolean_agreement(&result, &operands, 1e-3);
                if name == right {
                    assert!(verdict.is_ok(), "{operator:?}, {name}: {verdict:?}");
                } else {
                    assert!(
                        matches!(
                            verdict,
                            Err(AgreementError::Differs { .. } | AgreementError::Stray { .. })
                        ),
                        "{operator:?}, {name}: {verdict:?}"
                    );
                }
            }
        }
    }
}

/// Random drills through a plate, results checked against brute force: the
/// result for one drill, offered for another, is refused exactly when a sampled
/// point outside every prism tells the two apart.
#[test]
fn verdicts_agree_with_sampled_points() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut random = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let n = 12;
    let plate = extrusion(&circle((0.0, 0.0), 2.0, n, 1.0), &[], [0.0, 0.3]);
    let (mut same, mut told) = (0, 0);
    for _ in 0..60 {
        let r = 0.3 + 0.6 * random();
        let off = if random() < 0.5 { 0.0 } else { 0.1 * random() };
        let drill = extrusion(&circle((0.0, 0.0), r + off, n, 1.0), &[], [-1.0, 1.0]);
        let drilled = extrusion(
            &circle((0.0, 0.0), 2.0, n, 1.0),
            &circle((0.0, 0.0), r, n, -1.0),
            [0.0, 0.3],
        );
        let cut = of(Difference, solid(&plate), solid(&drill));
        let reach = 0.02;
        // The band between the two holes is `off cos(pi / n)` wide; it shows
        // where it is wider than the prisms of the drill's walls.
        let band = off * (core::f64::consts::PI / n as f64).cos();
        match boolean_agreement(&drilled, &cut, reach) {
            Ok(_) => {
                assert!(band <= reach * 1.1, "{band}");
                same += 1;
            }
            Err(AgreementError::Stray { .. } | AgreementError::Differs { .. }) => {
                assert!(band >= reach * 0.99, "{band}");
                told += 1;
            }
            Err(error) => panic!("{error}"),
        }
    }
    assert!(same > 15 && told > 15, "{same} {told}");
}

#[test]
fn what_states_no_question_is_refused_by_name() {
    let a = cuboid(p(0.0, 0.0, 0.0), p(1.0, 1.0, 1.0));
    let whole = || solid(&a);
    for reach in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            boolean_agreement(&a, &whole(), reach),
            Err(AgreementError::InvalidInput)
        );
    }
    assert_eq!(
        boolean_agreement(&a, &whole(), 1e-14),
        Err(AgreementError::ReachTooSmall)
    );
    let mut open = a.clone();
    open.indices.truncate(33);
    assert_eq!(
        boolean_agreement(&open, &whole(), 1e-3),
        Err(AgreementError::Open)
    );
    assert_eq!(
        boolean_agreement(&a, &solid(&open), 1e-3),
        Err(AgreementError::Open)
    );
    let mut broken = a.clone();
    broken.positions[3].z = f64::NAN;
    assert_eq!(
        boolean_agreement(&broken, &whole(), 1e-3),
        Err(AgreementError::InvalidMesh)
    );
    // Inside out, or twice round, an operand is no body.
    for wrong in [inside_out(&a), both(a.clone(), &a)] {
        assert_eq!(
            boolean_agreement(&a, &solid(&wrong), 1e-3),
            Err(AgreementError::NotABody)
        );
    }
    let flat = BooleanOperand::HalfSpace {
        point: Point3::ZERO,
        outward: Vec3::ZERO,
    };
    assert_eq!(
        boolean_agreement(&a, &of(Difference, whole(), flat), 1e-3),
        Err(AgreementError::InvalidInput)
    );
}
