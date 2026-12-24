//! A law in thousands of pieces: the point is that of the law in one, and finding it takes time by the
//! pieces and not by their cube (#151, #551).

use axiolid_core::{Frame2, Frame3, Point2, Point3, Vec2, Vec3};
use axiolid_curve::{CurvatureLaw, Intrinsic2, Intrinsic3};
use axiolid_evaluate::arc_length::intrinsic_point;
use axiolid_evaluate::frenet::frenet_frame;

fn curve(law: CurvatureLaw, length: f64) -> Intrinsic2 {
    let start = Frame2 {
        origin: Point2::new(3.0, -1.0),
        x: Vec2::X,
        y: Vec2::Y,
    };
    Intrinsic2::new(start, law, length)
}

#[test]
fn a_law_in_pieces_goes_where_it_goes_in_one() {
    // A clothoid that winds round some twenty times.
    let (length, sharpness) = (50.0, 0.1);
    let whole = curve(
        CurvatureLaw::Polynomial {
            coefficients: vec![-0.2, sharpness],
        },
        length,
    );
    let count = 4000;
    let step = length / f64::from(count);
    let from = |k: i32| -0.2 + sharpness * step * f64::from(k);
    let pieces: Vec<CurvatureLaw> = (0..count)
        .map(|k| CurvatureLaw::Polynomial {
            coefficients: vec![from(k), sharpness],
        })
        .collect();
    let breaks: Vec<f64> = (1..count).map(|k| step * f64::from(k)).collect();
    let flat = curve(
        CurvatureLaw::Piecewise {
            breaks: breaks.clone(),
            laws: pieces.clone(),
        },
        length,
    );
    // The same with its second half a law in pieces within the law.
    let half = 2000;
    let mut laws = pieces[..half].to_vec();
    laws.push(CurvatureLaw::Piecewise {
        breaks: (1..half).map(|k| step * k as f64).collect(),
        laws: pieces[half..].to_vec(),
    });
    let nested = curve(
        CurvatureLaw::Piecewise {
            breaks: breaks[..half].to_vec(),
            laws,
        },
        length,
    );
    for s in [0.0, 0.004, 7.3, 24.999, 25.0, 31.4, 50.0] {
        let want = intrinsic_point(&whole, s).expect("a point");
        for parted in [&flat, &nested] {
            let found = intrinsic_point(parted, s).expect("a point");
            assert!(found.distance(want) < 1e-10, "{s}: {found} {want}");
        }
    }
}

/// In space both laws have pieces, each at seams of its own and one within another.
#[test]
fn a_space_curve_in_pieces_goes_where_it_goes_in_one() {
    let start = Frame3 {
        origin: Point3::new(1.0, 2.0, 3.0),
        x: Vec3::Y,
        y: Vec3::Z,
        z: Vec3::X,
    };
    let length = 30.0;
    let line = |a: f64, b: f64| CurvatureLaw::Polynomial {
        coefficients: vec![a, b],
    };
    let cut = |a: f64, b: f64, count: usize, from: f64, to: f64| {
        let step = (to - from) / count as f64;
        CurvatureLaw::Piecewise {
            breaks: (1..count).map(|k| step * k as f64).collect(),
            laws: (0..count)
                .map(|k| line(a + b * (from + step * k as f64), b))
                .collect(),
        }
    };
    let whole = Intrinsic3::new(start, line(0.4, 0.05), line(-0.3, 0.02), length);
    let nested = CurvatureLaw::Piecewise {
        breaks: vec![11.0],
        laws: vec![
            cut(-0.3, 0.02, 700, 0.0, 11.0),
            cut(-0.3, 0.02, 900, 11.0, length),
        ],
    };
    for (bend, twist) in [
        (cut(0.4, 0.05, 3000, 0.0, length), nested.clone()),
        (line(0.4, 0.05), nested),
        (cut(0.4, 0.05, 3000, 0.0, length), line(-0.3, 0.02)),
    ] {
        let parted = Intrinsic3::new(start, bend, twist, length);
        for s in [0.0, 0.003, 9.7, 11.0, 23.456, 30.0] {
            let (want, found) = (
                frenet_frame(&whole, s).expect("a frame"),
                frenet_frame(&parted, s).expect("a frame"),
            );
            assert!(found.origin.distance(want.origin) < 1e-6, "{s}");
            assert!(found.x.distance(want.x) < 1e-6 && found.y.distance(want.y) < 1e-6);
        }
    }
}

/// Pieces unlike each other: the curve is that of the pieces one by one, each from where the last ends.
#[test]
fn unlike_pieces_follow_one_another() {
    let start = Frame3 {
        origin: Point3::ZERO,
        x: Vec3::X,
        y: Vec3::Y,
        z: Vec3::Z,
    };
    let laws = |of: [f64; 4]| -> Vec<CurvatureLaw> {
        of.iter()
            .map(|&curvature| CurvatureLaw::Constant { curvature })
            .collect()
    };
    let (bends, twists) = (laws([0.5, -0.8, 0.0, 1.1]), laws([0.0, 0.6, -0.9, 0.2]));
    let ends = [0.0, 1.5, 2.0, 4.5, 6.0];
    let parted = |laws: &[CurvatureLaw]| CurvatureLaw::Piecewise {
        breaks: ends[1..4].to_vec(),
        laws: laws.to_vec(),
    };
    let curve = Intrinsic3::new(start, parted(&bends), parted(&twists), 6.0);
    let mut frame = start;
    for k in 0..4 {
        let length = ends[k + 1] - ends[k];
        let piece = Intrinsic3::new(frame, bends[k].clone(), twists[k].clone(), length);
        frame = frenet_frame(&piece, length).expect("a frame");
        let found = frenet_frame(&curve, ends[k + 1]).expect("a frame");
        assert!(found.origin.distance(frame.origin) < 1e-9, "{k}");
        assert!(found.x.distance(frame.x) < 1e-9 && found.z.distance(frame.z) < 1e-9);
    }
}
