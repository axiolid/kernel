//! A law in thousands of pieces: the point is that of the law in one, and finding it takes time by the
//! pieces and not by their cube (#151).

use axiolid_core::{Frame2, Point2, Vec2};
use axiolid_curve::{CurvatureLaw, Intrinsic2};
use axiolid_evaluate::arc_length::intrinsic_point;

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
