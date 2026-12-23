//! The bound of a span from its pieces, on curves given here: exact derivatives, and
//! derivatives stated far too large.

use super::*;

/// `(t, a t^2)` over a piece, its slope and bend stated `over` times what they are.
fn parabola(a: Scalar, over: Scalar) -> impl Fn(Scalar, Scalar) -> Option<PieceBound> {
    move |lo, hi| {
        let at = |t: Scalar| Vec3::new(t, a * t * t, 0.0);
        Some(PieceBound {
            slope: over * (2.0 * a * lo.abs().max(hi.abs())).hypot(1.0),
            bend: Some(over * 2.0 * a),
            start: 0.0,
            end: 0.0,
            ends: [at(lo), at(hi)],
        })
    }
}

/// The largest distance of the parabola over `[0, 1]` from its chord: at the middle,
/// `a / 4` along `y`.
fn exact(a: Scalar) -> Scalar {
    0.25 * a / a.hypot(1.0)
}

#[test]
fn an_overstated_bend_is_divided_by_the_pieces() {
    for a in [0.01, 0.3, 2.0] {
        for over in [1.0, 10.0, 200.0] {
            let bound = split_chord(0.0, 1.0, parabola(a, over)).unwrap();
            assert!(bound >= exact(a), "{a} {over}: {bound}");
            assert!(bound <= 1.12 * exact(a), "{a} {over}: {bound}");
        }
    }
}

/// Where the derivatives are the curve's own the whole span's bound is the parabola's
/// to rounding, at one piece.
#[test]
fn an_exact_bend_bounds_the_span_at_once() {
    let mut asked = 0;
    let a = 1e-4;
    let curve = parabola(a, 1.0);
    let bound = split_chord(0.0, 1.0, |lo, hi| {
        asked += 1;
        curve(lo, hi)
    })
    .unwrap();
    assert!((bound - 0.25 * a).abs() < 1e-15, "{bound}");
    assert!(asked <= 1 + 2 + 4 + 8, "{asked}");
}

/// How far the evaluated ends are from the exact ones is in the bound, the first and
/// last piece's and those between, and a piece that does not certify ends a split and not
/// the search.
#[test]
fn the_ends_errors_and_refusals_are_kept() {
    let error = 0.05;
    let curve = parabola(0.3, 1.0);
    let with = |start: Scalar, end: Scalar| {
        split_chord(0.0, 1.0, |lo, hi| {
            let mut piece = curve(lo, hi)?;
            piece.start = if lo == 0.0 { start } else { 0.0 };
            piece.end = if hi == 1.0 { end } else { 0.0 };
            Some(piece)
        })
        .unwrap()
    };
    for bound in [with(error, 0.0), with(0.0, error)] {
        assert!(bound >= exact(0.3) + error, "{bound}");
    }
    // Pieces wider than a tenth are refused.
    let narrow = split_chord(0.0, 1.0, |lo, hi| {
        (hi - lo < 0.1).then(|| curve(lo, hi)).flatten()
    });
    assert!(narrow.unwrap() <= 1.12 * exact(0.3));
    assert!(split_chord(0.0, 1.0, |_, _| None).is_none());
    assert!(split_chord(1.0, 0.0, &curve).is_none());
}

/// Without a bend the slope bounds each piece, so the pieces still tighten it.
#[test]
fn a_slope_alone_is_divided_by_the_pieces_too() {
    let curve = parabola(0.3, 1.0);
    let bound = split_chord(0.0, 1.0, |lo, hi| {
        let mut piece = curve(lo, hi)?;
        piece.bend = None;
        Some(piece)
    })
    .unwrap();
    // `slope h / 2` over a 64th.
    assert!(
        bound >= exact(0.3) && bound <= exact(0.3) + 1.2 / 128.0,
        "{bound}"
    );
}

/// The chord is a segment: a curve that runs out past its end and back is as far from it
/// as the end, and one that closes as far as its farthest point from the start.
#[test]
fn a_curve_past_the_ends_of_its_chord_is_measured_from_them() {
    let circle = |lo: Scalar, hi: Scalar| {
        let at = |t: Scalar| Vec3::new(t.cos(), t.sin(), 0.0);
        Some(PieceBound {
            slope: 1.0,
            bend: Some(1.0),
            start: 0.0,
            end: 0.0,
            ends: [at(lo), at(hi)],
        })
    };
    let turn = core::f64::consts::TAU;
    let closed = split_chord(0.0, turn, circle).unwrap();
    assert!((2.0..=2.1).contains(&closed), "{closed}");
    // Three quarters: the farthest is the middle, from the chord `(1,0)` to `(0,-1)`.
    let most = split_chord(0.0, 0.75 * turn, circle).unwrap();
    let far = 1.0 + core::f64::consts::FRAC_1_SQRT_2;
    assert!(most >= far && most <= 1.06 * far, "{most}");
}

/// A curve that runs along a line to 2, past where it ends, and back to 1: 1 from its
/// chord, though never off the chord's line.
#[test]
fn a_curve_that_turns_back_is_measured_from_the_end_of_its_chord() {
    let k = 3.0 + 8.0_f64.sqrt();
    let bound = split_chord(0.0, 1.0, |lo, hi| {
        let at = |t: Scalar| Vec3::new((1.0 + k) * t - k * t * t, 0.0, 0.0);
        Some(PieceBound {
            slope: 1.0 + k,
            bend: Some(2.0 * k),
            start: 0.0,
            end: 0.0,
            ends: [at(lo), at(hi)],
        })
    })
    .unwrap();
    assert!((1.0..=1.06).contains(&bound), "{bound}");
}

/// A cubic bends the most at its end: the whole span's bound takes the largest of the
/// pieces' derivatives.
#[test]
fn the_whole_span_is_bounded_by_the_worst_piece() {
    // `(t, 1e-3 t^3)`: `1e-3 (t - t^3)` below its chord, the most at `1 / sqrt 3`.
    let a = 1e-3;
    let bound = split_chord(0.0, 1.0, |lo, hi| {
        let at = |t: Scalar| Vec3::new(t, a * t.powi(3), 0.0);
        Some(PieceBound {
            slope: (3.0 * a * hi * hi).hypot(1.0),
            bend: Some(6.0 * a * hi),
            start: 0.0,
            end: 0.0,
            ends: [at(lo), at(hi)],
        })
    })
    .unwrap();
    let exact = 2.0 * a / 27.0_f64.sqrt() / a.hypot(1.0);
    assert!(bound >= exact && bound <= 1.12 * exact, "{bound} {exact}");
}
