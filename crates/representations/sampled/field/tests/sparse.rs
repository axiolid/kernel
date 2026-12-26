//! A field stores the cells that hold a layer, and answers as if it stored
//! all (#576).

use axiolid_core::{Interval, Tolerance};
use axiolid_field::{
    FieldEvidence, LayeredCell, LayeredField, LayeredFieldError, SurfaceFacing, SurfaceHit,
};

fn cell(w: f64) -> LayeredCell {
    let hit = |w, facing| SurfaceHit::new(w, facing);
    let hits = vec![
        hit(w, SurfaceFacing::AgainstNormal),
        hit(w + 1.0, SurfaceFacing::WithNormal),
    ];
    LayeredCell::with_layers(hits, Vec::new()).unwrap()
}

/// A grid of `width` by `height`, filled where `seed` says so.
fn grid(width: usize, height: usize, seed: u64, share: u64) -> Vec<LayeredCell> {
    let mut state = seed;
    (0..width * height)
        .map(|k| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            if (state >> 33) % 100 < share {
                cell(k as f64)
            } else {
                LayeredCell::empty()
            }
        })
        .collect()
}

#[test]
fn every_cell_is_the_one_given() {
    // Widths about the 64 cells of a word, and shares from none to all.
    for (width, height) in [(1, 1), (7, 3), (63, 5), (64, 4), (65, 6), (200, 11)] {
        for share in [0, 3, 50, 100] {
            let cells = grid(width, height, 576 + share, share);
            let evidence = FieldEvidence::default();
            let field = LayeredField::from_cells(width, height, cells.clone(), evidence).unwrap();
            assert_eq!(field.cell_count(), width * height);
            for y in 0..height {
                for x in 0..width {
                    assert_eq!(field.cell(x, y), Some(&cells[y * width + x]), "{x} {y}");
                }
            }
            assert_eq!(field.cell(width, 0), None);
            assert_eq!(field.cell(0, height), None);
            assert_eq!(field.cells(), cells);
            let placed: Vec<_> = field.filled().map(|(p, c)| (p, c.clone())).collect();
            let wanted: Vec<_> = (0..width * height)
                .filter(|&k| !cells[k].is_empty())
                .map(|k| ((k % width, k / width), cells[k].clone()))
                .collect();
            assert_eq!(placed, wanted);
            // The list `cells` built and the way a field was made do not count.
            let again = LayeredField::from_filled(width, height, placed, evidence).unwrap();
            assert_eq!(again, field);
        }
    }
}

#[test]
fn a_large_empty_field_takes_two_bits_a_cell() {
    // 10^8 cells: 4.8 GB as a list, 25 MB as bits and counts.
    let field = LayeredField::empty(10_000, 10_000).unwrap();
    assert_eq!(field.cell(9_999, 9_999), Some(&LayeredCell::empty()));
    assert_eq!(field.filled().count(), 0);
}

#[test]
fn cells_out_of_place_are_refused() {
    let make = |places: &[(usize, usize)]| {
        let cells = places.iter().map(|&p| (p, cell(0.0)));
        LayeredField::from_filled(3, 2, cells, FieldEvidence::default()).map(|f| f.filled().count())
    };
    assert_eq!(make(&[(0, 0), (2, 0), (0, 1)]), Ok(3));
    for bad in [
        &[(3, 0)][..],
        &[(0, 2)],
        &[(1, 0), (1, 0)],
        &[(0, 1), (2, 0)],
    ] {
        assert_eq!(
            make(bad),
            Err(LayeredFieldError::NodeOutsideField),
            "{bad:?}"
        );
    }
    let none = |w, h| LayeredField::empty(w, h).err();
    assert_eq!(none(0, 4), Some(LayeredFieldError::InvalidDimensions));
    assert_eq!(
        none(usize::MAX, 2),
        Some(LayeredFieldError::InvalidDimensions)
    );
}

#[test]
fn occupancy_is_derived_in_place() {
    let cells = grid(70, 3, 5, 40);
    let field = LayeredField::from_cells(70, 3, cells.clone(), FieldEvidence::default()).unwrap();
    let derived = field.derive_occupancy(Tolerance::MILLIMETRE).unwrap();
    for (k, given) in cells.iter().enumerate() {
        let now = derived.cell(k % 70, k / 70).unwrap();
        assert_eq!(now.surfaces(), given.surfaces());
        let wanted = given
            .surfaces()
            .first()
            .map(|s| Interval::new(s.w(), s.w() + 1.0));
        assert_eq!(now.occupancy().first().copied(), wanted);
    }
    let spans = cells.iter().filter(|c| !c.is_empty()).count();
    assert_eq!(derived.evidence().occupancy_spans, spans);
}
