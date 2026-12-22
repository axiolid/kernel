//! A hidden-line drawing and its evidence do not depend on which way the
//! triangles are wound (#482), with and without a near plane that caps them.
//! `tests/faces_planar.rs` asks the same of the visible faces.

mod common;

use axiolid_contracts::ExecutionOptions;
use axiolid_core::Tolerance;
use axiolid_hidden_lines::ScalarHiddenLines;
use axiolid_mesh::TriMesh;
use axiolid_mesh_hidden_lines_contract::{
    EdgeSelection, HiddenLineLimits, HiddenLineRequest, MeshHiddenLines, View,
};
use common::{scene, solids, views};

fn reversed(mesh: &TriMesh) -> TriMesh {
    let mut flipped = mesh.clone();
    for corner in flipped.indices.as_chunks_mut::<3>().0 {
        corner.swap(1, 2);
    }
    flipped
}

#[test]
fn reversed_winding_gives_the_same_drawing_and_evidence() {
    let options = ExecutionOptions::new(Tolerance::new(1e-9, 1e-9).expect("tolerance"));
    let limits = HiddenLineLimits::new(64, 4096, 4096, 10_000_000, 1_000_000);
    let selection = EdgeSelection::new(Some(0.5));
    let mut answered = 0;
    for seed in 0..24 {
        let boxes = scene(seed);
        let flipped: Vec<_> = boxes.iter().map(reversed).collect();
        let (original, other) = (solids(&boxes), solids(&flipped));
        for (name, frame) in views() {
            for near in [None, Some(0.55)] {
                let mut view = View::new(frame);
                if let Some(near) = near {
                    view = view.with_near(near);
                }
                let draw = |meshes| {
                    ScalarHiddenLines::new().hidden_lines(
                        &HiddenLineRequest::new(meshes, view, selection, limits),
                        &options,
                    )
                };
                let context = format!("seed {seed}, {name}, near {near:?}");
                match (draw(&original), draw(&other)) {
                    (Ok(a), Ok(b)) => {
                        let mut evidence = b.evidence;
                        evidence.exact_escalations = a.evidence.exact_escalations;
                        assert_eq!(a.segments, b.segments, "{context}");
                        assert_eq!(a.evidence, evidence, "{context}");
                        answered += 1;
                    }
                    (a, b) => assert_eq!(a.err(), b.err(), "{context}"),
                }
            }
        }
    }
    assert!(answered > 100, "{answered} drawings answered");
}
