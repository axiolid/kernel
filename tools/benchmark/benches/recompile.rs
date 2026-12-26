//! Compiling a building again after an edit of one node (#213): 200 walls with five openings each, afresh and
//! by the compiler that keeps its results.
//!
//! ```bash
//! cargo bench -p axiolid-benchmark --bench recompile
//! ```

use std::hint::black_box;

use axiolid_contracts::ExecutionOptions;
use axiolid_core::{BooleanOperator, Tolerance, Transform3, Vec3};
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::{CachedMeshCompiler, ReferenceMeshCompiler};
use axiolid_mesh_compile_contract::MeshCompiler;
use axiolid_model::{
    GeometryGraph, GeometryGraphBuilder, GeometryNode, Instance, NodeId, SolidOperation,
};
use axiolid_primitive::Primitive;
use criterion::{criterion_group, criterion_main, Criterion};

/// Walls in rows, one of them `length` long.
fn building(length: f64) -> (GeometryGraph, Vec<NodeId>) {
    let mut builder = GeometryGraphBuilder::new();
    let mut push = |node| builder.push(node).expect("a valid node");
    let hole = push(GeometryNode::Primitive(Primitive::Cylinder {
        radius: 0.4,
        height: 1.0,
    }));
    let mut roots = Vec::new();
    for k in 0..200 {
        let x = if k == 100 { length } else { 12.0 };
        let mut wall = push(GeometryNode::Primitive(Primitive::Block {
            x,
            y: 0.3,
            z: 3.0,
        }));
        for opening in 0..5 {
            let at = Vec3::new(1.5 + 2.0 * f64::from(opening), 0.6, 1.5);
            let tool = push(GeometryNode::Instance(Instance {
                source: hole,
                transform: Transform3::from_translation(at)
                    * Transform3::from_rotation_x(std::f64::consts::FRAC_PI_2),
            }));
            wall = push(GeometryNode::SolidOperation(SolidOperation::Boolean {
                left: wall,
                right: tool,
                operator: BooleanOperator::Difference,
            }));
        }
        let place = Vec3::new(15.0 * f64::from(k % 10), 4.0 * f64::from(k / 10), 0.0);
        roots.push(push(GeometryNode::Instance(Instance {
            source: wall,
            transform: Transform3::from_translation(place),
        })));
    }
    let graph = builder.finish(roots.clone()).expect("a graph");
    (graph, roots)
}

fn recompile(c: &mut Criterion) {
    let options = ExecutionOptions::new(Tolerance::MILLIMETRE);
    let compiler = || ReferenceMeshCompiler::new(BoolmeshBoolean::new());
    let edits = [building(12.0), building(13.0)];
    let mut cached = CachedMeshCompiler::new(compiler());
    for (graph, roots) in &edits {
        let kept = cached.compile(graph, roots, &options).expect("meshes");
        let afresh = compiler()
            .compile_mesh_batch(graph, roots, &options)
            .expect("meshes");
        assert!(kept.outcomes.iter().map(|o| &o.mesh).eq(&afresh));
        let built = kept.work.iter().filter(|work| !work.kept).count();
        let time: std::time::Duration = kept.work.iter().map(|work| work.time).sum();
        eprintln!(
            "{built} nodes built in {time:?}, {} results kept, {} MB",
            cached.len(),
            cached.bytes() >> 20
        );
    }
    let mut group = c.benchmark_group("recompile");
    group.sample_size(10);
    group.bench_function("afresh", |b| {
        b.iter(|| black_box(compiler().compile_mesh_batch(&edits[1].0, &edits[1].1, &options)));
    });
    // Each call an edit: what neither of the last two used is forgotten.
    group.bench_function("keeping results, one wall edited", |b| {
        let mut length = 13.0;
        b.iter_batched(
            || {
                length += 0.01;
                building(length)
            },
            |(graph, roots)| {
                let done = cached.compile(&graph, &roots, &options);
                cached.forget_unused(1);
                black_box(done)
            },
            criterion::BatchSize::PerIteration,
        );
    });
    group.finish();
}

criterion_group!(benches, recompile);
criterion_main!(benches);
