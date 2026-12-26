//! A compiler that keeps its results gives what a fresh one gives (#213).

use axiolid_contracts::{Determinism, ExecutionOptions};
use axiolid_core::{BooleanOperator, Plane3, Point2, Point3, Tolerance, Transform3, Vec3};
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::{CachedMeshCompiler, ReferenceMeshCompiler};
use axiolid_mesh_compile_contract::MeshCompiler;
use axiolid_model::{
    GeometryGraph, GeometryGraphBuilder, GeometryNode, Instance, NodeId, SolidOperation,
};
use axiolid_primitive::{HalfSpace, Primitive};
use axiolid_profile::{Profile, RectangleProfile};

fn fresh() -> ReferenceMeshCompiler<BoolmeshBoolean> {
    ReferenceMeshCompiler::new(BoolmeshBoolean::new())
}

fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::MILLIMETRE)
}

struct Lcg(u64);

impl Lcg {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 33) % n as u64) as usize
    }
}

/// A wall: its length, its openings, whether a slope cuts its top, and the size its
/// placement scales it to.
#[derive(Clone, Debug, PartialEq)]
struct Wall {
    length: f64,
    openings: Vec<(f64, bool)>,
    sloped: bool,
    scale: f64,
}

fn building(walls: &[Wall], unused: usize) -> (GeometryGraph, Vec<NodeId>) {
    let mut b = GeometryGraphBuilder::new();
    let mut push = |node: GeometryNode| b.push(node).unwrap();
    // Shifts every node's place in the graph.
    for _ in 0..unused {
        push(GeometryNode::Vector3(Vec3::X));
    }
    let slope = push(GeometryNode::HalfSpace(HalfSpace {
        boundary: Plane3 {
            origin: Point3::new(0.0, 0.0, 2.6),
            normal: Vec3::new(0.1, 0.0, 1.0).normalize(),
        },
        agreement: false,
    }));
    let walls: Vec<NodeId> = walls
        .iter()
        .enumerate()
        .map(|(k, wall)| {
            let profile = push(GeometryNode::Profile(Profile::Rectangle(
                RectangleProfile {
                    x: wall.length,
                    y: 0.3,
                    thickness: None,
                    outer_radius: None,
                    inner_radius: None,
                },
            )));
            let mut body = push(GeometryNode::SolidOperation(SolidOperation::Extrusion {
                profile,
                direction: Vec3::Z,
                depth: 3.0,
            }));
            for &(at, round) in &wall.openings {
                let tool = push(GeometryNode::Primitive(if round {
                    Primitive::Cylinder {
                        radius: 0.3,
                        height: 1.0,
                    }
                } else {
                    Primitive::Block {
                        x: 0.8,
                        y: 1.0,
                        z: 1.2,
                    }
                }));
                let turned = Transform3::from_rotation_x(std::f64::consts::FRAC_PI_2);
                let place = Transform3::from_translation(Vec3::new(at, 0.5, 1.0));
                let tool = push(GeometryNode::Instance(Instance {
                    source: tool,
                    transform: if round { place * turned } else { place },
                }));
                body = push(GeometryNode::SolidOperation(SolidOperation::Boolean {
                    left: body,
                    right: tool,
                    operator: BooleanOperator::Difference,
                }));
            }
            if wall.sloped {
                body = push(GeometryNode::SolidOperation(SolidOperation::Boolean {
                    left: body,
                    right: slope,
                    operator: BooleanOperator::Difference,
                }));
            }
            push(GeometryNode::Instance(Instance {
                source: body,
                transform: Transform3::from_translation(Vec3::new(0.0, 5.0 * k as f64, 0.0))
                    * Transform3::from_scale(Vec3::splat(wall.scale)),
            }))
        })
        .collect();
    let all = push(GeometryNode::Collection(walls.clone()));
    let mut roots = walls;
    roots.push(all);
    (b.finish(roots.clone()).unwrap(), roots)
}

fn random_wall(rng: &mut Lcg) -> Wall {
    Wall {
        length: 4.0 + rng.below(4) as f64,
        openings: (0..rng.below(3))
            .map(|k| (k as f64 * 1.5 - 1.2, rng.below(2) == 0))
            .collect(),
        sloped: rng.below(3) == 0,
        scale: [1.0, 1.0, 2.0, 0.5][rng.below(4)],
    }
}

/// Compiles both ways, compares to the last bit, and says how many nodes were
/// built and how many kept.
fn both(
    cached: &mut CachedMeshCompiler<BoolmeshBoolean>,
    (graph, roots): &(GeometryGraph, Vec<NodeId>),
    options: &ExecutionOptions,
) -> (usize, usize) {
    let done = cached.compile(graph, roots, options);
    let plain: Result<Vec<_>, _> = roots
        .iter()
        .map(|&root| fresh().compile_mesh_reported(graph, root, options))
        .collect();
    match (done, plain) {
        (Ok(done), Ok(plain)) => {
            assert_eq!(done.outcomes, plain);
            for (one, other) in done.outcomes.iter().zip(&plain) {
                let bits = |mesh: &axiolid_mesh::TriMesh| -> Vec<u64> {
                    let all = mesh.positions.iter().flat_map(|p| p.to_array());
                    all.map(f64::to_bits).collect()
                };
                assert_eq!(bits(&one.mesh), bits(&other.mesh));
            }
            let kept = done.work.iter().filter(|w| w.kept).count();
            (done.work.len() - kept, kept)
        }
        (done, plain) => {
            assert_eq!(
                done.map(|_| ()).map_err(|e| e.to_string()),
                plain.map(|_| ()).map_err(|e| e.to_string())
            );
            (0, 0)
        }
    }
}

#[test]
fn a_chain_of_edits_compiles_to_what_a_fresh_compiler_gives() {
    let mut rng = Lcg(213);
    let mut cached = CachedMeshCompiler::new(fresh());
    let mut walls: Vec<Wall> = (0..5).map(|_| random_wall(&mut rng)).collect();
    let (mut built, mut kept) = (0, 0);
    for step in 0..40 {
        let k = rng.below(walls.len());
        match rng.below(4) {
            0 => walls[k] = random_wall(&mut rng),
            1 => walls[k].scale = [1.0, 3.0][rng.below(2)],
            2 => walls[k].openings.push((1.9, rng.below(2) == 0)),
            _ => walls.swap(0, k),
        }
        walls[k].openings.truncate(3);
        let budget = [0.001, 0.01][usize::from(step % 7 == 6)];
        let options = options().with_chord_error(budget).unwrap();
        let (new, old) = both(&mut cached, &building(&walls, step % 3), &options);
        (built, kept) = (built + new, kept + old);
        if step % 5 == 4 {
            cached.forget_unused(1 + step as u64 % 2);
        }
    }
    assert!(built > 0 && kept > 100, "{built} built, {kept} kept");
}

#[test]
fn an_edit_builds_the_node_and_what_stands_on_it() {
    let wall = |length: f64| Wall {
        length,
        openings: vec![(-1.0, false), (1.0, true)],
        sloped: true,
        scale: 1.0,
    };
    let mut walls: Vec<Wall> = (0..6).map(|k| wall(5.0 + f64::from(k))).collect();
    let mut cached = CachedMeshCompiler::new(fresh());
    assert!(cached.is_empty());
    let (first, _) = both(&mut cached, &building(&walls, 0), &options());
    // Three booleans, an extrusion and a placement each, two tools and their
    // placements as each wall's place calls for them, and the whole.
    assert_eq!(first, 6 * (5 + 4) + 1);
    assert_eq!(cached.len(), first);
    assert!(cached.bytes() > 1_000);
    // Nothing changed but the graph: every root is kept.
    assert_eq!(both(&mut cached, &building(&walls, 7), &options()), (0, 7));
    // The whole is placed by nothing, so its walls serve it as they are.
    walls[2] = wall(9.5);
    let (graph, roots) = building(&walls, 1);
    let done = cached.compile(&graph, &roots, &options()).unwrap();
    let fresh_work: Vec<_> = done.work.iter().filter(|w| !w.kept).collect();
    assert_eq!(fresh_work.len(), 5 + 1);
    let of = |id: NodeId| graph.get(id).unwrap();
    assert!(matches!(
        of(fresh_work[0].node),
        GeometryNode::SolidOperation(SolidOperation::Extrusion { .. })
    ));
    assert!(fresh_work.iter().all(|w| w.triangles > 0));
    assert!(fresh_work.iter().any(|w| !w.time.is_zero()));
    assert!(done.work.iter().all(|w| !w.kept || w.time.is_zero()));
    cached.forget_unused(1);
    assert_eq!(both(&mut cached, &building(&walls, 0), &options()), (0, 7));
    let all = cached.len();
    walls.truncate(3);
    both(&mut cached, &building(&walls, 0), &options());
    cached.forget_unused(1);
    assert!(cached.len() < all, "the other walls are forgotten");
    cached.clear();
    assert!(cached.is_empty() && cached.bytes() == 0);
}

#[test]
fn another_budget_or_policy_is_not_served_from_the_kept() {
    let round = [Wall {
        length: 5.0,
        openings: vec![(0.0, true)],
        sloped: false,
        scale: 1.0,
    }];
    let graph = building(&round, 0);
    let mut cached = CachedMeshCompiler::new(fresh());
    let coarse = options().with_chord_error(0.05).unwrap();
    let count = |cached: &mut CachedMeshCompiler<_>, options: &ExecutionOptions| {
        let done = cached.compile(&graph.0, &graph.1, options).unwrap();
        done.outcomes[0].mesh.indices.len()
    };
    let fine = count(&mut cached, &options());
    assert!(count(&mut cached, &coarse) < fine);
    assert_eq!(count(&mut cached, &options()), fine);
    let all = cached.len();
    let (built, _) = both(
        &mut cached,
        &graph,
        &options().with_determinism(Determinism::Bitwise),
    );
    assert!(
        built > 0 && cached.len() < all,
        "another policy starts anew"
    );
}

#[test]
fn a_refusal_is_given_again_and_what_was_built_is_kept() {
    let mut b = GeometryGraphBuilder::new();
    let ball = b
        .push(GeometryNode::Primitive(Primitive::Sphere { radius: 1.0 }))
        .unwrap();
    let point = b.push(GeometryNode::Point2(Point2::ZERO)).unwrap();
    let both_of = b.push(GeometryNode::Collection(vec![point, ball])).unwrap();
    let graph = b.finish(vec![ball, both_of]).unwrap();
    let mut cached = CachedMeshCompiler::new(fresh());
    for _ in 0..2 {
        let refused = cached.compile(&graph, &[ball, both_of], &options());
        let plain = fresh().compile_mesh(&graph, both_of, &options());
        assert_eq!(
            refused.unwrap_err().to_string(),
            plain.unwrap_err().to_string()
        );
        assert_eq!(cached.len(), 1);
    }
    let done = cached.compile(&graph, &[ball], &options()).unwrap();
    assert!(done.work[0].kept);
}
