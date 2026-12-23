//! Which side of a face its flags and its loop put it on (#531).
//!
//! `Face::orientation` is relative to the surface's normal and `FaceBound::orientation` to the
//! face: a loop, turned by its bound's flag, runs anticlockwise about the face's normal, as STEP
//! and IFC have it. Some producers walk a reversed face's loop about the surface's normal instead.
//! Every way to write one solid must give that solid.

mod common;

use std::collections::HashMap;

use axiolid_core::{Frame3, Point3, Scalar};
use axiolid_mesh_compile_contract::MeshClosure;
use axiolid_model::{GeometryGraphBuilder, NodeId};
use axiolid_surface::{Cylinder, Plane, Surface};
use axiolid_topology::{
    BRep, Edge, EdgeUse, Face, FaceBound, Loop, Orientation, Shell, Solid, Vertex,
};

use common::*;

/// How a producer writes one face.
#[derive(Debug, Clone, Copy)]
struct Writing {
    /// The surface's normal faces into the solid, and the face is reversed.
    inward: bool,
    /// The loop runs about the surface's normal, whichever way the face lies.
    about_surface: bool,
    /// The loop is stored the other way round and its bound says so.
    turned: bool,
}

impl Writing {
    fn all() -> impl Iterator<Item = Self> {
        (0..8).map(|k| Self {
            inward: k & 1 != 0,
            about_surface: k & 2 != 0,
            turned: k & 4 != 0,
        })
    }

    fn flag(self) -> Orientation {
        flag(self.inward)
    }

    /// Whether the loop is stored against the way it runs seen from outside.
    fn backwards(self) -> bool {
        (self.inward && self.about_surface) != self.turned
    }
}

fn flag(reversed: bool) -> Orientation {
    if reversed {
        Orientation::Reversed
    } else {
        Orientation::Forward
    }
}

fn backwards(mut uses: Vec<EdgeUse<NodeId>>) -> Vec<EdgeUse<NodeId>> {
    uses.reverse();
    for use_ in &mut uses {
        use_.orientation = flag(use_.orientation == Orientation::Forward);
    }
    uses
}

/// The unit box, its faces written one after the other as `writings` says, over and over.
fn cube(writings: &[Writing]) -> axiolid_contracts::GeomResult<Compiled> {
    let mut b = GeometryGraphBuilder::new();
    let mut brep: BRep<NodeId> = BRep::default();
    let at = |k: usize| {
        let bit = |n: usize| ((k >> n) & 1) as Scalar;
        Point3::new(bit(0), bit(1), bit(2))
    };
    let vertices: Vec<_> = (0..8)
        .map(|k| brep.add_vertex(Vertex { position: at(k) }))
        .collect();
    // Anticlockwise seen from outside.
    let quads = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let mut edges = HashMap::new();
    let mut faces = Vec::new();
    for (quad, writing) in quads.into_iter().zip(writings.iter().cycle()) {
        let [p, q, r, _] = quad.map(at);
        let x = (q - p).normalize();
        let out = x.cross(r - q).normalize();
        let z = if writing.inward { -out } else { out };
        let frame = Frame3 {
            origin: p,
            x,
            y: z.cross(x),
            z,
        };
        let plane = atomic(&mut b, Surface::Plane(Plane { frame }));
        let uses = (0..4)
            .map(|k| {
                let (from, to) = (quad[k], quad[(k + 1) % 4]);
                let ends = (from.min(to), from.max(to));
                let edge = *edges.entry(ends).or_insert_with(|| {
                    brep.add_edge(Edge {
                        start: vertices[ends.0],
                        end: vertices[ends.1],
                        curve: None,
                    })
                });
                EdgeUse {
                    edge,
                    orientation: flag(from > to),
                    pcurve: None,
                }
            })
            .collect();
        let edges = if writing.backwards() {
            backwards(uses)
        } else {
            uses
        };
        let loop_id = brep.add_loop(Loop { edges });
        faces.push(brep.add_face(Face {
            surface: Some(plane),
            bounds: vec![FaceBound {
                loop_id,
                orientation: flag(writing.turned),
                outer: true,
            }],
            orientation: writing.flag(),
        }));
    }
    let shell = brep.add_shell(Shell {
        faces: faces
            .into_iter()
            .map(|face| (face, Orientation::Forward))
            .collect(),
        closed: true,
    });
    brep.add_solid(Solid {
        outer: shell,
        voids: Vec::new(),
    });
    compile(b, brep)
}

fn assert_cube(name: &str, writings: &[Writing]) {
    let (mesh, closure, _) = cube(writings).unwrap_or_else(|e| panic!("{name}: {e}"));
    assert_eq!(closure, MeshClosure::Solid, "{name}");
    assert_watertight(name, &mesh);
    let volume = signed_volume(&mesh);
    assert!((volume - 1.0).abs() < 1e-12, "{name}: {volume}");
}

#[test]
fn a_box_is_one_solid_however_its_faces_are_written() {
    let all: Vec<Writing> = Writing::all().collect();
    for &writing in &all {
        assert_cube(&format!("{writing:?}"), &[writing]);
    }
    // Each face its own way, from every first one.
    for first in 0..all.len() {
        let mut turned = all.clone();
        turned.rotate_left(first);
        assert_cube(&format!("mixed from {first}"), &turned);
    }
}

/// The cylinder of `closed_wall_parts`, its loops stored the other way round where `turned` says
/// so: the wall's, the floor's (a face reversed on an upward plane) and the lid's.
#[test]
fn a_cylinder_is_one_solid_whichever_bounds_are_turned() {
    let support = |b: &mut GeometryGraphBuilder| {
        atomic(
            b,
            Surface::Cylinder(Cylinder {
                frame: frame_at(0.0),
                radius: RADIUS,
            }),
        )
    };
    let (volume, area) = (cylinder_solid().volume, cylinder_solid().area);
    for turned in 0..8_usize {
        let wall = Wall {
            pcurves: false,
            ..cylinder_wall(&support)
        };
        let (builder, parts) = closed_wall_parts(&wall);
        let mut brep: BRep<NodeId> = BRep::default();
        for vertex in parts.vertices() {
            brep.add_vertex(*vertex);
        }
        for edge in parts.edges() {
            brep.add_edge(edge.clone());
        }
        // Loops and faces are in one order.
        let other_way = |face: usize| (turned >> face) & 1 != 0;
        for (k, wire) in parts.loops().iter().enumerate() {
            let edges = wire.edges.clone();
            brep.add_loop(Loop {
                edges: if other_way(k) {
                    backwards(edges)
                } else {
                    edges
                },
            });
        }
        for (k, face) in parts.faces().iter().enumerate() {
            let mut face = face.clone();
            assert_eq!(face.bounds[0].loop_id.index(), k);
            face.bounds[0].orientation = flag(other_way(k));
            brep.add_face(face);
        }
        for shell in parts.shells() {
            brep.add_shell(shell.clone());
        }
        for solid in parts.solids() {
            brep.add_solid(solid.clone());
        }
        let name = format!("turned {turned:03b}");
        let (mesh, closure, report) =
            compile(builder, brep).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(closure, MeshClosure::Solid, "{name}");
        assert_watertight(&name, &mesh);
        let bound = report.bound.expect("certified");
        let off = (signed_volume(&mesh) - volume).abs();
        assert!(off <= bound * area, "{name}: off by {off}");
    }
}
