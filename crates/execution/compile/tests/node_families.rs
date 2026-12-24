//! Every family of graph node compiles or is refused by its name (#212), and a
//! refusal says at which node it arose (#211).
//!
//! [`NodeFamily::ALL`] is generated with the families, so one added to the model
//! has no fixture here and fails until it has one and a decision.

use axiolid_contracts::{ExecutionOptions, GeomError, GeomResult};
use axiolid_core::{
    Aabb, BooleanOperator, Frame2, Frame3, Interval, Plane3, Point2, Point3, Tolerance, Transform3,
    Vec2, Vec3,
};
use axiolid_curve::{Circle3, Curve2, Curve3, Line2, Line3, Polyline2, Polyline3};
use axiolid_mesh::{PolygonFace, PolygonMesh, TriMesh};
use axiolid_mesh_boolean_boolmesh::BoolmeshBoolean;
use axiolid_mesh_compile::{ReferenceExactCompiler, ReferenceMeshCompiler};
use axiolid_model::{
    CurveRelation, CurveSegment, CurveStation, GeometryGraph, GeometryGraphBuilder, GeometryNode,
    Instance, InstanceAtStation, MasterRepresentation, NodeFamily, NodeId, NodeTable, OpenProfile,
    OrientedCurveStation, PointOnCurve, PointOnSurface, RuledSide, RunStation, Section,
    SectionAtStation, SolidOperation, Station, StationFrame, StationOffsets, StationOrientation,
    StationedOpenSection, StationedSection, SurfaceRelation, SurfaceSides, Transition,
    TrimSelector, TrimmingPreference,
};
use axiolid_primitive::{HalfSpace, Primitive};
use axiolid_profile::{Profile, RectangleProfile};
use axiolid_surface::{Plane, Surface};
use axiolid_topology::BRep;

const FRAME: Frame3 = Frame3 {
    origin: Point3::ZERO,
    x: Vec3::X,
    y: Vec3::Y,
    z: Vec3::Z,
};

/// A builder with the nodes most fixtures refer to.
struct Scene {
    b: GeometryGraphBuilder,
    /// A rectangle about the origin, 0.2 by 0.1.
    profile: NodeId,
    /// From the origin 4 up along `z`.
    path: NodeId,
    /// From the origin along `x`.
    plan: NodeId,
    /// The plane `z = 0`.
    plane: NodeId,
    /// An open profile, a segment 0.5 wide.
    open: NodeId,
    /// The profile extruded by 1.
    body: NodeId,
    half_space: NodeId,
}

fn rectangle(x: f64, y: f64) -> Profile {
    Profile::Rectangle(RectangleProfile {
        x,
        y,
        thickness: None,
        outer_radius: None,
        inner_radius: None,
    })
}

fn segment2(a: Point2, b: Point2) -> Curve2 {
    Curve2::Polyline(Polyline2 {
        points: vec![a, b],
        closed: false,
    })
}

fn segment3(a: Point3, b: Point3) -> Curve3 {
    Curve3::Polyline(Polyline3 {
        points: vec![a, b],
        closed: false,
    })
}

impl Scene {
    fn new() -> Self {
        let mut b = GeometryGraphBuilder::new();
        let profile = b.push_value(rectangle(0.2, 0.1)).unwrap();
        let up = segment3(Point3::ZERO, Point3::new(0.0, 0.0, 4.0));
        let path = b.push_value(up).unwrap();
        let plan = Line2 {
            origin: Point2::ZERO,
            direction: Vec2::X,
        };
        let plan = b.push_value(Curve2::Line(plan)).unwrap();
        let plane = b
            .push_value(Surface::Plane(Plane { frame: FRAME }))
            .unwrap();
        let across = segment2(Point2::new(-0.25, 0.0), Point2::new(0.25, 0.0));
        let across = b.push_value(across).unwrap();
        let open = b.push_value(OpenProfile::new(across)).unwrap();
        let body = SolidOperation::Extrusion {
            profile,
            direction: Vec3::Z,
            depth: 1.0,
        };
        let body = b.push(GeometryNode::SolidOperation(body)).unwrap();
        let half_space = HalfSpace {
            boundary: Plane3 {
                origin: Point3::Z * 0.5,
                normal: Vec3::Z,
            },
            agreement: true,
        };
        let half_space = b.push(GeometryNode::HalfSpace(half_space)).unwrap();
        Self {
            b,
            profile,
            path,
            plan,
            plane,
            open,
            body,
            half_space,
        }
    }

    fn operation(&mut self, family: NodeFamily) -> Option<SolidOperation> {
        let (profile, path) = (self.profile, self.path);
        let bounded = (self.half_space, self.profile, Transform3::IDENTITY);
        Some(match family {
            NodeFamily::Extrusion => SolidOperation::Extrusion {
                profile,
                direction: Vec3::Z,
                depth: 1.0,
            },
            NodeFamily::TaperedExtrusion => SolidOperation::TaperedExtrusion {
                start_profile: profile,
                end_profile: self.b.push_value(rectangle(0.1, 0.05)).unwrap(),
                direction: Vec3::Z,
                depth: 1.0,
            },
            NodeFamily::Revolution => SolidOperation::Revolution {
                profile,
                axis_origin: Point3::new(1.0, 0.0, 0.0),
                axis_direction: Vec3::Y,
                angle: 1.0,
            },
            NodeFamily::TaperedRevolution => SolidOperation::TaperedRevolution {
                start_profile: profile,
                end_profile: self.b.push_value(rectangle(0.1, 0.05)).unwrap(),
                axis_origin: Point3::new(1.0, 0.0, 0.0),
                axis_direction: Vec3::Y,
                angle: 1.0,
            },
            NodeFamily::SweptDisk => SolidOperation::SweptDisk {
                directrix: path,
                radius: 0.1,
                inner_radius: None,
                parameter_range: None,
                fillet_radius: None,
            },
            NodeFamily::FixedReferenceSweep => SolidOperation::FixedReferenceSweep {
                profile,
                directrix: path,
                reference_direction: Vec3::X,
                parameter_range: None,
            },
            NodeFamily::SurfaceCurveSweep => {
                let along = segment3(Point3::ZERO, Point3::new(4.0, 0.0, 0.0));
                SolidOperation::SurfaceCurveSweep {
                    profile,
                    directrix: self.b.push_value(along).unwrap(),
                    reference_surface: self.plane,
                    parameter_range: None,
                }
            }
            NodeFamily::SectionedSpine => SolidOperation::SectionedSpine {
                spine: path,
                sections: [0.0, 4.0]
                    .map(|z| Section {
                        profile,
                        placement: Transform3::from_translation(Vec3::new(0.0, 0.0, z)),
                    })
                    .to_vec(),
            },
            NodeFamily::Boolean => SolidOperation::Boolean {
                left: self.body,
                right: self.half_space,
                operator: BooleanOperator::Difference,
            },
            NodeFamily::BoundedHalfSpace => SolidOperation::BoundedHalfSpace {
                half_space: bounded.0,
                boundary: bounded.1,
                placement: bounded.2,
            },
            NodeFamily::BoundedHalfSpaceAlongZ => SolidOperation::BoundedHalfSpaceAlongZ {
                half_space: bounded.0,
                boundary: bounded.1,
                placement: bounded.2,
            },
            NodeFamily::StationedSpine => SolidOperation::StationedSpine {
                directrix: self.plan,
                sections: [0.0, 4.0]
                    .map(|at| StationedSection {
                        profile,
                        station: Station::at(at),
                    })
                    .to_vec(),
                frame: StationFrame::Section,
            },
            NodeFamily::SectionsAtStations => SolidOperation::SectionsAtStations {
                directrix: self.plan,
                sections: [0.0, 4.0]
                    .map(|at| SectionAtStation::new(profile, Station::at(at)))
                    .to_vec(),
                frame: StationFrame::Section,
            },
            _ => return None,
        })
    }

    fn curve_relation(&mut self, family: NodeFamily) -> Option<CurveRelation> {
        let aside = StationOffsets::new(0.5, 0.0, 0.0);
        Some(match family {
            NodeFamily::CompositeCurve => CurveRelation::Composite {
                segments: vec![CurveSegment {
                    curve: self.path,
                    same_sense: true,
                    transition: Transition::Discontinuous,
                }],
            },
            NodeFamily::TrimmedCurve => CurveRelation::Trimmed {
                basis: self.plan,
                start: vec![TrimSelector::Parameter(0.0)],
                end: vec![TrimSelector::Parameter(1.0)],
                sense_agreement: true,
                preference: TrimmingPreference::Parameter,
            },
            NodeFamily::OffsetCurve => CurveRelation::Offset {
                basis: self.plan,
                distance: 0.5,
                reference_direction: None,
            },
            NodeFamily::SurfaceCurve => {
                let on = segment3(Point3::ZERO, Point3::X);
                CurveRelation::SurfaceCurve {
                    curve_3d: self.b.push_value(on).unwrap(),
                    sides: SurfaceSides::one(self.plane, self.plan),
                    master: MasterRepresentation::Curve3d,
                }
            }
            NodeFamily::ParameterCurve => CurveRelation::ParameterCurve {
                basis_surface: self.plane,
                reference_curve: self.plan,
            },
            NodeFamily::CurveOffsetByStations => CurveRelation::OffsetByStations {
                basis: self.plan,
                stations: vec![Station::new(0.0, aside), Station::new(4.0, aside)],
                frame: StationFrame::Section,
            },
            NodeFamily::CurveOffsetsAtStations => CurveRelation::OffsetsAtStations {
                basis: self.plan,
                stations: [0.0, 4.0]
                    .map(|at| RunStation::new(Station::new(at, aside)))
                    .to_vec(),
                frame: StationFrame::Section,
            },
            _ => return None,
        })
    }

    fn surface_relation(&mut self, family: NodeFamily) -> Option<SurfaceRelation> {
        let basis = self.plane;
        Some(match family {
            NodeFamily::CurveBoundedSurface => {
                let square = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
                let square = Curve2::Polyline(Polyline2 {
                    points: square.map(Point2::from).to_vec(),
                    closed: true,
                });
                SurfaceRelation::CurveBounded {
                    basis,
                    boundaries: vec![self.b.push_value(square).unwrap()],
                    implicit_outer: false,
                }
            }
            NodeFamily::RectangularTrimmedSurface => SurfaceRelation::RectangularTrimmed {
                basis,
                u: (0.0, 1.0),
                v: (0.0, 1.0),
                u_sense: true,
                v_sense: true,
            },
            NodeFamily::OffsetSurface => SurfaceRelation::Offset {
                basis,
                distance: 0.5,
                self_intersect: None,
            },
            NodeFamily::SurfaceOfLinearExtrusion => SurfaceRelation::LinearExtrusion {
                swept_curve: self.path,
                direction: Vec3::X,
            },
            NodeFamily::SurfaceOfRevolution => SurfaceRelation::Revolution {
                swept_curve: self.path,
                axis_origin: Point3::X,
                axis_direction: Vec3::Z,
            },
            NodeFamily::SectionedSurface => SurfaceRelation::SectionedSurface {
                directrix: self.plan,
                sections: [0.0, 4.0]
                    .map(|at| StationedOpenSection {
                        profile: self.open,
                        tags: vec![],
                        station: Station::at(at),
                    })
                    .to_vec(),
                frame: StationFrame::Section,
            },
            NodeFamily::OpenSectionsAtStations => SurfaceRelation::OpenSectionsAtStations {
                directrix: self.plan,
                sections: [0.0, 4.0]
                    .map(|at| SectionAtStation::new(self.open, Station::at(at)))
                    .to_vec(),
                frame: StationFrame::Section,
            },
            NodeFamily::RuledSurface => {
                let mut side = |origin, direction| {
                    let line = Curve3::Line(Line3 { origin, direction });
                    RuledSide::Curve {
                        curve: self.b.push_value(line).unwrap(),
                        interval: Interval {
                            start: 0.0,
                            end: 1.0,
                        },
                    }
                };
                SurfaceRelation::Ruled {
                    first: side(Point3::ZERO, Vec3::X),
                    second: side(Point3::Z, Vec3::Y),
                }
            }
            _ => return None,
        })
    }

    /// A well-formed node of `family`; `None` where there is none here.
    fn node(&mut self, family: NodeFamily) -> Option<GeometryNode> {
        if let Some(operation) = self.operation(family) {
            return Some(GeometryNode::SolidOperation(operation));
        }
        if let Some(relation) = self.curve_relation(family) {
            return Some(GeometryNode::CurveRelation(relation));
        }
        if let Some(relation) = self.surface_relation(family) {
            return Some(GeometryNode::SurfaceRelation(relation));
        }
        let corners = [Point3::ZERO, Point3::X, Point3::Y, Point3::Z];
        let faces = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
        let station = CurveStation::new(self.plan, Station::at(1.0));
        let oriented = OrientedCurveStation::new(station, StationOrientation::default());
        Some(match family {
            NodeFamily::Point2 => GeometryNode::Point2(Point2::ZERO),
            NodeFamily::Point3 => GeometryNode::Point3(Point3::ZERO),
            NodeFamily::Vector2 => GeometryNode::Vector2(Vec2::X),
            NodeFamily::Vector3 => GeometryNode::Vector3(Vec3::X),
            NodeFamily::Frame2 => GeometryNode::Frame2(Frame2 {
                origin: Point2::ZERO,
                x: Vec2::X,
                y: Vec2::Y,
            }),
            NodeFamily::Frame3 => GeometryNode::Frame3(FRAME),
            NodeFamily::Transform => GeometryNode::Transform(Transform3::IDENTITY),
            NodeFamily::PointList2 => GeometryNode::PointList2(vec![Point2::ZERO]),
            NodeFamily::PointList3 => GeometryNode::PointList3(vec![Point3::ZERO]),
            NodeFamily::Curve2 => {
                GeometryNode::Curve2(segment2(Point2::ZERO, Point2::new(1.0, 0.0)))
            }
            NodeFamily::Curve3 => GeometryNode::Curve3(Curve3::Circle(Circle3 {
                frame: FRAME,
                radius: 1.0,
            })),
            NodeFamily::PointOnCurve => GeometryNode::PointOnCurve(PointOnCurve {
                curve: self.path,
                parameter: 0.5,
            }),
            NodeFamily::Surface => GeometryNode::Surface(Surface::Plane(Plane { frame: FRAME })),
            NodeFamily::PointOnSurface => GeometryNode::PointOnSurface(PointOnSurface {
                surface: self.plane,
                u: 0.5,
                v: 0.5,
            }),
            NodeFamily::Profile => GeometryNode::Profile(rectangle(1.0, 1.0)),
            NodeFamily::OpenProfile => {
                let path = segment2(Point2::ZERO, Point2::new(1.0, 0.0));
                GeometryNode::OpenProfile(OpenProfile::new(self.b.push_value(path).unwrap()))
            }
            NodeFamily::Primitive => GeometryNode::Primitive(Primitive::Sphere { radius: 1.0 }),
            NodeFamily::HalfSpace => GeometryNode::HalfSpace(HalfSpace {
                boundary: Plane3 {
                    origin: Point3::ZERO,
                    normal: Vec3::Z,
                },
                agreement: true,
            }),
            NodeFamily::BRep => GeometryNode::BRep(tetrahedron(&corners, &faces)),
            NodeFamily::PolygonMesh => GeometryNode::PolygonMesh(PolygonMesh {
                positions: corners.to_vec(),
                faces: faces
                    .map(|face| PolygonFace {
                        outer: face.to_vec(),
                        holes: vec![],
                    })
                    .to_vec(),
            }),
            NodeFamily::TriMesh => {
                let indices = faces.iter().flatten().copied().collect();
                GeometryNode::TriMesh(TriMesh::new(corners.to_vec(), indices))
            }
            NodeFamily::BoundingBox => GeometryNode::BoundingBox(Aabb {
                min: Point3::ZERO,
                max: Point3::ONE,
            }),
            NodeFamily::Instance => GeometryNode::Instance(Instance {
                source: self.body,
                transform: Transform3::IDENTITY,
            }),
            NodeFamily::Collection => GeometryNode::Collection(vec![self.body]),
            NodeFamily::CurveStation => GeometryNode::CurveStation(station),
            NodeFamily::OrientedCurveStation => GeometryNode::OrientedCurveStation(oriented),
            NodeFamily::InstanceAtStation => {
                GeometryNode::InstanceAtStation(InstanceAtStation::new(self.body, oriented))
            }
            _ => return None,
        })
    }
}

fn tetrahedron(corners: &[Point3], faces: &[[u32; 3]]) -> BRep<NodeId> {
    use axiolid_topology::{Edge, EdgeUse, Face, FaceBound, Loop, Orientation, Shell, Solid};
    let mut brep = BRep::default();
    let vertices: Vec<_> = corners
        .iter()
        .map(|&position| brep.add_vertex(axiolid_topology::Vertex { position }))
        .collect();
    let mut edges = std::collections::BTreeMap::new();
    let mut sides = Vec::new();
    for face in faces {
        let uses = (0..3).map(|i| {
            let (a, b) = (face[i], face[(i + 1) % 3]);
            let edge = *edges.entry((a.min(b), a.max(b))).or_insert_with(|| {
                brep.add_edge(Edge {
                    start: vertices[a.min(b) as usize],
                    end: vertices[a.max(b) as usize],
                    curve: None,
                })
            });
            EdgeUse {
                edge,
                orientation: if a < b {
                    Orientation::Forward
                } else {
                    Orientation::Reversed
                },
                pcurve: None,
            }
        });
        let loop_id = Loop {
            edges: uses.collect(),
        };
        let loop_id = brep.add_loop(loop_id);
        let face = brep.add_face(Face {
            surface: None,
            bounds: vec![FaceBound {
                loop_id,
                orientation: Orientation::Forward,
                outer: true,
            }],
            orientation: Orientation::Forward,
        });
        sides.push((face, Orientation::Forward));
    }
    let outer = brep.add_shell(Shell {
        faces: sides,
        closed: true,
    });
    brep.add_solid(Solid {
        outer,
        voids: vec![],
    });
    brep
}

fn graph_of(family: NodeFamily) -> (GeometryGraph, NodeId) {
    let mut scene = Scene::new();
    let node = scene
        .node(family)
        .unwrap_or_else(|| panic!("no node of the family {family}: add one, and what it does"));
    assert_eq!(node.family(), family);
    let root = scene.b.push(node).unwrap();
    (scene.b.finish(vec![root]).unwrap(), root)
}

fn options() -> ExecutionOptions {
    ExecutionOptions::new(Tolerance::MILLIMETRE)
}

fn mesh_compiler() -> ReferenceMeshCompiler<BoolmeshBoolean> {
    ReferenceMeshCompiler::new(BoolmeshBoolean::new())
}

/// The families that `outcome` refuses, each of them by its name.
fn refused<T>(outcome: impl Fn(&GeometryGraph, NodeId) -> GeomResult<T>) -> Vec<NodeFamily> {
    let mut refused = Vec::new();
    for &family in NodeFamily::ALL {
        let (graph, root) = graph_of(family);
        match outcome(&graph, root) {
            Ok(_) => {}
            Err(GeomError::UnsupportedInput { input, .. }) => {
                // The two bounded half-spaces are refused in the same words.
                let name = family.name().trim_end_matches(" along z");
                assert!(input.contains(name), "{family} is refused as {input}");
                refused.push(family);
            }
            Err(other) => panic!("{family} is refused without its name: {other:?}"),
        }
    }
    refused
}

/// What is no body in any compiler: values, curves, surfaces without bounds,
/// profiles, positions, and half-spaces without a subject.
const NO_BODY: [NodeFamily; 32] = [
    NodeFamily::Point2,
    NodeFamily::Point3,
    NodeFamily::Vector2,
    NodeFamily::Vector3,
    NodeFamily::Frame2,
    NodeFamily::Frame3,
    NodeFamily::Transform,
    NodeFamily::PointList2,
    NodeFamily::PointList3,
    NodeFamily::Curve2,
    NodeFamily::Curve3,
    NodeFamily::CompositeCurve,
    NodeFamily::TrimmedCurve,
    NodeFamily::OffsetCurve,
    NodeFamily::SurfaceCurve,
    NodeFamily::ParameterCurve,
    NodeFamily::CurveOffsetByStations,
    NodeFamily::CurveOffsetsAtStations,
    NodeFamily::PointOnCurve,
    NodeFamily::Surface,
    NodeFamily::OffsetSurface,
    NodeFamily::SurfaceOfLinearExtrusion,
    NodeFamily::SurfaceOfRevolution,
    NodeFamily::PointOnSurface,
    NodeFamily::Profile,
    NodeFamily::OpenProfile,
    NodeFamily::HalfSpace,
    NodeFamily::BoundedHalfSpace,
    NodeFamily::BoundedHalfSpaceAlongZ,
    NodeFamily::BoundingBox,
    NodeFamily::CurveStation,
    NodeFamily::OrientedCurveStation,
];

/// The bodies without an exact boundary construction: open sheets, meshes and
/// solids whose exact faces are not built.
const NOT_EXACT: [NodeFamily; 14] = [
    NodeFamily::CurveBoundedSurface,
    NodeFamily::RectangularTrimmedSurface,
    NodeFamily::SectionedSurface,
    NodeFamily::OpenSectionsAtStations,
    NodeFamily::RuledSurface,
    NodeFamily::TaperedExtrusion,
    NodeFamily::TaperedRevolution,
    NodeFamily::FixedReferenceSweep,
    NodeFamily::SurfaceCurveSweep,
    NodeFamily::SectionedSpine,
    NodeFamily::BRep,
    NodeFamily::PolygonMesh,
    NodeFamily::TriMesh,
    NodeFamily::Collection,
];

#[test]
fn every_family_compiles_to_a_mesh_or_is_refused_by_name() {
    let compiler = mesh_compiler();
    let found =
        refused(|graph, root| compiler.compile_mesh_with_deviation(graph, root, &options()));
    assert_eq!(found, NO_BODY);
}

#[test]
fn every_family_compiles_exactly_or_is_refused_by_name() {
    let compiler = ReferenceExactCompiler::new();
    let found = refused(|graph, root| compiler.compile_exact_with_report(graph, root, &options()));
    let mut expected = [&NO_BODY[..], &NOT_EXACT[..]].concat();
    expected.sort_unstable();
    assert_eq!(found, expected);
}

/// An importer's own names of the nodes it pushed, read back from a refusal deep
/// in the graph; the graph has none of them.
#[test]
fn a_refusal_names_the_node_an_importer_knows() {
    let mut scene = Scene::new();
    let mut sources = NodeTable::new();
    let mut push = |b: &mut GeometryGraphBuilder, name: &'static str, node: GeometryNode| {
        let id = b.push(node).unwrap();
        assert_eq!(sources.insert(id, name), Ok(None));
        id
    };
    let placed = |source| {
        GeometryNode::Instance(Instance {
            source,
            transform: Transform3::from_scale(Vec3::splat(2.0)),
        })
    };
    let sphere = GeometryNode::Primitive(Primitive::Sphere { radius: 0.15 });
    let sphere = push(&mut scene.b, "#7 a sphere", sphere);
    let moved = push(&mut scene.b, "#8 its placement", placed(sphere));
    let cut = GeometryNode::SolidOperation(SolidOperation::Boolean {
        left: scene.body,
        right: moved,
        operator: BooleanOperator::Difference,
    });
    let cut = push(&mut scene.b, "#9 a cut", cut);
    let axis = push(
        &mut scene.b,
        "#10 an axis",
        GeometryNode::Curve3(Curve3::Line(Line3 {
            origin: Point3::ZERO,
            direction: Vec3::Z,
        })),
    );
    let drawn = push(&mut scene.b, "#11 its placement", placed(axis));
    let product = GeometryNode::Collection(vec![cut, drawn, scene.body]);
    let product = push(&mut scene.b, "#12 a product", product);
    let graph = scene.b.finish(vec![product]).unwrap();

    let refusal = mesh_compiler()
        .compile_mesh_located(&graph, product, &options())
        .expect_err("an axis has no mesh");
    assert_eq!(sources.get(refusal.node), Some(&"#10 an axis"));
    let plain = mesh_compiler().compile_mesh_with_deviation(&graph, product, &options());
    assert_eq!(plain.unwrap_err(), refusal.error);
    assert_eq!(refusal.to_string(), format!("{axis}: {}", refusal.error));

    // The cut meshes; exactly, the scale its sphere is placed at is what it is refused for.
    let compiler = ReferenceExactCompiler::new();
    let refusal = compiler
        .compile_exact_located(&graph, cut, &options())
        .expect_err("no exact boundary is placed at a scale");
    assert_eq!(sources.get(refusal.node), Some(&"#8 its placement"));
    let plain = compiler.compile_exact_with_report(&graph, cut, &options());
    assert_eq!(plain.unwrap_err(), refusal.error);
    assert!(compiler
        .compile_exact_located(&graph, scene.body, &options())
        .is_ok());

    // Everything the product is made of, for a report over a whole model.
    let named = graph.reachable(&[product]);
    let named = named.filter(|(id, _)| sources.get(*id).is_some());
    assert_eq!(named.count(), 6);
}
