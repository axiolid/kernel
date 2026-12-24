//! Data attached to the elements of a halfedge mesh (#140).

use core::marker::PhantomData;
use core::ops::{Index, IndexMut};

use super::{EdgeId, FaceId, HalfedgeId, HalfedgeRemap, VertexId};

mod sealed {
    pub trait Sealed {}
}

/// An id of an element of a [`HalfedgeMesh`](super::HalfedgeMesh), which an
/// [`ElementMap`] is keyed by.
pub trait ElementId: Copy + sealed::Sealed {
    /// Index into the mesh's arrays.
    fn position(self) -> usize;

    /// The new id of the element of old index `old`, `None` where it was removed or never was.
    fn moved(remap: &HalfedgeRemap, old: usize) -> Option<Self>;
}

macro_rules! element_id {
    ($name:ident, $table:ident) => {
        impl sealed::Sealed for $name {}

        impl ElementId for $name {
            fn position(self) -> usize {
                self.index()
            }

            fn moved(remap: &HalfedgeRemap, old: usize) -> Option<Self> {
                remap.$table.get(old).copied().flatten()
            }
        }
    };
}

element_id!(VertexId, vertices);
element_id!(EdgeId, edges);
element_id!(FaceId, faces);

impl sealed::Sealed for HalfedgeId {}

impl ElementId for HalfedgeId {
    fn position(self) -> usize {
        self.index()
    }

    fn moved(remap: &HalfedgeRemap, old: usize) -> Option<Self> {
        remap.halfedge(HalfedgeId(u32::try_from(old).ok()?))
    }
}

/// One value per element of a mesh: per vertex, edge, halfedge or face, by the id it is keyed
/// with.
///
/// The map stands beside the mesh, not in it: an algorithm holds as many as it needs, and an
/// edit does not know them. An element the map was never told about, such as a vertex an edit
/// has just made, has the default value, so nothing needs resizing; what a new element should
/// have instead is for the caller to set, as only it knows whether its values blend. The value
/// of a removed element stays until [`ElementMap::compact`].
///
/// A value per *corner* of a face is one per halfedge: the corner at `source(h)` in `face(h)`.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_mesh::{ElementMap, FaceId, HalfedgeMesh};
///
/// let square = [Point3::ZERO, Point3::X, Point3::new(1.0, 1.0, 0.0), Point3::Y];
/// let mut mesh = HalfedgeMesh::from_faces(square.to_vec(), &[[0, 1, 2], [0, 2, 3]])?;
/// let mut material = ElementMap::<FaceId, u32>::new(0);
/// let [first, second] = [FaceId::new(0), FaceId::new(1)];
/// material[first] = 7;
/// material[second] = 9;
/// mesh.remove_face(first).expect("it leaves the mesh a manifold");
/// material.compact(&mesh.compact());
/// // The second face is the first one now.
/// assert_eq!(material[first], 9);
/// # Ok::<(), axiolid_mesh::HalfedgeBuildError>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ElementMap<Id, T> {
    values: Vec<T>,
    default: T,
    id: PhantomData<Id>,
}

impl<Id: ElementId, T: Clone> ElementMap<Id, T> {
    /// A map in which every element has the value `default`.
    #[must_use]
    pub fn new(default: T) -> Self {
        Self {
            values: Vec::new(),
            default,
            id: PhantomData,
        }
    }

    /// A map with the values of the first elements in id order, and `default` for any other: a
    /// mesh built from an index buffer numbers its vertices and faces as the buffer does.
    #[must_use]
    pub fn from_values(values: Vec<T>, default: T) -> Self {
        Self {
            values,
            default,
            id: PhantomData,
        }
    }

    /// Follow a mesh through [`HalfedgeMesh::compact`](super::HalfedgeMesh::compact): every
    /// live element's value goes to its new id, and the removed ones' are dropped.
    pub fn compact(&mut self, remap: &HalfedgeRemap) {
        let mut moved: Vec<T> = Vec::with_capacity(self.values.len());
        for (old, value) in core::mem::take(&mut self.values).into_iter().enumerate() {
            let Some(id) = Id::moved(remap, old) else {
                continue;
            };
            // Live elements keep their order, so a new id is never behind.
            moved.resize(id.position(), self.default.clone());
            moved.push(value);
        }
        self.values = moved;
    }
}

impl<Id: ElementId, T> Index<Id> for ElementMap<Id, T> {
    type Output = T;

    fn index(&self, id: Id) -> &T {
        self.values.get(id.position()).unwrap_or(&self.default)
    }
}

impl<Id: ElementId, T: Clone> IndexMut<Id> for ElementMap<Id, T> {
    fn index_mut(&mut self, id: Id) -> &mut T {
        let at = id.position();
        if at >= self.values.len() {
            self.values.resize(at + 1, self.default.clone());
        }
        &mut self.values[at]
    }
}
