//! What a caller knows of a graph's nodes, kept beside the graph.
//!
//! The graph names no source: an importer that wants to go back from a node to
//! the entity it came from keeps that in a [`NodeTable`], filled as it pushes.

use crate::graph::GraphError;
use crate::id::{GraphId, NodeId};

/// A value per node of one graph: where it came from, how often it is used,
/// anything the graph itself does not say.
///
/// It takes the first node's graph for its own. A node of another graph is
/// refused by [`NodeTable::insert`] and has no value, so a handle that got mixed
/// up never reads someone else's entry.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_model::{GeometryGraphBuilder, GeometryNode, NodeTable};
///
/// let mut builder = GeometryGraphBuilder::new();
/// let mut sources = NodeTable::new();
/// let origin = builder.push(GeometryNode::Point3(Point3::ZERO))?;
/// sources.insert(origin, "#12")?;
/// assert_eq!(sources.get(origin), Some(&"#12"));
/// # Ok::<(), axiolid_model::GraphError>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NodeTable<T> {
    owner: Option<GraphId>,
    values: Vec<Option<T>>,
}

impl<T> Default for NodeTable<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T> NodeTable<T> {
    /// An empty table, of no graph yet.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            owner: None,
            values: Vec::new(),
        }
    }

    /// Give `node` a value, and return the one it had.
    ///
    /// # Errors
    ///
    /// [`GraphError::ForeignReference`] for a node of another graph than the
    /// table's first; the table is as it was.
    pub fn insert(&mut self, node: NodeId, value: T) -> Result<Option<T>, GraphError> {
        if !node.belongs_to(*self.owner.get_or_insert(node.graph())) {
            return Err(GraphError::ForeignReference { reference: node });
        }
        if self.values.len() <= node.index() {
            self.values.resize_with(node.index() + 1, || None);
        }
        Ok(self.values[node.index()].replace(value))
    }

    /// The value of `node`; `None` without one, or for a node of another graph.
    #[must_use]
    pub fn get(&self, node: NodeId) -> Option<&T> {
        let own = self.owner.is_some_and(|owner| node.belongs_to(owner));
        own.then(|| self.values.get(node.index())?.as_ref())
            .flatten()
    }

    /// The nodes with a value, in graph order.
    pub fn iter(&self) -> impl Iterator<Item = (NodeId, &T)> {
        let owner = self.owner;
        self.values
            .iter()
            .enumerate()
            .filter_map(move |(index, value)| {
                Some((NodeId::from_index(owner?, index), value.as_ref()?))
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{GeometryGraphBuilder, GeometryNode};
    use axiolid_core::Vec3;

    #[test]
    fn a_table_keeps_a_value_per_node_of_its_graph() {
        let mut builder = GeometryGraphBuilder::new();
        let mut push = || builder.push(GeometryNode::Point3(Vec3::ZERO)).unwrap();
        let (a, b, c) = (push(), push(), push());
        let foreign = GeometryGraphBuilder::new()
            .push(GeometryNode::Point3(Vec3::ZERO))
            .unwrap();
        let mut table = NodeTable::new();
        assert_eq!(table.get(a), None);
        assert_eq!(table.insert(c, 3), Ok(None));
        assert_eq!(table.insert(a, 1), Ok(None));
        assert_eq!(table.insert(a, 2), Ok(Some(1)));
        assert_eq!((table.get(a), table.get(b)), (Some(&2), None));
        // Index 0, as `a` is, of another graph.
        assert_eq!(table.get(foreign), None);
        assert_eq!(
            table.insert(foreign, 9),
            Err(GraphError::ForeignReference { reference: foreign })
        );
        let all: Vec<_> = table.iter().collect();
        assert_eq!(all, [(a, &2), (c, &3)]);
    }
}
