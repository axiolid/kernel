//! Where in a graph a compilation was refused (#211).

use core::fmt;

use axiolid_contracts::GeomError;
use axiolid_model::NodeId;

/// A refusal and the node it arose at: the one that was being compiled, not one
/// above it that needs it.
///
/// A node the compilers read in place, a sweep's directrix or its profile, is not
/// compiled by itself; what is wrong with it is said of the sweep.
///
/// An importer that keeps its source entities in an
/// [`axiolid_model::NodeTable`] looks the node up there.
#[derive(Debug, Clone, PartialEq)]
pub struct Refusal {
    /// The node that could not be compiled.
    pub node: NodeId,
    /// Why.
    pub error: GeomError,
}

impl fmt::Display for Refusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.node, self.error)
    }
}

impl std::error::Error for Refusal {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.error)
    }
}
