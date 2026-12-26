//! Which providers there are, for which operation (#214).
//!
//! Each operation has its own registry, typed by its trait. A [`ProviderCatalog`]
//! lists what is in them all without their types, for an application that wants
//! to show, log or check what will run where. It selects nothing: dispatch stays
//! with the registries.

use crate::{BackendDescriptor, CapabilityId};

/// One provider of one operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct ProviderEntry {
    /// The operation it is registered for.
    pub capability: CapabilityId,
    /// Who it is, and the hardware it runs on.
    pub descriptor: BackendDescriptor,
    /// Its priority; the higher is asked first.
    pub priority: i32,
}

impl ProviderEntry {
    /// A provider registered for `capability`.
    #[must_use]
    pub const fn new(
        capability: CapabilityId,
        descriptor: BackendDescriptor,
        priority: i32,
    ) -> Self {
        Self {
            capability,
            descriptor,
            priority,
        }
    }
}

/// The providers of several registries.
///
/// ```
/// use axiolid_contracts::{
///     capability_ids, BackendDescriptor, BackendId, ExecutionTarget, ProviderCatalog, ProviderEntry,
/// };
///
/// let scalar = BackendDescriptor::new(BackendId::new("scalar"), ExecutionTarget::PortableCpu);
/// let catalog: ProviderCatalog = [
///     ProviderEntry::new(capability_ids::MESH_SECTION, scalar, 0),
///     ProviderEntry::new(capability_ids::MESH_BOOLEAN, scalar, 0),
/// ]
/// .into_iter()
/// .collect();
/// assert_eq!(catalog.providing(capability_ids::MESH_SECTION).count(), 1);
/// assert_eq!(catalog.capabilities().count(), 2);
/// ```
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ProviderCatalog {
    /// By capability, then as dispatch asks them.
    entries: Vec<ProviderEntry>,
}

impl ProviderCatalog {
    /// Every provider, by capability and then in the order dispatch asks them.
    pub fn entries(&self) -> impl ExactSizeIterator<Item = &ProviderEntry> {
        self.entries.iter()
    }

    /// The providers of one operation, in the order dispatch asks them.
    pub fn providing(&self, capability: CapabilityId) -> impl Iterator<Item = &ProviderEntry> {
        self.entries
            .iter()
            .filter(move |entry| entry.capability == capability)
    }

    /// The operations with a provider, each once.
    pub fn capabilities(&self) -> impl Iterator<Item = CapabilityId> + '_ {
        self.entries
            .chunk_by(|a, b| a.capability == b.capability)
            .map(|of_one| of_one[0].capability)
    }
}

impl Extend<ProviderEntry> for ProviderCatalog {
    fn extend<T: IntoIterator<Item = ProviderEntry>>(&mut self, entries: T) {
        self.entries.extend(entries);
        // Stable, as the registries' own order is.
        self.entries
            .sort_by_key(|entry| (entry.capability, core::cmp::Reverse(entry.priority)));
    }
}

impl FromIterator<ProviderEntry> for ProviderCatalog {
    fn from_iter<T: IntoIterator<Item = ProviderEntry>>(entries: T) -> Self {
        let mut catalog = Self::default();
        catalog.extend(entries);
        catalog
    }
}
