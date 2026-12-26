//! Which nodes of any graphs hold the same thing (#213).
//!
//! A [`NodeId`] belongs to one graph, so nothing carries over from a graph to the
//! one built after an edit. A [`ContentTable`] gives every node a [`ContentId`]: two
//! nodes have the same one when their payloads are the same to the last bit and
//! so are the contents of the nodes they refer to, whatever their graphs and
//! places there. What was worked out for a node can then be kept by its content.
//!
//! Contents are compared whole and not by a hash of them, so two that differ
//! never share an id. The payload is read through its wire form's serialisation
//! (ADR 0085), which names every field, so a field added to a node cannot be
//! forgotten here.

use std::collections::{HashMap, HashSet};

use serde::ser::{self, Serialize};

use crate::{GeometryGraph, NodeId, NodeTable};

/// The name a [`NodeId`] is serialised under, by which the reader here knows it.
pub(crate) const REFERENCE: &str = "axiolid::NodeId";

/// What a node and all below it hold, as one [`ContentTable`] numbers it.
///
/// Numbers of different tables have nothing to do with each other.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ContentId(u64);

/// The contents met so far, each with its number.
///
/// ```
/// use axiolid_core::Point3;
/// use axiolid_model::{ContentTable, GeometryGraphBuilder, GeometryNode};
///
/// let mut table = ContentTable::new();
/// let mut first = GeometryGraphBuilder::new();
/// let one = first.push(GeometryNode::Point3(Point3::ONE))?;
/// let first = first.finish(vec![one])?;
/// let mut second = GeometryGraphBuilder::new();
/// let zero = second.push(GeometryNode::Point3(Point3::ZERO))?;
/// let again = second.push(GeometryNode::Point3(Point3::ONE))?;
/// let second = second.finish(vec![zero, again])?;
///
/// let (a, b) = (table.identify(&first, &[one]), table.identify(&second, &[zero, again]));
/// assert_eq!(a.get(one), b.get(again));
/// assert_ne!(a.get(one), b.get(zero));
/// # Ok::<(), axiolid_model::GraphError>(())
/// ```
#[derive(Debug, Clone, Default)]
pub struct ContentTable {
    known: HashMap<Box<[u8]>, Known>,
    /// The next number. None is given twice, not after [`Self::retain`] either.
    next: u64,
}

impl ContentTable {
    /// A table that has met nothing.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// The contents of `roots` and of every node they are built from.
    ///
    /// A node whose payload cannot be read this way has none, nor has one built
    /// from it; no node of this crate is such.
    pub fn identify(&mut self, graph: &GeometryGraph, roots: &[NodeId]) -> NodeTable<ContentId> {
        let mut contents = NodeTable::new();
        for (id, node) in graph.reachable(roots) {
            let mut writer = Writer {
                bytes: Vec::new(),
                contents: &contents,
                graph: id,
                below: Vec::new(),
            };
            if node.serialize(&mut writer).is_err() {
                continue;
            }
            let Writer { bytes, below, .. } = writer;
            let known = self
                .known
                .entry(bytes.into_boxed_slice())
                .or_insert_with(|| {
                    self.next += 1;
                    Known {
                        id: ContentId(self.next),
                        below: below.into_boxed_slice(),
                    }
                });
            let content = known.id;
            // The node is this graph's, as the table's first was.
            let _ = contents.insert(id, content);
        }
        contents
    }

    /// Forget every content but those in `wanted` and what they are built from,
    /// without which they would not be known again. One met again later gets a
    /// new number.
    pub fn retain(&mut self, wanted: &HashSet<ContentId>) {
        let mut all: Vec<&Known> = self.known.values().collect();
        // A content is numbered after those it is built from, so one pass from the
        // last number reaches them all.
        all.sort_unstable_by_key(|known| core::cmp::Reverse(known.id));
        let mut kept = wanted.clone();
        for known in all {
            if kept.contains(&known.id) {
                kept.extend(known.below.iter().copied());
            }
        }
        self.known.retain(|_, known| kept.contains(&known.id));
    }

    /// How many contents are known.
    #[must_use]
    pub fn len(&self) -> usize {
        self.known.len()
    }

    /// Whether none is.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.known.is_empty()
    }

    /// Bytes the contents take.
    #[must_use]
    pub fn bytes(&self) -> usize {
        self.known.keys().map(|key| key.len()).sum()
    }
}

#[derive(Debug, Clone)]
struct Known {
    id: ContentId,
    /// The contents it is built from directly.
    below: Box<[ContentId]>,
}

/// Writes a payload so that different ones never write the same: every
/// number by its bits, every text and list after its length, every variant and
/// field by its name's place or name, and a reference by the content it leads to.
struct Writer<'c> {
    bytes: Vec<u8>,
    contents: &'c NodeTable<ContentId>,
    /// A node of the graph read.
    graph: NodeId,
    /// The contents met.
    below: Vec<ContentId>,
}

/// A payload with something the writer does not know.
#[derive(Debug)]
struct Unreadable;

impl core::fmt::Display for Unreadable {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str("a payload without a content")
    }
}

impl std::error::Error for Unreadable {}

impl ser::Error for Unreadable {
    fn custom<T: core::fmt::Display>(_: T) -> Self {
        Self
    }
}

impl Writer<'_> {
    fn number(&mut self, value: u64) {
        self.bytes.extend_from_slice(&value.to_le_bytes());
    }

    fn text(&mut self, text: &[u8]) {
        self.number(text.len() as u64);
        self.bytes.extend_from_slice(text);
    }
}

macro_rules! numbers {
    ($($name:ident: $type:ty => $bits:expr;)*) => {$(
        fn $name(self, value: $type) -> Result<(), Unreadable> {
            let bits: fn($type) -> u64 = $bits;
            self.number(bits(value));
            Ok(())
        }
    )*};
}

impl ser::Serializer for &mut Writer<'_> {
    type Ok = ();
    type Error = Unreadable;
    type SerializeSeq = Self;
    type SerializeTuple = Self;
    type SerializeTupleStruct = Self;
    type SerializeTupleVariant = Self;
    type SerializeMap = Self;
    type SerializeStruct = Self;
    type SerializeStructVariant = Self;

    numbers! {
        serialize_bool: bool => u64::from;
        serialize_i8: i8 => |v| i64::from(v) as u64;
        serialize_i16: i16 => |v| i64::from(v) as u64;
        serialize_i32: i32 => |v| i64::from(v) as u64;
        serialize_i64: i64 => |v| v as u64;
        serialize_u8: u8 => u64::from;
        serialize_u16: u16 => u64::from;
        serialize_u64: u64 => |v| v;
        serialize_f32: f32 => |v| u64::from(v.to_bits());
        serialize_f64: f64 => f64::to_bits;
        serialize_char: char => |v| u64::from(u32::from(v));
    }

    // A mesh's corners are its bulk.
    fn serialize_u32(self, value: u32) -> Result<(), Unreadable> {
        self.bytes.extend_from_slice(&value.to_le_bytes());
        Ok(())
    }

    fn serialize_str(self, value: &str) -> Result<(), Unreadable> {
        self.text(value.as_bytes());
        Ok(())
    }

    fn serialize_bytes(self, value: &[u8]) -> Result<(), Unreadable> {
        self.text(value);
        Ok(())
    }

    fn serialize_none(self) -> Result<(), Unreadable> {
        self.bytes.push(0);
        Ok(())
    }

    fn serialize_some<T: ?Sized + Serialize>(self, value: &T) -> Result<(), Unreadable> {
        self.bytes.push(1);
        value.serialize(self)
    }

    fn serialize_unit(self) -> Result<(), Unreadable> {
        Ok(())
    }

    fn serialize_unit_struct(self, _: &'static str) -> Result<(), Unreadable> {
        Ok(())
    }

    fn serialize_unit_variant(
        self,
        _: &'static str,
        index: u32,
        _: &'static str,
    ) -> Result<(), Unreadable> {
        self.serialize_u32(index)
    }

    fn serialize_newtype_struct<T: ?Sized + Serialize>(
        self,
        name: &'static str,
        value: &T,
    ) -> Result<(), Unreadable> {
        if name != REFERENCE {
            return value.serialize(self);
        }
        let start = self.bytes.len();
        value.serialize(&mut *self)?;
        let index = self.bytes[start..].try_into().map_err(|_| Unreadable)?;
        self.bytes.truncate(start);
        let node = NodeId::from_index(self.graph.graph(), u32::from_le_bytes(index) as usize);
        let content = *self.contents.get(node).ok_or(Unreadable)?;
        self.below.push(content);
        self.number(content.0);
        Ok(())
    }

    fn serialize_newtype_variant<T: ?Sized + Serialize>(
        self,
        _: &'static str,
        index: u32,
        _: &'static str,
        value: &T,
    ) -> Result<(), Unreadable> {
        self.serialize_u32(index)?;
        value.serialize(self)
    }

    fn serialize_seq(self, len: Option<usize>) -> Result<Self, Unreadable> {
        self.number(len.ok_or(Unreadable)? as u64);
        Ok(self)
    }

    fn serialize_tuple(self, len: usize) -> Result<Self, Unreadable> {
        self.serialize_seq(Some(len))
    }

    fn serialize_tuple_struct(self, _: &'static str, len: usize) -> Result<Self, Unreadable> {
        self.serialize_seq(Some(len))
    }

    fn serialize_tuple_variant(
        self,
        _: &'static str,
        index: u32,
        _: &'static str,
        len: usize,
    ) -> Result<Self, Unreadable> {
        self.serialize_u32(index)?;
        self.serialize_seq(Some(len))
    }

    fn serialize_map(self, len: Option<usize>) -> Result<Self, Unreadable> {
        self.serialize_seq(len)
    }

    fn serialize_struct(self, _: &'static str, len: usize) -> Result<Self, Unreadable> {
        self.serialize_seq(Some(len))
    }

    fn serialize_struct_variant(
        self,
        _: &'static str,
        index: u32,
        _: &'static str,
        len: usize,
    ) -> Result<Self, Unreadable> {
        self.serialize_u32(index)?;
        self.serialize_seq(Some(len))
    }

    fn is_human_readable(&self) -> bool {
        false
    }
}

macro_rules! items {
    ($($trait:ident :: $method:ident),*) => {$(
        impl ser::$trait for &mut Writer<'_> {
            type Ok = ();
            type Error = Unreadable;

            fn $method<T: ?Sized + Serialize>(&mut self, value: &T) -> Result<(), Unreadable> {
                value.serialize(&mut **self)
            }

            fn end(self) -> Result<(), Unreadable> {
                Ok(())
            }
        }
    )*};
}

items!(
    SerializeSeq::serialize_element,
    SerializeTuple::serialize_element,
    SerializeTupleStruct::serialize_field,
    SerializeTupleVariant::serialize_field
);

macro_rules! fields {
    ($($trait:ident),*) => {$(
        impl ser::$trait for &mut Writer<'_> {
            type Ok = ();
            type Error = Unreadable;

            // By name, as a field may be left out at its default.
            fn serialize_field<T: ?Sized + Serialize>(
                &mut self,
                name: &'static str,
                value: &T,
            ) -> Result<(), Unreadable> {
                self.text(name.as_bytes());
                value.serialize(&mut **self)
            }

            fn end(self) -> Result<(), Unreadable> {
                Ok(())
            }
        }
    )*};
}

fields!(SerializeStruct, SerializeStructVariant);

impl ser::SerializeMap for &mut Writer<'_> {
    type Ok = ();
    type Error = Unreadable;

    fn serialize_key<T: ?Sized + Serialize>(&mut self, key: &T) -> Result<(), Unreadable> {
        key.serialize(&mut **self)
    }

    fn serialize_value<T: ?Sized + Serialize>(&mut self, value: &T) -> Result<(), Unreadable> {
        value.serialize(&mut **self)
    }

    fn end(self) -> Result<(), Unreadable> {
        Ok(())
    }
}
