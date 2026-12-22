//! An exact value with its enclosure kept beside it.

use crate::dyadic::Dyadic;
use crate::interval::Interval;

/// A [`Dyadic`] and its [`Dyadic::enclosure`], computed once.
///
/// A value read by many filtered sign decisions (a vertex coordinate, a
/// plane's coefficient) is enclosed at every one of them;
/// [`crate::Arith::from_enclosed`] reads the kept enclosure instead. The pair
/// is built only from the value, so the enclosure always contains it.
#[derive(Debug, Clone, PartialEq)]
pub struct Enclosed {
    value: Dyadic,
    enclosure: Interval,
}

impl Enclosed {
    /// `value` with its enclosure.
    #[must_use]
    pub fn new(value: Dyadic) -> Self {
        Self {
            enclosure: value.enclosure(),
            value,
        }
    }

    /// The exact value.
    #[must_use]
    pub fn value(&self) -> &Dyadic {
        &self.value
    }

    /// The enclosure of [`Self::value`].
    #[must_use]
    pub fn enclosure(&self) -> Interval {
        self.enclosure
    }
}

impl From<Dyadic> for Enclosed {
    fn from(value: Dyadic) -> Self {
        Self::new(value)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arith::Arith;

    #[test]
    fn both_tiers_read_the_same_value() {
        let value = Dyadic::from_f64(0.1).mul(&Dyadic::from_f64(3.7));
        let kept = Enclosed::new(value.clone());
        assert_eq!(kept.enclosure(), value.enclosure());
        assert_eq!(Dyadic::from_enclosed(&kept), value);
        assert_eq!(
            Interval::from_enclosed(&kept),
            Interval::from_dyadic(&value)
        );
    }
}
