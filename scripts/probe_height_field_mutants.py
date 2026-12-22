"""Mutation probe for the height-field overlay (#493, ADR 0113).

Each mutant breaks one decision the crate owes its caller (whether a field is
a function and continuous, where two fields cross, which is lower, what the
domain leaves out, where a boundary may be simplified, how a solid closes,
what a budget counts) and must turn a test red: the closed forms, the
refusals or the independent reading of seeded terrains.

Not probed: the check that a solid closes, which no input is known to fail,
and the end of a crossing segment beyond the overlap of its two pieces, which
cuts faces no result tells apart.
"""
import probe_lib

H = "crates/algorithms/planar/height-field/src/"
FIELD = H + "field.rs"
OVER = H + "overlay.rs"
CUT = H + "cut.rs"
SURF = H + "surface.rs"
SOLID = H + "solid.rs"
TESTS = ["-p", "axiolid-height-field"]

MUTANTS = [
    # The input.
    ('a clockwise triangle is taken as it is', FIELD,
     '        Some(Sign::Negative) => [a, c, b],',
     '        Some(Sign::Negative) => [a, b, c],'),
    ('a step above the tolerance is welded', FIELD,
     '            if step > tolerance {',
     '            if false && step > tolerance {'),
    ('the weld is not reported', FIELD,
     '            *welded = welded.max(step);',
     '            let _ = &welded;'),
    ('every patch is taken as flat', FIELD,
     '        if is_flat {',
     '        if true || is_flat {'),
    ('no patch is taken as flat', FIELD,
     '        if is_flat {',
     '        if false && is_flat {'),
    ('a region that is not convex is accepted', FIELD,
     '            } else if side != sense {\n                return None;',
     '            } else if side != sense {\n                continue;'),
    ('the triangle limit is per field', FIELD,
     '        read = read.saturating_add(count);',
     '        read = count;'),
    ('the domain has no edges', FIELD,
     '            rim.push([store.at(ring[k])?, store.at(ring[(k + 1) % ring.len()])?]);',
     '            let _ = (&rim, store.at(ring[k])?);'),
    # The overlay.
    ('an overlap within a field takes the later piece', OVER,
     '                if *label != NONE {',
     '                if false && *label != NONE {'),
    ('an uncovered domain passes', OVER,
     '            if mask.is_some() && labels.iter().all(|&label| label == NONE) {',
     '            if false && mask.is_some() && labels.iter().all(|&label| label == NONE) {'),
    ('the domain does not crop', OVER,
     '                if !covered {\n                    continue;',
     '                if false && !covered {\n                    continue;'),
    ('a step between pieces passes', OVER,
     '                if !same {',
     '                if false && !same {'),
    ('the faces are read on the other side', OVER,
     '            let side = usize::from(!left);',
     '            let side = usize::from(left);'),
    ('the order over a face is read on the other side', OVER,
     '        Ok(beside.signs(&form, 0, &mut 0)?[usize::from(!left)])',
     '        Ok(beside.signs(&form, 0, &mut 0)?[usize::from(left)])'),
    ('crossings are not cut', OVER,
     '                out.push(Segment { ends: [start, end] });',
     '                let _ = (&out, start, end);'),
    ('a chord takes the first two points found', OVER,
     '        high = later(points, high, at)?;',
     '        high = at;'),
    ('the crossing point is weighted the wrong way', OVER,
     '            a.mul(&Dyadic::from_f64(q))\n                .sub(&b.mul(&Dyadic::from_f64(p)))',
     '            a.mul(&Dyadic::from_f64(p))\n                .sub(&b.mul(&Dyadic::from_f64(q)))'),
    ('the candidates of a face are not charged', OVER,
     '            tree.query_aabb(&probe, &mut hits);\n            budget.charge(hits.len())?;\n            // Input order',
     '            tree.query_aabb(&probe, &mut hits);\n            // Input order'),
    # Rounding a result.
    ('straight-through vertices are kept', CUT,
     '            [a, b] => Ok(!straight(a, vertex, b)?),',
     '            [a, b] => Ok(true || !straight(a, vertex, b)?),'),
    ('bent vertices of two pieces are dropped', CUT,
     '            [a, b] => Ok(!straight(a, vertex, b)?),',
     '            [a, b] => Ok(false && !straight(a, vertex, b)?),'),
    ('a pinched ring is filled as one', CUT,
     '        if let Some(&from) = position.get(&vertex) {',
     '        if let Some(&from) = position.get(&vertex).filter(|_| false) {'),
    ('a hole is filled', CUT,
     '                    Ring::hole(ring)',
     '                    continue'),
    # The envelope.
    ('the envelopes are swapped', H + "lib.rs",
     '            Self::Lower => Ordering::Less,\n            Self::Upper => Ordering::Greater,',
     '            Self::Lower => Ordering::Greater,\n            Self::Upper => Ordering::Less,'),
    ('a tie goes to the last field', SURF,
     '                if order == which.wins() {',
     '                if order == which.wins() || order.is_eq() {'),
    ('a torn rim is welded', SURF,
     '                    let index = *vertices.entry((vertex, z.to_bits())).or_insert(next);',
     '                    let index = *vertices.entry((vertex, 0)).or_insert(next);'),
    ('a rim is called a crossing', SURF,
     '            let kind = if crossing {',
     '            let kind = if true || crossing {'),
    ('a curve runs with the second field on its left', SURF,
     '                (fields, ends[0].0, ends[1].0, left)',
     '                (fields, ends[1].0, ends[0].0, left)'),
    ('a curve runs through a branch', SURF,
     '                                    .map_or(true, |k| !simple[k].1);',
     '                                    .map_or(true, |_| false);'),
    # The solid.
    ('fields of one height enclose a solid', SOLID,
     '                if self.order(face, a, b)? == Ordering::Less {',
     '                if self.order(face, a, b)? != Ordering::Greater {'),
    ('the parts are not told apart', SOLID,
     '                    *part = Some(face);',
     '                    *part = Some(1);'),
    ('the bottom faces up', SOLID,
     '                            Level::Lower => builder.triangle([a, c, b], SolidFace::Lower(source)),',
     '                            Level::Lower => builder.triangle([a, b, c], SolidFace::Lower(source)),'),
    ('the walls are left out', SOLID,
     '                    if a != d {',
     '                    if false && a != d {'),
    ('the seam is not shared', SOLID,
     '                if on_outline.get(&vertex) == Some(&true) {',
     '                if false && on_outline.get(&vertex) == Some(&true) {'),
    ('the volume is six times too large', SOLID,
     '    round_ratio(&six, &Dyadic::from_f64(6.0))',
     '    round_ratio(&six, &Dyadic::from_f64(1.0))'),
    ('a field may lie below itself', SOLID,
     '        if lower == upper || lower.max(upper) >= self.field_count {',
     '        if lower.max(upper) >= self.field_count {'),
]

probe_lib.main(MUTANTS, timeout=900, tests=TESTS)
