//! Closed walks on a closed surface of genus two or more, up to free homotopy (#530).
//!
//! The surface is one polygon of `n = 4g` sides glued along its one relator. Join its middle to
//! each of its corners: the `n` spokes, all between the one corner point and the middle, cut the
//! surface into `2g` quads, one about each generator, with `n` of them round either point. A
//! generator runs across its quad, so it slides onto two spokes, and a word becomes a closed
//! walk of spokes, named by the polygon's corners they end in.
//!
//! The *turn* of a walk at a point is how many quads lie on its right there. A turn of 0 is a
//! spur. A turn of 1 is pushed across its quad, which takes 1 off the turns on either side of it
//! as counted on the right, and leaves -1. A stretch `-1 -2 ... -2 -1` has a row of quads on its
//! left whose far side is two spokes shorter, and so has its mirror on the right.
//!
//! With eight quads or more round every point a closed walk without spurs and such stretches is
//! a shortest one, and among those of its class exactly one, up to where it starts, has no turn
//! of 1 and not every turn 2: the rightmost (Lazarus and Rivaud 2012; Erickson and Whittlesey,
//! *Transforming curves on surfaces redux*, 2013). [`Quads::canonical`] pushes a walk there.

use crate::homotopy::{inverse, Letter};

/// Whether two closed walks are one, up to which corner point they start at.
pub(crate) fn turned_alike(a: &[usize], b: &[usize]) -> bool {
    a.len() == b.len()
        && (a.is_empty()
            || (0..a.len())
                .step_by(2)
                .any(|k| a[k..] == b[..a.len() - k] && a[..k] == b[a.len() - k..]))
}

/// The spokes of one polygon.
#[derive(Debug, Clone)]
pub(crate) struct Quads {
    /// Per letter, the side of the polygon it is.
    place: Vec<usize>,
    /// Per side, the one it is glued to.
    across: Vec<usize>,
    /// Per spoke, how many quads clockwise from spoke 0 it leaves the corner point.
    around: Vec<usize>,
}

impl Quads {
    /// Of a relator in which every letter and its inverse occur once, round one point.
    pub(crate) fn new(relator: &[Letter]) -> Self {
        let n = relator.len();
        let mut place = vec![0; n];
        for (k, &letter) in relator.iter().enumerate() {
            place[letter as usize] = k;
        }
        let glued = |&l: &Letter| place[inverse(l) as usize];
        let across: Vec<usize> = relator.iter().map(glued).collect();
        let mut around = vec![0; n];
        let mut spoke = 0;
        for k in 0..n {
            around[spoke] = k;
            // Over the side that starts at this corner, to the corner at the end of its twin.
            spoke = (across[spoke] + 1) % n;
        }
        Self {
            place,
            across,
            around,
        }
    }

    fn sides(&self) -> usize {
        self.across.len()
    }

    /// The turn from spoke `from` to spoke `to`, at the middle or at the corner point.
    fn turn(&self, from: usize, to: usize, middle: bool) -> usize {
        let n = self.sides();
        if middle {
            (to + n - from) % n
        } else {
            (self.around[from] + n - self.around[to]) % n
        }
    }

    /// The other two spokes of the quad between `from` and `to`, whose turn is 1 or -1.
    fn over(&self, from: usize, to: usize, middle: bool) -> [usize; 2] {
        let n = self.sides();
        if middle {
            // The side between the two corners, and its twin, run the other way.
            let side = if (from + 1) % n == to { from } else { to };
            let twin = self.across[side];
            if side == from {
                [(twin + 1) % n, twin]
            } else {
                [twin, (twin + 1) % n]
            }
        } else if (self.across[from] + 1) % n == to {
            // Over the side that starts here.
            [(from + 1) % n, self.across[from]]
        } else {
            // Over the side that ends here.
            let side = (from + n - 1) % n;
            [side, (self.across[side] + 1) % n]
        }
    }

    /// The rightmost shortest closed walk of a word's class, empty for the identity. It starts
    /// at the corner point.
    pub(crate) fn canonical(&self, word: &[Letter]) -> Vec<usize> {
        let n = self.sides();
        let ends = |&letter: &Letter| {
            let side = self.place[letter as usize];
            [side, (side + 1) % n]
        };
        let mut walk: Vec<usize> = word.iter().flat_map(ends).collect();
        loop {
            self.shorten(&mut walk);
            let len = walk.len();
            if len == 0 {
                return walk;
            }
            let turns: Vec<usize> = (0..len).map(|i| self.turn_after(&walk, i)).collect();
            if let Some(at) = turns.iter().position(|&t| t == 1) {
                self.push(&mut walk, at);
            } else if turns.iter().all(|&t| t == 2) {
                // A row of quads on the right all the way round: its other side.
                return (0..len).map(|i| self.far_side(&walk, i)).collect();
            } else {
                return walk;
            }
        }
    }

    /// The turn between spokes `i` and `i + 1` of a closed walk that starts at the corner point.
    fn turn_after(&self, walk: &[usize], i: usize) -> usize {
        self.turn(walk[i], walk[(i + 1) % walk.len()], i.is_multiple_of(2))
    }

    /// Push a closed walk across the quad between its spokes `i` and `i + 1`.
    fn push(&self, walk: &mut [usize], i: usize) {
        let j = (i + 1) % walk.len();
        [walk[i], walk[j]] = self.over(walk[i], walk[j], i.is_multiple_of(2));
    }

    /// The spoke across the quad on the right of spoke `i + 1`, where spoke `i` turns by 2.
    fn far_side(&self, walk: &[usize], i: usize) -> usize {
        let middle = i.is_multiple_of(2);
        // The spoke between the two quads on the right.
        let rung = self.turned(walk[i], true, middle);
        self.over(rung, walk[(i + 1) % walk.len()], middle)[0]
    }

    /// The next spoke about a point.
    fn turned(&self, spoke: usize, counterclockwise: bool, middle: bool) -> usize {
        let n = self.sides();
        match (middle, counterclockwise) {
            (true, true) => (spoke + 1) % n,
            (true, false) => (spoke + n - 1) % n,
            (false, true) => self.across[(spoke + n - 1) % n],
            (false, false) => (self.across[spoke] + 1) % n,
        }
    }

    /// Whether some line over the closed walk `walk` crosses one over `other`, both canonical
    /// and neither empty: whether their ends lie across each other round the plane that covers
    /// the surface.
    ///
    /// Two lines that cross meet at a point, and there it is asked on which side of the first
    /// the second goes out for good, and on which it came in. See [`Quads::leaves`].
    pub(crate) fn crosses(&self, walk: &[usize], other: &[usize]) -> bool {
        // Both start at the corner point, so the same parity is the same point.
        (0..walk.len()).any(|i| {
            (i % 2..other.len()).step_by(2).any(|j| {
                let out = self.leaves((walk, i), (other, j), true);
                out.is_some() && out != self.leaves((walk, i), (other, j), false)
            })
        })
    }

    /// On which side of the line over `walk` the line over `other` leaves it for good, `true` on
    /// the right, from the point before their spokes `i` and `j`, which they share: run forward
    /// where `ahead` says so, and else backward. `None` where it never does.
    ///
    /// Two canonical walks bound a disc between two points they share only where they run
    /// opposite ways, on the left of both, and it is a single row of quads. For the corners of the
    /// disc count 4 in all, a point inside it less than nothing, either end at most 1, and a side
    /// at most 1, and that on its left: a turn of 1 on the right it does not have, and between two
    /// of -1 is one of -3 or less. So on the right, or on the left but not beside the spoke the row
    /// would run along, `other` is gone; else the row is followed until they meet or part.
    fn leaves(
        &self,
        (walk, i): (&[usize], usize),
        (other, j): (&[usize], usize),
        ahead: bool,
    ) -> Option<bool> {
        let (w, o) = (walk.len() as i64, other.len() as i64);
        let ray = |k: i64| {
            let at = if ahead {
                j as i64 + k
            } else {
                j as i64 - 1 - k
            };
            other[at.rem_euclid(o) as usize]
        };
        // The way the row runs along `walk`, and its next spoke from the point before spoke `p`.
        let way: i64 = if ahead { -1 } else { 1 };
        let next = |p: i64| walk[(p + way.min(0)).rem_euclid(w) as usize];
        let middle = |p: i64| p.rem_euclid(2) == 1;
        // The row is on the left of `walk`, so on the right of who runs back along it.
        let right = way < 0;
        let (mut p, mut k) = (i as i64, 0);
        'shared: while k <= 2 * (w + o) {
            let (d, m) = (ray(k), middle(p));
            let forward = walk[p.rem_euclid(w) as usize];
            let back = walk[(p - 1).rem_euclid(w) as usize];
            if d == forward || d == back {
                p += if d == forward { 1 } else { -1 };
                k += 1;
                continue;
            }
            if self.turn(back, d, m) < self.turn(back, forward, m) {
                return Some(true);
            }
            let along = next(p);
            if d != self.turned(along, !right, m) {
                return Some(false);
            }
            // The row's first quad, and its far point.
            let [theirs, ours] = self.over(d, along, m);
            p += way;
            k += 1;
            let mut rung = match (next(p) == ours, ray(k) == theirs) {
                (true, true) => {
                    p += way;
                    k += 1;
                    continue 'shared;
                }
                (true, false) => {
                    p += way;
                    theirs
                }
                (false, true) => {
                    k += 1;
                    ours
                }
                (false, false) => return Some(false),
            };
            // `rung` joins the point of `walk` to that of `other`; the row goes on beyond it.
            while k <= 2 * (w + o) {
                if next(p) == rung {
                    p += way;
                    continue 'shared;
                }
                if ray(k) == rung {
                    k += 1;
                    continue 'shared;
                }
                let side = self.turned(rung, right, middle(p));
                let [theirs, far] = self.over(rung, side, middle(p));
                rung = match (next(p) == side, ray(k) == theirs) {
                    (true, true) => {
                        p += way;
                        k += 1;
                        far
                    }
                    (true, false) if next(p + way) == far => {
                        p += 2 * way;
                        theirs
                    }
                    (false, true) if ray(k + 1) == far => {
                        k += 2;
                        side
                    }
                    _ => return Some(false),
                };
            }
        }
        None
    }

    /// Whether a closed walk goes round a shorter one more than once.
    pub(crate) fn repeats(walk: &[usize]) -> bool {
        (2..walk.len())
            .step_by(2)
            .filter(|&by| walk.len().is_multiple_of(by))
            .any(|by| (by..walk.len()).all(|k| walk[k] == walk[k - by]))
    }

    /// Take out the spurs, and the stretches a row of quads shortens by two.
    fn shorten(&self, walk: &mut Vec<usize>) {
        let n = self.sides();
        'again: while !walk.is_empty() {
            let len = walk.len();
            let turns: Vec<usize> = (0..len).map(|i| self.turn_after(walk, i)).collect();
            if let Some(i) = turns.iter().position(|&t| t == 0) {
                if i + 1 < len {
                    walk.drain(i..i + 2);
                } else {
                    // The walk starts at the middle without its first and last.
                    walk.pop();
                    walk.remove(0);
                    if !walk.is_empty() {
                        walk.rotate_left(1);
                    }
                }
                continue;
            }
            for [end, between] in [[1, 2], [n - 1, n - 2]] {
                for start in (0..len).filter(|&i| turns[i] == end) {
                    let row = (1..=len).take_while(|k| turns[(start + k) % len] == between);
                    let row = row.count();
                    if turns[(start + row + 1) % len] == end {
                        // Once all the way round, both of its ends are the one push.
                        let pushes = (row + 1).min(len - 1);
                        for k in 0..pushes {
                            self.push(walk, (start + k) % len);
                        }
                        continue 'again;
                    }
                }
            }
            return;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `a b a' b' c d c' d' ...`, and one with every side glued to the opposite one.
    fn relators() -> Vec<Vec<Letter>> {
        vec![
            vec![0, 2, 1, 3, 4, 6, 5, 7],
            vec![0, 3, 4, 7, 1, 2, 5, 6],
            vec![0, 2, 1, 3, 4, 6, 5, 7, 8, 10, 9, 11],
        ]
    }

    /// Pushing back is pushing, a turn is what its quads say, and every spoke is once round
    /// the corner point.
    #[test]
    fn a_push_is_undone_by_a_push_and_moves_the_turns_beside_it() {
        for relator in relators() {
            let quads = Quads::new(&relator);
            let n = relator.len();
            let mut around = quads.around.clone();
            around.sort_unstable();
            assert_eq!(around, (0..n).collect::<Vec<_>>());
            for middle in [false, true] {
                for from in 0..n {
                    for to in 0..n {
                        let turn = quads.turn(from, to, middle);
                        if turn != 1 && turn != n - 1 {
                            continue;
                        }
                        let [a, b] = quads.over(from, to, middle);
                        assert_eq!(quads.turn(a, b, middle), n - turn);
                        assert_eq!(quads.over(a, b, middle), [from, to]);
                        for beside in 0..n {
                            let (was, is) = (
                                quads.turn(beside, from, !middle),
                                quads.turn(beside, a, !middle),
                            );
                            assert_eq!((was + n - turn) % n, is, "{from} {to} {beside}");
                        }
                    }
                }
            }
        }
    }

    /// A row of quads all the way round, but for one turn, is shorter by two as well.
    #[test]
    fn a_row_round_the_whole_walk_is_taken() {
        // In the group of `3 7 4 0 2 1 6 5`, once with the identity in front.
        let quads = Quads::new(&[3, 7, 4, 0, 2, 1, 6, 5]);
        let long = [2, 1, 6, 5, 4, 7, 0, 3, 7, 0, 2, 1, 6, 5, 4, 7, 0, 3];
        assert_eq!(quads.canonical(&[7, 0]).len(), 2);
        assert!(turned_alike(
            &quads.canonical(&[7, 0]),
            &quads.canonical(&long)
        ));
    }

    /// Conjugates and words changed by the relator have the same walk, up to its start.
    #[test]
    fn a_class_has_one_canonical_walk() {
        let mut state = 0x0530_u64;
        let mut random = |n: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 20) as usize % n
        };
        let mut lengths = 0;
        for relator in relators() {
            let quads = Quads::new(&relator);
            let n = relator.len();
            for _ in 0..3000 {
                let length = random(14);
                let word: Vec<Letter> = (0..length).map(|_| random(n) as Letter).collect();
                let walk = quads.canonical(&word);
                assert_eq!(walk.len() % 2, 0);
                let mut other = word.clone();
                other.rotate_left(if length == 0 { 0 } else { random(length) });
                for _ in 0..random(4) {
                    let (turn, at) = (random(n), random(other.len() + 1));
                    let mut cell: Vec<Letter> = (0..n).map(|k| relator[(k + turn) % n]).collect();
                    if random(2) == 0 {
                        cell = cell.iter().rev().map(|&l| inverse(l)).collect();
                    }
                    other.splice(at..at, cell);
                }
                let by = random(n) as Letter;
                other.insert(0, by);
                other.push(inverse(by));
                let same = quads.canonical(&other);
                assert!(
                    turned_alike(&walk, &same),
                    "{word:?} {other:?}: {walk:?} {same:?}"
                );
                lengths += walk.len();
            }
        }
        assert!(lengths > 50_000, "{lengths}");
    }
}
