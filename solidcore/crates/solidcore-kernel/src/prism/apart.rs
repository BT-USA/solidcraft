//! Whether two planar regions bounded by straight edges share area, decided exactly: no band, no
//! tolerance, only the signs of exact determinants of the coordinates as given.
//!
//! Two regions (outer loops counter-clockwise, holes clockwise, so the inside is on the left of
//! every edge) share area exactly where one boundary has, near it, the inside of the other. Cut
//! each edge of one region at the corners of the other that lie on it. Where no edge of either
//! boundary properly crosses an edge of the other, each piece between two cuts lies wholly
//! inside the other region, wholly outside it, or wholly along its boundary, and
//!
//! * the regions share area if some piece lies inside the other region, or runs along the other
//!   boundary the same way (both insides on one side of it), or an edge properly crosses one of
//!   the other's;
//! * otherwise they share none: a common area would be bounded by pieces of the two boundaries,
//!   each lying in the other region's closure and so inside it or along its boundary, and along
//!   it the same way, as the common area is on the inside of both.
//!
//! A piece is placed by its midpoint, a point with denominators of two: its doubled coordinates
//! are exact sums of two coordinates, held as floating-point expansions ([`crate::geom::expansion`]).
//! Whether it lies inside is the crossing number of a ray to the right of it, each crossing
//! decided by the exact sign of a determinant.
//!
//! The regions must be valid (loops that do not cross themselves or one another, which
//! [`super::profile::check_regions`] checks) and wound as above. A loop that is not made of straight
//! lines closed exactly, or whose coordinates are out of the range the exact products cover, is
//! not read here: the answer is `None`.

use super::profile::{Region2, Seg2, MAX_SEGMENTS};
use crate::geom::expansion::{add, orient2d_sign, scale, sign, sub, two_sum};
use crate::math::Point2;
use std::cmp::Ordering;

/// The largest coordinate read here. Differences and doubles of coordinates this size, and
/// products of them, stay inside the range of the exact products.
const MAX_COORDINATE: f64 = 1e100;

/// A directed edge: its start and end.
type Edge = (Point2, Point2);

/// Whether two regions of straight edges, wound as above, share no area: `Some(true)` when they
/// share none (apart or only touching), `Some(false)` when they share some, and `None` when a
/// loop is not read here, a determinant is out of range, or the two regions have more than
/// [`MAX_SEGMENTS`] edges between them.
///
/// The work is every edge of one region against every edge of the other, and every piece the
/// corners cut an edge into against every edge of the other, each a box comparison and, where
/// the boxes meet, a few exact determinants. The edges are counted against [`MAX_SEGMENTS`], the
/// number a profile's segments are already held to (and the planar boolean has checked the
/// operands against it before it asks), so the work is bounded by the input and no limit of
/// its own is picked here; a pair past it is not decided and the refusal stands.
#[must_use]
pub(super) fn straight_regions_apart(a: &Region2, b: &Region2) -> Option<bool> {
    let (p, q) = (straight_edges(a)?, straight_edges(b)?);
    if p.len().saturating_add(q.len()) > MAX_SEGMENTS {
        return None;
    }
    Some(!(shares_from(&p, &q)? || shares_from(&q, &p)?))
}

/// The directed edges of a region's loops, or `None` where a segment is not a line, a loop does
/// not close exactly, or a coordinate is not finite or is larger than [`MAX_COORDINATE`]. An
/// edge of no length is left out.
fn straight_edges(r: &Region2) -> Option<Vec<Edge>> {
    let mut edges = Vec::new();
    for lp in std::iter::once(&r.outer).chain(&r.holes) {
        if lp.segs.len() < 3 {
            return None;
        }
        for (seg, following) in lp.segs.iter().zip(lp.segs.iter().cycle().skip(1)) {
            let Seg2::Line { a, b } = seg else {
                return None;
            };
            let next = following.start();
            let read = |c: f64| c.is_finite() && c.abs() <= MAX_COORDINATE;
            if !(read(a.x) && read(a.y) && read(b.x) && read(b.y)) || *b != next {
                return None;
            }
            if a != b {
                edges.push((*a, *b));
            }
        }
    }
    Some(edges)
}

/// The box `(lo, hi)` of two points.
fn span(p: Point2, q: Point2) -> (Point2, Point2) {
    (
        Point2::new(p.x.min(q.x), p.y.min(q.y)),
        Point2::new(p.x.max(q.x), p.y.max(q.y)),
    )
}

/// Whether two boxes meet, touching counted.
fn meet(a: (Point2, Point2), b: (Point2, Point2)) -> bool {
    a.0.x <= b.1.x && b.0.x <= a.1.x && a.0.y <= b.1.y && b.0.y <= a.1.y
}

/// The sign of the orientation of three points: `1` where `c` is left of `a` to `b`.
fn orient(a: Point2, b: Point2, c: Point2) -> Option<i32> {
    Some(match orient2d_sign([a.x, a.y], [b.x, b.y], [c.x, c.y])? {
        Ordering::Less => -1,
        Ordering::Equal => 0,
        Ordering::Greater => 1,
    })
}

/// `e f` as an expansion.
fn mul(e: &[f64], f: &[f64]) -> Option<Vec<f64>> {
    let mut acc = Vec::new();
    for &c in f {
        acc = add(&acc, &scale(e, c)?);
    }
    Some(acc)
}

/// `a - b` for two doubles, as an expansion.
fn diff(a: f64, b: f64) -> Vec<f64> {
    let (sum, err) = two_sum(a, -b);
    vec![err, sum]
}

/// A point halfway between two: its coordinates doubled, each the exact sum of two doubles.
struct Mid {
    x: Vec<f64>,
    y: Vec<f64>,
}

impl Mid {
    fn of(s: Point2, t: Point2) -> Self {
        let (sx, ex) = two_sum(s.x, t.x);
        let (sy, ey) = two_sum(s.y, t.y);
        Self {
            x: vec![ex, sx],
            y: vec![ey, sy],
        }
    }

    /// The sign of the orientation of `u`, `v` and this point.
    fn orient(&self, u: Point2, v: Point2) -> Option<i32> {
        // twice the determinant: (v - u) x (2 mid - 2 u)
        let (dx, dy) = (diff(v.x, u.x), diff(v.y, u.y));
        let wx = sub(&self.x, &[2.0 * u.x]);
        let wy = sub(&self.y, &[2.0 * u.y]);
        let det = sub(&mul(&dx, &wy)?, &mul(&dy, &wx)?);
        Some(sign(&det))
    }

    /// Whether this point lies in the box `(lo, hi)`, its edges counted.
    fn within(&self, (lo, hi): (Point2, Point2)) -> bool {
        sign(&sub(&self.x, &[2.0 * lo.x])) >= 0
            && sign(&sub(&[2.0 * hi.x], &self.x)) >= 0
            && sign(&sub(&self.y, &[2.0 * lo.y])) >= 0
            && sign(&sub(&[2.0 * hi.y], &self.y)) >= 0
    }

    /// Whether this point lies above the height `y` (strictly).
    fn above(&self, y: f64) -> bool {
        sign(&sub(&self.y, &[2.0 * y])) > 0
    }
}

/// Where a piece of one boundary lies against the other region.
enum Place {
    Inside,
    Outside,
    /// Along the other boundary: the same way (both insides on one side) or the opposite way.
    Along {
        same_way: bool,
    },
}

/// Whether the boundary `from` shows area shared with the region whose edges are `into`: an
/// edge properly crossing one of theirs, or a piece of it inside that region or running the
/// same way along its boundary. `None` where a determinant is out of range or the region's
/// edges are not as a valid region has them.
fn shares_from(from: &[Edge], into: &[Edge]) -> Option<bool> {
    for &(p, q) in from {
        let line = span(p, q);
        let mut cuts = vec![p, q];
        for &(u, v) in into {
            if !meet(line, span(u, v)) {
                continue;
            }
            let (o1, o2) = (orient(p, q, u)?, orient(p, q, v)?);
            let (o3, o4) = (orient(u, v, p)?, orient(u, v, q)?);
            if o1 * o2 < 0 && o3 * o4 < 0 {
                return Some(true);
            }
            // a corner of the other region on this edge cuts it there
            for (w, o) in [(u, o1), (v, o2)] {
                if o == 0
                    && line.0.x <= w.x
                    && w.x <= line.1.x
                    && line.0.y <= w.y
                    && w.y <= line.1.y
                {
                    cuts.push(w);
                }
            }
        }
        // along the edge, from its start. The corners lie exactly on its line, so the coordinate
        // that changes most along it orders them; compared as stored, since a difference from the
        // start rounds corners far from it onto one number
        let up = if (q.x - p.x).abs() >= (q.y - p.y).abs() {
            (q.x >= p.x, true)
        } else {
            (q.y >= p.y, false)
        };
        cuts.sort_by(|m, n| {
            let (a, b) = if up.1 { (m.x, n.x) } else { (m.y, n.y) };
            if up.0 {
                a.total_cmp(&b)
            } else {
                b.total_cmp(&a)
            }
        });
        cuts.dedup();
        for (&s, &t) in cuts.iter().zip(cuts.iter().skip(1)) {
            match place(s, t, (p, q), into)? {
                Place::Inside | Place::Along { same_way: true } => return Some(true),
                Place::Outside | Place::Along { same_way: false } => {}
            }
        }
    }
    Some(false)
}

/// Where the piece from `s` to `t`, on the edge `(p, q)`, lies against the region with edges
/// `into`, given that no corner of the region lies between `s` and `t` and no edge of it properly
/// crosses them: wholly in one of the three places, found at its midpoint.
fn place(s: Point2, t: Point2, (p, q): Edge, into: &[Edge]) -> Option<Place> {
    let mid = Mid::of(s, t);
    let piece = span(s, t);
    let mut inside = false;
    for &(u, v) in into {
        let edge = span(u, v);
        if meet(piece, edge) && mid.orient(u, v)? == 0 && mid.within(edge) {
            // the midpoint on the edge `u`-`v`: the piece runs along it, or crosses it at a point
            // inside the piece, which a valid region cannot do without a proper crossing
            if orient(p, q, u)? != 0 || orient(p, q, v)? != 0 {
                return None;
            }
            let (d, e) = (
                (diff(q.x, p.x), diff(q.y, p.y)),
                (diff(v.x, u.x), diff(v.y, u.y)),
            );
            let dot = add(&mul(&d.0, &e.0)?, &mul(&d.1, &e.1)?);
            return Some(Place::Along {
                same_way: sign(&dot) > 0,
            });
        }
        // a ray from the midpoint to the right crosses the edge when exactly one end of it is
        // strictly below the midpoint's height (an end at that height counts as above it, so a
        // ray through a corner crosses the two edges there once where they leave it on opposite
        // sides of the ray, and twice or not at all where on one) and the midpoint is left of an edge going up, or right of one
        // going down. The tests before it only leave out an edge that cannot satisfy it: the
        // midpoint's height lies in the piece's, and its x is at least the piece's least.
        let (low, high) = (u.y.min(v.y), u.y.max(v.y));
        if low >= piece.1.y || high < piece.0.y || u.x.max(v.x) < piece.0.x {
            continue;
        }
        let (above_u, above_v) = (mid.above(u.y), mid.above(v.y));
        if above_u != above_v {
            let o = mid.orient(u, v)?;
            if (above_u && o > 0) || (above_v && o < 0) {
                inside = !inside;
            }
        }
    }
    Some(if inside {
        Place::Inside
    } else {
        Place::Outside
    })
}
