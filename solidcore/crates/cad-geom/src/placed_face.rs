//! Planar faces placed in space ([`PlacedFace`]): where one lies against another, and the plane
//! that cuts one along a straight edge.

use cad_values::{Loop2, Plane, Region2, Seg2, Vec2, Vec3};

use crate::aabb2::Aabb2;
use crate::det::DetMath;
use crate::profile::{ArcMap, Loop2Geom, Seg2Geom};
use crate::vec_geom::Vec3Geom;

/// A planar face in space: the point `(x, y)` of `region` lies at `origin + x·u + y·v`, with `u`
/// and `v` unit and square to each other, and `out` is the face's unit normal out of its body.
#[derive(Clone, Copy, Debug)]
pub struct PlacedFace<'a> {
    /// Where the region's (0, 0) lies.
    pub origin: Vec3,
    /// The direction of the region's x.
    pub u: Vec3,
    /// The direction of the region's y.
    pub v: Vec3,
    /// The face's outward normal.
    pub out: Vec3,
    /// The face, in that frame.
    pub region: &'a Region2,
}

/// The two faces of a flat wall `thickness` thick whose face `region` is placed by `o`, the
/// points of its (0, 0), (1, 0) and (0, 1), and `z`, the point one unit into the wall from `o`.
#[must_use]
#[allow(
    clippy::float_arithmetic,
    reason = "the axes of a frame from four of its points"
)]
pub fn wall_faces(
    region: &Region2,
    [o, x, y, z]: [Vec3; 4],
    thickness: f64,
) -> [PlacedFace<'_>; 2] {
    let (u, v, n) = (x - o, y - o, z - o);
    let face = |origin, out| PlacedFace {
        origin,
        u,
        v,
        out,
        region,
    };
    [face(o, -n), face(o + n * thickness, n)]
}

/// How far from opposite two unit normals may be and still count as facing each other.
const FACING_TOL: f64 = 1e-6;

/// `b`'s region in `a`'s coordinates, where the two faces are back to back and the boxes round
/// them meet, and both regions without the holes the other's box does not reach: those take
/// nothing from the shared area. `None` for faces that cannot lie on each other. Whether their planes meet over the
/// area they share is [`planes_within`]'s.
#[must_use]
#[allow(
    clippy::float_arithmetic,
    reason = "a rigid map between two planes' coordinates"
)]
pub fn back_to_back(
    a: &PlacedFace<'_>,
    b: &PlacedFace<'_>,
    tol: f64,
) -> Option<(Region2, Region2)> {
    if (a.out + b.out).length() > FACING_TOL {
        return None;
    }
    // `b`'s region in `a`'s coordinates.
    let at = |p: Vec2| {
        let from = b.origin + b.u * p.x + b.v * p.y - a.origin;
        Vec2::new(from.dot(a.u), from.dot(a.v))
    };
    let x = Vec2::new(b.u.dot(a.u), b.u.dot(a.v));
    let y = Vec2::new(b.v.dot(a.u), b.v.dot(a.v));
    let mirrored = x.x * y.y - x.y * y.x < 0.0;
    let arc = ArcMap {
        angle: x.y.det_atan2(x.x),
        mirrored,
        scale: 1.0,
    };
    // A mirrored loop turns the other way round: turn it back.
    let placed = |l: &Loop2| {
        let mapped = Loop2 {
            segs: l.segs.iter().map(|g| g.mapped(at, arc)).collect(),
        };
        if mirrored { mapped.reversed() } else { mapped }
    };
    let moved = Region2 {
        outer: placed(&b.region.outer),
        holes: b.region.holes.iter().map(placed).collect(),
    };
    let near = bounds(&a.region.outer)
        .inflated(tol)
        .intersection(&bounds(&moved.outer));
    if near.is_empty() {
        return None;
    }
    let trimmed = |r: &Region2| Region2 {
        outer: r.outer.clone(),
        holes: r
            .holes
            .iter()
            .filter(|h| !bounds(h).inflated(tol).intersection(&near).is_empty())
            .cloned()
            .collect(),
    };
    Some((trimmed(a.region), trimmed(&moved)))
}

/// Whether `b`'s plane is within `tol` of `a`'s everywhere over `region`, given in `a`'s
/// coordinates: the area the two faces share, wherever their frames' origins lie.
#[must_use]
#[allow(
    clippy::float_arithmetic,
    reason = "the height of one plane over another, linear in the second's coordinates"
)]
pub fn planes_within(a: &PlacedFace<'_>, b: &PlacedFace<'_>, region: &Region2, tol: f64) -> bool {
    // How far `b`'s plane is from the point (x, y) of `a`'s, along `a`'s normal.
    let facing = a.out.dot(b.out);
    let gap = |x: f64, y: f64| (b.origin - a.origin - a.u * x - a.v * y).dot(b.out) / facing;
    let at_origin = gap(0.0, 0.0);
    let slope = Vec2::new(gap(1.0, 0.0) - at_origin, gap(0.0, 1.0) - at_origin);
    // It is linear, so its extremes over the region are the farthest the region reaches down
    // and up the slope: the region's box once that runs along x.
    let steep = slope.x.det_hypot(slope.y);
    let up = if steep > 0.0 {
        Vec2::new(slope.x / steep, slope.y / steep)
    } else {
        Vec2::new(1.0, 0.0)
    };
    let turn = ArcMap {
        angle: -up.y.det_atan2(up.x),
        mirrored: false,
        scale: 1.0,
    };
    let turned = |p: Vec2| Vec2::new(p.x * up.x + p.y * up.y, p.y * up.x - p.x * up.y);
    if steep <= 0.0 {
        return at_origin.abs() <= tol;
    }
    // Neither way does the region reach past where the gap leaves the tolerance.
    region.outer.segs.iter().all(|s| {
        let s = s.mapped(turned, turn);
        !reaches_past(&s, 1.0, (tol - at_origin) / steep)
            && !reaches_past(&s, -1.0, (tol + at_origin) / steep)
    })
}

/// Whether any point of `s` has `sign * x` above `limit`, by more than a slack that lets halving
/// stop. A curve is halved until its pieces' boxes clear that or an end passes it, so it is judged
/// where it runs, not at its control points. Work that runs out counts as past.
#[allow(
    clippy::float_arithmetic,
    reason = "a distance along x against a limit, with a slack for where halving stops"
)]
fn reaches_past(s: &Seg2, sign: f64, limit: f64) -> bool {
    const SLACK: f64 = 1e-9;
    // One line for clearing a box and for passing a point, so that a curve answers alike whole
    // or cut.
    let limit = limit + SLACK;
    let mut pieces = vec![*s];
    for _ in 0..4096 {
        let Some(piece) = pieces.pop() else {
            return false;
        };
        let around = hull(&piece);
        let farthest = if sign > 0.0 {
            around.max.x
        } else {
            -around.min.x
        };
        if farthest <= limit {
            continue;
        }
        let exact = matches!(piece, Seg2::Line { .. } | Seg2::Arc { .. });
        if exact
            || [0.0, 1.0]
                .iter()
                .any(|&t| sign * piece.point_at(t).x > limit)
        {
            return true;
        }
        let (first, second) = piece.split_at(0.5);
        pieces.extend([first, second]);
    }
    true
}

/// The plane to cut a planar face of unit `normal` along a straight `edge` (its start, middle and
/// end): through the edge, square to the face. `None` for a curved edge (its middle more than
/// `near` off its ends' line), one of no length and one along the normal.
#[must_use]
#[allow(
    clippy::float_arithmetic,
    reason = "a plane's axes from an edge and a normal"
)]
pub fn seam_plane(edge: [Vec3; 3], normal: Vec3, near: f64) -> Option<Plane> {
    let [a, m, b] = edge;
    if m.dist_to_segment(a, b) > near {
        return None;
    }
    let x = (b - a).normalized()?;
    let across = normal.cross(x).normalized()?;
    Some(Plane {
        origin: a,
        x,
        y: across.cross(x),
    })
}

/// A box that holds the whole of `s`: a curve lies within its control points, where the box
/// round its drawing chords can fall short of it.
fn hull(s: &Seg2) -> Aabb2 {
    match *s {
        Seg2::Line { .. } | Seg2::Arc { .. } => s.bounds(),
        Seg2::Cubic { p0, p1, p2, p3 } => [p0, p1, p2, p3].into_iter().collect(),
        Seg2::Conic { a, apex, b, .. } => [a, apex, b].into_iter().collect(),
        Seg2::Bezier { n, p } => p.into_iter().take(usize::from(n) + 1).collect(),
    }
}

/// The box round a loop.
fn bounds(l: &Loop2) -> Aabb2 {
    l.segs
        .iter()
        .fold(Aabb2::EMPTY, |all, s| all.union(&hull(s)))
}
