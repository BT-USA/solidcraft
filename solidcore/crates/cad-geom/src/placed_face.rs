//! Planar faces placed in space ([`PlacedFace`]): where one lies against another, and the plane
//! that cuts one along a straight edge.

use cad_values::{Loop2, Plane, Region2, Vec2, Vec3};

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

/// `b`'s region in `a`'s coordinates, where the two faces are back to back on one plane within
/// `tol` and the boxes round them meet: the planes are within `tol` of each other over all of
/// that meeting, wherever the frames' origins lie. `None` for faces that cannot lie on each other.
#[must_use]
#[allow(
    clippy::float_arithmetic,
    reason = "a rigid map between two planes' coordinates"
)]
pub fn back_to_back(a: &PlacedFace<'_>, b: &PlacedFace<'_>, tol: f64) -> Option<Region2> {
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
    let both = bounds(a.region).inflated(tol).intersection(&bounds(&moved));
    if both.is_empty() {
        return None;
    }
    // How far `b`'s plane is from the point (x, y) of `a`'s, along `a`'s normal. It is linear in
    // (x, y), so its greatest over a box is at a corner.
    let facing = a.out.dot(b.out);
    let gap = |x: f64, y: f64| (b.origin - a.origin - a.u * x - a.v * y).dot(b.out) / facing;
    let (lo, hi) = (both.min, both.max);
    if [(lo.x, lo.y), (hi.x, lo.y), (lo.x, hi.y), (hi.x, hi.y)]
        .iter()
        .any(|&(x, y)| gap(x, y).abs() > tol)
    {
        return None;
    }
    Some(moved)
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

/// The box round a region's outer loop.
fn bounds(r: &Region2) -> Aabb2 {
    r.outer
        .segs
        .iter()
        .fold(Aabb2::EMPTY, |all, s| all.union(&s.bounds()))
}
