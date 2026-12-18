//! How far a spline edge reaches in a parameter of an analytic surface, by the bounds of its
//! Bézier pieces and not by points on it (not upstream). A face's box built from samples steps
//! over a swing crowded into a knot span short against the edge.
//!
//! In the surface's frame a piece's height is bounded by its control points, its angle round the
//! axis by theirs (they lie in one half plane, so the angles of their hull are between theirs),
//! and its distance from the axis by the Bernstein coefficients of the squared distance over the
//! squared weight, which are exact on an arc about the axis. A piece whose bound reaches past
//! what is already in the box is halved until it does not, so the answer is the edge's own
//! extreme to rounding. Where the work runs out, what is left is taken at its bound, which holds
//! the edge.

use super::spline::EvalCurve;
use super::surface::{Axes, SurfaceEval};
use crate::math::det;
use std::f64::consts::{PI, TAU};

/// The most bounded pieces one edge has halved.
pub(super) const MAX_PIECES: usize = 1 << 12;

/// The most halvings of one piece.
const MAX_DEPTH: u32 = 48;

/// Homogeneous Bézier controls in the surface's frame.
type Controls = Vec<[f64; 4]>;

struct Piece {
    ctrl: Controls,
    /// The bound of each coordinate's rounding, mm.
    err: f64,
    /// The parameter near this piece's start, which settles an angle's turn.
    near: f64,
    depth: u32,
}

/// A parameter over one piece: its bounds, its values at the ends and their rounding.
struct Range {
    lo: f64,
    hi: f64,
    first: f64,
    last: f64,
    slack: f64,
}

/// The frame of a form this can bound.
fn frame(form: &SurfaceEval) -> Option<&Axes> {
    match form {
        SurfaceEval::Cylinder { axes, .. }
        | SurfaceEval::Cone { axes, .. }
        | SurfaceEval::Sphere { axes, .. }
        | SurfaceEval::Torus { axes, .. } => Some(axes),
        SurfaceEval::Eval(..) => None,
    }
}

/// Whether [`reach`] answers for this surface and curve: an analytic form, and weights whose
/// signs make the hull hold the curve.
pub(super) fn bounds(form: &SurfaceEval, curve: &EvalCurve) -> bool {
    frame(form).is_some() && curve.ctrl().iter().all(|c| c[3] > 0.0)
}

/// The farthest `sign` times parameter `d` goes over `curve` on `[a, b]`, as the parameter, when
/// that is past `top` (also `sign` times it) by more than `slack`; `near` is the parameter at
/// `a`.
#[allow(clippy::too_many_arguments)]
pub(super) fn reach(
    form: &SurfaceEval,
    curve: &EvalCurve,
    [a, b]: [f64; 2],
    near: f64,
    d: usize,
    sign: f64,
    top: f64,
    slack: f64,
    left: &mut usize,
) -> Option<f64> {
    let axes = frame(form)?;
    let knots = curve.knots();
    let mut best = top;
    let mut start = a;
    let mut near = near;
    let mut next = knots.partition_point(|k| *k <= a);
    while start < b {
        let end = knots.get(next).map_or(b, |k| k.min(b));
        next += 1;
        if end <= start {
            continue;
        }
        if let Some((ctrl, err)) = curve.bezier(start, end).map(|c| local(axes, &c)) {
            let piece = Piece {
                ctrl,
                err,
                near,
                depth: 0,
            };
            near = halve(form, piece, d, sign, slack, &mut best, left);
        }
        start = end;
    }
    (best > top + slack).then_some(sign * best)
}

/// Raises `best` to the farthest the piece goes, and returns the parameter at its end. The
/// halves are taken in order, each angle's turn settled by where the one before it ended.
fn halve(
    form: &SurfaceEval,
    whole: Piece,
    d: usize,
    sign: f64,
    slack: f64,
    best: &mut f64,
    left: &mut usize,
) -> f64 {
    let mut near = whole.near;
    // Halvings of pieces that have no bound, apart from the budget: without them there is
    // nothing to take. An arc needs a few; only a piece on the axis, where the angle is no
    // function of the point, uses them up.
    let mut unbounded = 4 * MAX_DEPTH;
    let mut stack = vec![whole];
    while let Some(mut piece) = stack.pop() {
        piece.near = near;
        if let Some(r) = range(form, d, &piece) {
            *best = best.max(sign * r.first).max(sign * r.last);
            let upper = (sign * r.lo).max(sign * r.hi);
            let pruned = upper <= *best + slack + r.slack;
            if pruned || *left == 0 || piece.depth >= MAX_DEPTH {
                if !pruned {
                    *best = best.max(upper);
                }
                near = r.last;
                continue;
            }
            *left -= 1;
            near = r.first;
        } else if unbounded == 0 || piece.depth >= MAX_DEPTH {
            continue;
        } else {
            unbounded -= 1;
        }
        let (first, second) = split(&piece.ctrl);
        let half = |ctrl| Piece {
            ctrl,
            err: piece.err,
            near,
            depth: piece.depth + 1,
        };
        stack.push(half(second));
        stack.push(half(first));
    }
    near
}

/// The parameter near the curve's point at `to`, given the one near its point at `from`
/// (either way along the curve): `near` itself where the knot spans between turn less than half
/// way round a periodic direction, so the nearest turn is the right one, else followed through
/// the spans' controls, halved until each has a bound. Halving the controls and not the
/// parameter: a span may hold a whole arc and no float inside it.
pub(super) fn carry(
    form: &SurfaceEval,
    curve: &EvalCurve,
    [from, to]: [f64; 2],
    mut near: [f64; 2],
) -> [f64; 2] {
    let Some(axes) = frame(form) else {
        return near;
    };
    // A sphere's latitude cannot turn that far.
    let round: &[usize] = match form {
        SurfaceEval::Torus { .. } => &[0, 1],
        _ => &[0],
    };
    let mut spans = spans_between(axes, curve, [from.min(to), from.max(to)]);
    if to < from {
        spans.reverse();
        for (ctrl, ..) in &mut spans {
            ctrl.reverse();
        }
    }
    for &d in round {
        let turned = spans.iter().try_fold(0.0, |sum, (ctrl, err, _)| {
            let r = range(form, d, &piece(ctrl, *err, 0.0, 0))?;
            Some(sum + (r.hi - r.lo))
        });
        if turned.is_some_and(|t| t < PI) {
            continue;
        }
        let Some(at) = near.get_mut(d) else {
            continue;
        };
        for (ctrl, err, _) in &spans {
            walk(form, d, piece(ctrl, *err, *at, 0), at, |_| {});
        }
    }
    near
}

/// How far the curve turns in the angle round the axis over `[a, b]`, by the bounds of its
/// pieces' controls (never less than it does); the step at a pole or an apex is not a turn.
pub(super) fn turned(form: &SurfaceEval, curve: &EvalCurve, ends: [f64; 2]) -> Option<f64> {
    let spans = spans_between(frame(form)?, curve, ends);
    let (mut sum, mut near) = (0.0, 0.0);
    for (ctrl, err, _) in &spans {
        walk(form, 0, piece(ctrl, *err, near, 0), &mut near, |r| {
            sum += r.hi - r.lo;
        });
    }
    Some(sum)
}

/// The parameter ranges within `[a, b]` over which the curve is on a pole or an apex, one to each
/// visit, at a knot or inside a span. The turn across a pole is read from no point there:
/// the loop's closure, or the face's side, settles it, once every visit is seen.
pub(super) fn at_poles(
    form: &SurfaceEval,
    curve: &EvalCurve,
    ends: [f64; 2],
    reach: f64,
) -> Vec<[f64; 2]> {
    let mut found: Vec<[f64; 2]> = Vec::new();
    let Some(axes) = frame(form) else {
        return found;
    };
    // Where the surface meets its axis, as heights along it.
    let heights: &[f64] = &match form {
        SurfaceEval::Sphere { radius, .. } => vec![*radius, -*radius],
        SurfaceEval::Cone {
            radius_at_origin,
            slope,
            ..
        } if *slope != 0.0 => vec![-radius_at_origin / slope],
        SurfaceEval::Torus { major, minor, .. } if minor >= major => {
            let h = (minor * minor - major * major).sqrt();
            vec![h, -h]
        }
        _ => Vec::new(),
    };
    let mut left = MAX_PIECES;
    let spans = spans_between(axes, curve, ends);
    for &height in heights {
        // Where this pole's ranges start: the next one does not run on from the last one's.
        let first = found.len();
        for (ctrl, err, span) in &spans {
            let mut stack = vec![(ctrl.clone(), *span, 0)];
            while let Some((ctrl, [lo, hi], depth)) = stack.pop() {
                // The controls' box holds the piece: how near it comes, and how large it is.
                let (mut gap, mut size) = (0.0_f64, 0.0_f64);
                for (i, centre) in [0.0, 0.0, height].into_iter().enumerate() {
                    let (min, max) = ctrl
                        .iter()
                        .filter_map(|c| c.get(i).map(|x| x / c[3]))
                        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| {
                            (a.min(x), b.max(x))
                        });
                    let off = (min - centre).max(centre - max).max(0.0);
                    gap += off * off;
                    size += (max - min) * (max - min);
                }
                if gap.sqrt() > reach / 2.0 + *err || left == 0 {
                    continue;
                }
                let mid = 0.5 * (lo + hi);
                if size.sqrt() <= reach / 4.0 || depth >= MAX_DEPTH || mid <= lo || mid >= hi {
                    // Pieces come in order: one that runs on from the last is the same visit.
                    match found.get_mut(first..).and_then(|f| f.last_mut()) {
                        Some(last) if lo <= last[1] => last[1] = hi,
                        _ => found.push([lo, hi]),
                    }
                    continue;
                }
                left -= 1;
                let (first, second) = split(&ctrl);
                stack.push((second, [mid, hi], depth + 1));
                stack.push((first, [lo, mid], depth + 1));
            }
        }
    }
    found
}

/// The controls of each knot span of the curve over `[a, b]`, in the frame.
fn spans_between(
    axes: &Axes,
    curve: &EvalCurve,
    [a, b]: [f64; 2],
) -> Vec<(Controls, f64, [f64; 2])> {
    let knots = curve.knots();
    let inner = knots.partition_point(|k| *k <= a);
    let mut start = a;
    let mut spans = Vec::new();
    for end in knots
        .iter()
        .skip(inner)
        .copied()
        .take_while(|k| *k < b)
        .chain([b])
    {
        if end > start {
            if let Some(c) = curve.bezier(start, end) {
                let (ctrl, err) = local(axes, &c);
                spans.push((ctrl, err, [start, end]));
            }
            start = end;
        }
    }
    spans
}

fn piece(ctrl: &[[f64; 4]], err: f64, near: f64, depth: u32) -> Piece {
    Piece {
        ctrl: ctrl.to_vec(),
        err,
        near,
        depth,
    }
}

/// Follows parameter `d` through a span in order, halving what has no bound, and leaves `at` as
/// its value at the end.
fn walk(form: &SurfaceEval, d: usize, span: Piece, at: &mut f64, mut bounded: impl FnMut(&Range)) {
    let mut unbounded = 4 * MAX_DEPTH;
    let mut stack = vec![span];
    while let Some(mut p) = stack.pop() {
        p.near = *at;
        if let Some(r) = range(form, d, &p) {
            *at = r.last;
            bounded(&r);
        } else if unbounded > 0 && p.depth < MAX_DEPTH {
            unbounded -= 1;
            let (first, second) = split(&p.ctrl);
            stack.push(piece(&second, p.err, *at, p.depth + 1));
            stack.push(piece(&first, p.err, *at, p.depth + 1));
        }
    }
}

/// World Bézier controls, with their rounding bounds, in the frame; the coordinates' rounding.
fn local(axes: &Axes, pieces: &[([f64; 4], [f64; 4])]) -> (Controls, f64) {
    let o = axes.o;
    let far = o.x.abs().max(o.y.abs()).max(o.z.abs());
    let mut err = 0.0_f64;
    let ctrl = pieces
        .iter()
        .map(|([x, y, z, w], [ex, ey, ez, ew])| {
            let size = (x.abs().max(y.abs()).max(z.abs()) / w) + far;
            err = err.max((ex.max(*ey).max(*ez) + ew * size) / w + 8.0 * f64::EPSILON * size);
            let q = [x - w * o.x, y - w * o.y, z - w * o.z];
            let along = |v: crate::math::Vec3| q[0] * v.x + q[1] * v.y + q[2] * v.z;
            [along(axes.x), along(axes.y), along(axes.z), *w]
        })
        .collect();
    (ctrl, err)
}

/// The two halves of a Bézier piece.
fn split(ctrl: &[[f64; 4]]) -> (Controls, Controls) {
    let mut row = ctrl.to_vec();
    let (mut first, mut second) = (Vec::new(), Vec::new());
    while let (Some(a), Some(b)) = (row.first(), row.last()) {
        first.push(*a);
        second.push(*b);
        row = row
            .windows(2)
            .filter_map(|w| match w {
                [[a, b, c, e], [f, g, h, i]] => {
                    Some([0.5 * (a + f), 0.5 * (b + g), 0.5 * (c + h), 0.5 * (e + i)])
                }
                _ => None,
            })
            .collect();
    }
    second.reverse();
    (first, second)
}

/// The least and most of the squared distance from the axis over the piece.
fn radius_squared(ctrl: &[[f64; 4]]) -> (f64, f64) {
    let n = ctrl.len().saturating_sub(1);
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    let row: Vec<f64> = (0..=n).map(|i| choose(n, i)).collect();
    let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
    for k in 0..=2 * n {
        // The common divisor C(2n, k) cancels in the quotient.
        let (mut top, mut under) = (0.0, 0.0);
        for i in k.saturating_sub(n)..=k.min(n) {
            let (Some(p), Some(q), Some(a), Some(b)) =
                (ctrl.get(i), ctrl.get(k - i), row.get(i), row.get(k - i))
            else {
                continue;
            };
            top += a * b * (p[0] * q[0] + p[1] * q[1]);
            under += a * b * p[3] * q[3];
        }
        let r = top / under;
        (lo, hi) = (lo.min(r), hi.max(r));
    }
    (lo.max(0.0), hi)
}

/// The angles of the points `hull` and of `ends`, all within a quarter turn of the hull's mean
/// direction, the turn taken so that the first end is next to `near`; `None` when the points are
/// not in one half plane (the angle then has no bound).
///
/// A point within `axis` (its rounding) of the origin has no angle and needs none: a positive
/// sum turns only with its other terms. An end there takes the angle of the first point off it,
/// the direction the curve leaves in (a meridian out of a pole or an apex).
fn angles(hull: &[[f64; 2]], axis: f64, near: f64) -> Option<(f64, f64, f64, f64)> {
    let turns = |p: &&[f64; 2]| det::hypot(p[0], p[1]) > axis;
    let ends = [*hull.iter().find(turns)?, *hull.iter().rev().find(turns)?];
    let (x, y) = hull
        .iter()
        .fold((0.0, 0.0), |(x, y), p| (x + p[0], y + p[1]));
    let off = |p: &[f64; 2]| {
        let dot = x * p[0] + y * p[1];
        (dot > 0.0).then(|| det::atan2(x * p[1] - y * p[0], dot))
    };
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in hull.iter().filter(turns) {
        let a = off(p)?;
        (lo, hi) = (lo.min(a), hi.max(a));
    }
    let (first, last) = (off(&ends[0])?, off(&ends[1])?);
    let base = det::atan2(y, x);
    let centre = base + ((near - first - base) / TAU).round() * TAU;
    Some((centre + lo, centre + hi, centre + first, centre + last))
}

fn range(form: &SurfaceEval, d: usize, piece: &Piece) -> Option<Range> {
    let points: Vec<[f64; 3]> = piece
        .ctrl
        .iter()
        .map(|[x, y, z, w]| [x / w, y / w, z / w])
        .collect();
    let (p, q) = (*points.first()?, *points.last()?);
    let (mut z_lo, mut z_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for r in &points {
        (z_lo, z_hi) = (z_lo.min(r[2]), z_hi.max(r[2]));
    }
    let (s_lo, s_hi) = radius_squared(&piece.ctrl);
    let (rho_lo, rho_hi) = (s_lo.sqrt(), s_hi.sqrt());
    let (rho_p, rho_q) = (det::hypot(p[0], p[1]), det::hypot(q[0], q[1]));
    // An angle's rounding is the coordinates' over the distance it turns at.
    let turn = |r: f64| (piece.err / r).min(1e-9);
    let span = |(lo, hi, first, last): (f64, f64, f64, f64), slack: f64| Range {
        lo,
        hi,
        first,
        last,
        slack,
    };
    if d == 0 {
        let hull: Vec<[f64; 2]> = points.iter().map(|r| [r[0], r[1]]).collect();
        let a = angles(&hull, piece.err, piece.near)?;
        return Some(span(a, turn(rho_lo)));
    }
    match form {
        SurfaceEval::Cylinder { .. } => Some(span((z_lo, z_hi, p[2], q[2]), piece.err)),
        SurfaceEval::Cone {
            radius_at_origin,
            slope,
            ..
        } => {
            let v =
                |rho: f64, z: f64| ((rho - radius_at_origin) * slope + z) / (1.0 + slope * slope);
            let (inner, outer) = if *slope < 0.0 {
                (rho_hi, rho_lo)
            } else {
                (rho_lo, rho_hi)
            };
            let ends = (v(rho_p, p[2]), v(rho_q, q[2]));
            Some(span(
                (v(inner, z_lo), v(outer, z_hi), ends.0, ends.1),
                piece.err,
            ))
        }
        SurfaceEval::Sphere { radius, .. } => {
            // The first and last points are the ends'; the box between them holds the rest.
            let hull = [
                [rho_p, p[2]],
                [rho_lo, z_lo],
                [rho_hi, z_lo],
                [rho_lo, z_hi],
                [rho_hi, z_hi],
                [rho_q, q[2]],
            ];
            let a = angles(&hull, 0.0, 0.0)?;
            Some(span(a, turn(radius.abs())))
        }
        SurfaceEval::Torus {
            major, minor, tube, ..
        } => {
            let (inner, outer) = (rho_lo - major, rho_hi - major);
            let hull = [
                [rho_p - major, p[2]],
                [inner, z_lo],
                [outer, z_lo],
                [inner, z_hi],
                [outer, z_hi],
                [rho_q - major, q[2]],
            ];
            let (lo, hi, first, last) = angles(&hull, 0.0, piece.near + tube)?;
            Some(span(
                (lo - tube, hi - tube, first - tube, last - tube),
                turn(minor.abs()),
            ))
        }
        SurfaceEval::Eval(..) => None,
    }
}
