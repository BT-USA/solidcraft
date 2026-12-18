//! A proved upper bound on how far a record curve lies from a plane, cylinder or cone, from the
//! control points of its Bezier pieces: a piece of positive weights lies in their convex hull,
//! and on each of these surfaces the distance is bounded over a hull by its values at the points
//! and one plane function. On a cylinder or cone it is also bounded by the Bernstein
//! coefficients of the surface's equation along the piece, which vanish for a curve on the
//! surface (a circle on its cylinder). Pieces are halved until the bound is near a value the
//! curve reaches.

use crate::geom::vector3d::Vec3;
use crate::math::det;

/// A surface the bound measures from.
#[derive(Clone, Copy, Debug)]
pub enum HullSurface {
    /// The plane through `origin` along `u` and `v`.
    Plane {
        /// A point of it.
        origin: Vec3,
        /// One direction in it.
        u: Vec3,
        /// Another.
        v: Vec3,
    },
    /// The cylinder (`half_angle` `None`) or cone of radius `radius` at `origin`, its axis
    /// `x × y`.
    Round {
        /// The axis at `v` = 0.
        origin: Vec3,
        /// The frame's x axis.
        x: Vec3,
        /// The frame's y axis.
        y: Vec3,
        /// The radius at `origin`.
        radius: f64,
        /// The cone's half angle.
        half_angle: Option<f64>,
    },
}

/// A curve the bound measures.
#[derive(Clone, Copy, Debug)]
pub enum HullCurve<'a> {
    /// `start + t (end - start)`.
    Line {
        /// At `t` = 0.
        start: Vec3,
        /// At `t` = 1.
        end: Vec3,
    },
    /// `centre + radii[0] cos t x + radii[1] sin t y`.
    Conic {
        /// The centre.
        centre: Vec3,
        /// The frame's x axis.
        x: Vec3,
        /// The frame's y axis.
        y: Vec3,
        /// The two radii.
        radii: [f64; 2],
    },
    /// A B-spline with homogeneous control points `[x w, y w, z w, w]`.
    Spline {
        /// Its knots.
        knots: &'a [f64],
        /// Its control points.
        points: &'a [[f64; 4]],
    },
}

/// A control point, homogeneous `[x w, y w, z w, w]`.
type H = [f64; 4];

/// Halvings of one piece after which its parts keep the bound they have.
const PIECES: usize = 4096;
/// How far past a value reached (or `enough`) a piece's bound may stay.
const SLACK: f64 = 1.01;

/// A surface as the bound measures it: its axis (a plane's normal) and, on a cone or cylinder,
/// its radius at the origin and the radius's change along the axis.
struct On {
    origin: Vec3,
    axis: Vec3,
    round: Option<[f64; 2]>,
}

impl On {
    fn new(surface: &HullSurface) -> Option<On> {
        let (origin, axis, round) = match *surface {
            HullSurface::Plane { origin, u, v } => (origin, u.cross(v), None),
            HullSurface::Round {
                origin,
                x,
                y,
                radius,
                half_angle,
            } => (
                origin,
                x.cross(y),
                Some([radius, half_angle.map_or(0.0, det::tan)]),
            ),
        };
        let length = size(axis);
        (length.is_finite() && length > 0.0).then(|| On {
            origin,
            axis: axis * (1.0 / length),
            round,
        })
    }

    /// The distance of the point `p` from the surface. A cone is one nappe: below its apex, seen
    /// from the generator through `p`, the nearest point is the apex.
    fn at(&self, p: Vec3) -> f64 {
        let d = p - self.origin;
        let v = d.dot(self.axis);
        match self.round {
            None => v.abs(),
            Some([r, slope]) => {
                let out = size(d - self.axis * v);
                let radius = r + v * slope;
                if slope * slope * out + radius >= 0.0 {
                    (out - radius).abs() / (1.0 + slope * slope).sqrt()
                } else {
                    size(p - self.apex(r, slope))
                }
            }
        }
    }

    /// The apex of a cone of radius `r` at the origin, `slope` not zero.
    fn apex(&self, r: f64, slope: f64) -> Vec3 {
        self.origin - self.axis * (r / slope)
    }

    /// A bound on the distance of the piece with control points `piece` from the surface;
    fn over(&self, piece: &[H]) -> f64 {
        let points: Vec<Vec3> = piece.iter().map(|&h| point(h)).collect();
        let Some([r, slope]) = self.round else {
            return points.iter().fold(0.0f64, |m, &p| m.max(self.at(p)));
        };
        let radial = |p: Vec3| {
            let d = p - self.origin;
            d - self.axis * d.dot(self.axis)
        };
        let radius = |p: Vec3| r + (p - self.origin).dot(self.axis) * slope;
        let sum = points
            .iter()
            .fold(Vec3::new(0.0, 0.0, 0.0), |s, &p| s + radial(p));
        // Along `m` the distance from the axis is at least the plane function `radial . m`.
        let m = if size(sum) > 0.0 {
            sum * (1.0 / size(sum))
        } else {
            sum
        };
        let mut out = 0.0f64;
        let (mut near, mut low) = (f64::INFINITY, f64::INFINITY);
        for &p in &points {
            out = out
                .max(size(radial(p)) - radius(p))
                .max(radius(p) - radial(p).dot(m));
            near = near.min(radial(p).dot(m));
            low = low.min(radius(p));
        }
        // Where the whole hull may not project onto the nappe, the distance to the apex, which
        // the nappe holds and which is convex, bounds it.
        if slope * slope * near.max(0.0) + low < 0.0 {
            let apex = self.apex(r, slope);
            return points.iter().fold(0.0f64, |m, &p| m.max(size(p - apex)));
        }
        // `|R(t)|^2 - (w(t) radius(t))^2`, R the homogeneous offset from the axis, over
        // `w(t)^2 (|R / w| + radius)` is the distance from the axis less the radius.
        let denominator = near.max(0.0) + low;
        let weight = piece.iter().fold(f64::INFINITY, |m, h| m.min(h[3]));
        if denominator > 0.0 {
            let terms: Vec<(Vec3, f64)> = piece
                .iter()
                .zip(&points)
                .map(|(h, &p)| (radial(p) * h[3], radius(p) * h[3]))
                .collect();
            out = out.min(product_bound(&terms) / (weight * weight * denominator));
        }
        out / (1.0 + slope * slope).sqrt()
    }
}

/// The largest size of a Bernstein coefficient of `R(t) . R(t) - s(t)^2` for the Bezier
/// functions with coefficients `(R, s)`.
fn product_bound(terms: &[(Vec3, f64)]) -> f64 {
    let Some(p) = terms.len().checked_sub(1) else {
        return f64::INFINITY;
    };
    // Rows of Pascal's triangle: the functions' degree and, for the products, twice it.
    let row = |n: usize| {
        let mut c = vec![1.0f64];
        let mut last = 1.0;
        for k in 1..=n {
            last *= (n + 1 - k) as f64 / k as f64;
            c.push(last);
        }
        c
    };
    let (of, to) = (row(p), row(2 * p));
    let mut sums = vec![0.0f64; to.len()];
    for (i, ((a, s), m)) in terms.iter().zip(&of).enumerate() {
        for (j, ((b, t), n)) in terms.iter().zip(&of).enumerate() {
            if let Some(sum) = sums.get_mut(i + j) {
                *sum += m * n * (a.dot(*b) - s * t);
            }
        }
    }
    let out = sums
        .iter()
        .zip(&to)
        .fold(0.0f64, |out, (s, c)| out.max((s / c).abs()));
    if out.is_finite() {
        out
    } else {
        f64::INFINITY
    }
}

fn size(v: Vec3) -> f64 {
    v.dot(v).sqrt()
}

fn point([x, y, z, w]: H) -> Vec3 {
    Vec3::new(x / w, y / w, z / w)
}

fn mix(a: H, b: H, t: f64) -> H {
    std::array::from_fn(|i| {
        a.get(i)
            .zip(b.get(i))
            .map_or(0.0, |(a, b)| (1.0 - t) * a + t * b)
    })
}

/// The Bezier pieces over `[t0, t1]` of the B-spline on `knots` with control points `points`.
fn spline_pieces(knots: &[f64], points: &[H], [t0, t1]: [f64; 2]) -> Option<Vec<Vec<H>>> {
    let p = knots
        .len()
        .checked_sub(points.len() + 1)
        .filter(|p| (1..points.len()).contains(p))?;
    let mut cut = vec![t0];
    cut.extend(knots.iter().copied().filter(|k| *k > t0 && *k < t1));
    cut.push(t1);
    cut.dedup();
    let mut out = Vec::new();
    for (&a, &b) in cut.iter().zip(cut.iter().skip(1)) {
        // The knot span that holds `a`, the last one for the curve's end.
        let k = knots
            .partition_point(|k| *k <= a)
            .checked_sub(1)?
            .clamp(p, points.len().checked_sub(1)?);
        // The blossom of the span at `p - i` times `a` and `i` times `b` is control point `i`.
        let mut piece = Vec::with_capacity(p + 1);
        for i in 0..=p {
            let mut d = points.get(k - p..=k)?.to_vec();
            for r in 1..=p {
                let u = if r <= p - i { a } else { b };
                for j in (r..=p).rev() {
                    let (lo, hi) = (*knots.get(j + k - p)?, *knots.get(j + 1 + k - r)?);
                    let t = if hi > lo { (u - lo) / (hi - lo) } else { 0.0 };
                    let next = mix(*d.get(j - 1)?, *d.get(j)?, t);
                    *d.get_mut(j)? = next;
                }
            }
            piece.push(*d.get(p)?);
        }
        out.push(piece);
    }
    Some(out)
}

/// The conic `centre + a cos t + b sin t` over `[t0, t1]` as rational quadratics of at most a
/// quarter turn each.
fn conic_pieces(centre: Vec3, a: Vec3, b: Vec3, [t0, t1]: [f64; 2]) -> Option<Vec<Vec<H>>> {
    let count = ((t1 - t0) / std::f64::consts::FRAC_PI_2).ceil();
    if !(1.0..=4096.0).contains(&count) {
        return None;
    }
    let step = (t1 - t0) / count;
    let h = |p: Vec3, w: f64| [p.x, p.y, p.z, w];
    let at = |t: f64| centre + a * det::cos(t) + b * det::sin(t);
    Some(
        (0..count as usize)
            .map(|i| {
                let from = t0 + step * i as f64;
                let (mid, w) = (from + 0.5 * step, det::cos(0.5 * step));
                vec![
                    h(at(from), 1.0),
                    h(centre * w + a * det::cos(mid) + b * det::sin(mid), w),
                    h(at(from + step), 1.0),
                ]
            })
            .collect(),
    )
}

fn pieces(curve: &HullCurve, interval @ [t0, t1]: [f64; 2]) -> Option<Vec<Vec<H>>> {
    match *curve {
        HullCurve::Line { start, end } => {
            let at = |t: f64| {
                mix(
                    [start.x, start.y, start.z, 1.0],
                    [end.x, end.y, end.z, 1.0],
                    t,
                )
            };
            Some(vec![vec![at(t0), at(t1)]])
        }
        HullCurve::Conic {
            centre,
            x,
            y,
            radii: [a, b],
        } => conic_pieces(centre, x * a, y * b, interval),
        HullCurve::Spline { knots, points } => spline_pieces(knots, points, interval),
    }
}

/// An upper bound on the distance from `curve` over `interval` to `surface`: at most 1.01 times
/// the larger of `enough` and the gap, and no more than `over` where the gap is not. A distance
/// past `over` that the curve reaches is returned as it is. A piece whose halvings run out keeps
/// its looser bound, past `over` too: the gap is then too near `over` to tell apart from it.
/// `None` where there is no bound: a surface without an axis, a weight not positive, or a
/// spline with no more control points than its degree.
#[must_use]
pub fn hull_gap_bound(
    surface: &HullSurface,
    curve: &HullCurve,
    interval: [f64; 2],
    [enough, over]: [f64; 2],
) -> Option<f64> {
    let on = On::new(surface)?;
    let todo = pieces(curve, interval)?;
    if todo
        .iter()
        .flatten()
        .any(|h| h[3] <= 0.0 || h.iter().any(|x| !x.is_finite()))
    {
        return None;
    }
    let mut out = 0.0f64;
    for first in todo {
        // Each piece is halved a whole level at a time, on its own count and by its own points,
        // so the direction the curve runs does not decide which part of it is left loose.
        let (mut level, mut halved, mut reached) = (vec![first], 0, enough);
        while !level.is_empty() {
            for end in level.iter().flat_map(|p| [p.first(), p.last()]).flatten() {
                reached = reached.max(on.at(point(*end)));
            }
            // Past `over` the caller's limit is broken whatever the bound would come to.
            if reached > over {
                return Some(reached);
            }
            let last = halved + level.len() > PIECES;
            let mut next = Vec::new();
            for piece in level {
                let bound = on.over(&piece);
                // A bound past `over` where the curve is not found decides nothing.
                if bound <= (SLACK * reached).min(over) || last {
                    out = out.max(bound);
                } else {
                    halved += 1;
                    next.extend(halves(piece));
                }
            }
            level = next;
        }
    }
    Some(out)
}

/// The two halves of a piece, by de Casteljau at the middle: the first points of each row, and
/// the last.
fn halves(mut row: Vec<H>) -> [Vec<H>; 2] {
    let (mut left, mut right) = (Vec::new(), Vec::new());
    while let (Some(&a), Some(&b)) = (row.first(), row.last()) {
        left.push(a);
        right.push(b);
        row = row
            .iter()
            .zip(row.iter().skip(1))
            .map(|(&a, &b)| mix(a, b, 0.5))
            .collect();
    }
    right.reverse();
    [left, right]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    #[test]
    fn a_circle_on_its_cylinder_is_bounded_at_nothing() {
        let (o, x, y) = (v(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
        let cylinder = HullSurface::Round {
            origin: o,
            x,
            y,
            radius: 2.0,
            half_angle: None,
        };
        let circle = HullCurve::Conic {
            centre: v(0.0, 0.0, 5.0),
            x,
            y,
            radii: [2.0, 2.0],
        };
        let bound = hull_gap_bound(&cylinder, &circle, [0.0, 6.0], [1e-7, 1.0]);
        assert!(bound.is_some_and(|b| b <= 1.01e-7), "{bound:?}");
    }

    #[test]
    fn a_peak_between_the_even_samples_is_covered() {
        // A quadratic span one hundredth wide whose middle point stands 1 off the plane: the
        // curve reaches half of that.
        let plane = HullSurface::Plane {
            origin: v(0.0, 0.0, 0.0),
            u: v(1.0, 0.0, 0.0),
            v: v(0.0, 1.0, 0.0),
        };
        let knots = [0.0, 0.0, 0.0, 0.53, 0.53, 0.535, 0.54, 0.54, 1.0, 1.0, 1.0];
        let mut points: Vec<[f64; 4]> = (0..8).map(|i| [f64::from(i), 0.0, 0.0, 1.0]).collect();
        if let Some(p) = points.get_mut(4) {
            p[2] = 1.0;
        }
        let spline = HullCurve::Spline {
            knots: &knots,
            points: &points,
        };
        let bound = hull_gap_bound(&plane, &spline, [0.0, 1.0], [1e-7, 10.0]);
        assert!(bound.is_some_and(|b| (0.5..=1.0).contains(&b)), "{bound:?}");
    }

    #[test]
    fn a_gap_past_the_limit_is_returned_and_too_few_points_are_no_bound() {
        let plane = HullSurface::Plane {
            origin: v(0.0, 0.0, 0.0),
            u: v(1.0, 0.0, 0.0),
            v: v(0.0, 1.0, 0.0),
        };
        let line = HullCurve::Line {
            start: v(0.0, 0.0, 0.0),
            end: v(1.0, 0.0, 3.0),
        };
        let bound = hull_gap_bound(&plane, &line, [0.0, 1.0], [1e-7, 1.0]);
        assert_eq!(bound, Some(3.0));
        let points = [[0.0, 0.0, 0.0, 1.0], [1.0, 0.0, 0.0, 1.0]];
        let short = HullCurve::Spline {
            knots: &[0.0, 0.0, 0.0, 1.0, 1.0],
            points: &points,
        };
        assert_eq!(
            hull_gap_bound(&plane, &short, [0.0, 1.0], [1e-7, 1.0]),
            None
        );
    }

    #[test]
    fn a_long_curve_is_decided_the_same_way_either_way_round() {
        // 256 cubic spans swinging far off a plane, the first a little higher: only it passes
        // the limit, at a point no knot or middle of a span lies on.
        let plane = HullSurface::Plane {
            origin: v(0.0, 0.0, 0.0),
            u: v(1.0, 0.0, 0.0),
            v: v(0.0, 1.0, 0.0),
        };
        let mut knots = vec![0.0];
        for k in 0..=256 {
            knots.extend([f64::from(k); 3]);
        }
        knots.push(256.0);
        let mut points: Vec<[f64; 4]> = (0..769)
            .map(|i| {
                let a = if i < 3 { 2.34 } else { 2.30938 };
                let z = [0.0, a, -a].get(i % 3).copied().unwrap_or(0.0);
                [f64::from(u32::try_from(i).unwrap_or(0)), 0.0, z, 1.0]
            })
            .collect();
        for _ in 0..2 {
            let spline = HullCurve::Spline {
                knots: &knots,
                points: &points,
            };
            let bound = hull_gap_bound(&plane, &spline, [0.0, 256.0], [0.658125, 2.0 / 3.0]);
            assert!(
                bound.is_some_and(|b| b > 2.0 / 3.0 && b < 0.675501),
                "{bound:?}"
            );
            points.reverse();
        }
    }

    #[test]
    fn a_hull_past_a_cones_apex_does_not_hide_the_rest_of_the_curve() {
        // A cone narrowing to its apex below; the first span's control points reach past the
        // apex, the curve does not, and only the second span is past the limit.
        let cone = HullSurface::Round {
            origin: v(0.0, 0.0, 0.0),
            x: v(1.0, 0.0, 0.0),
            y: v(0.0, 1.0, 0.0),
            radius: 1.0,
            half_angle: Some(std::f64::consts::FRAC_PI_4),
        };
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
        let a = 2.34 * std::f64::consts::SQRT_2;
        let mut points = [
            [1.0, -0.003, 0.0, 1.0],
            [-0.1, -0.002, -1.1, 1.0],
            [3.0, -0.001, 2.0, 1.0],
            [4.0, 0.0, 3.0, 1.0],
            [5.0 + a, 0.0, 4.0, 1.0],
            [6.0 - a, 0.0, 5.0, 1.0],
            [7.0, 0.0, 6.0, 1.0],
        ];
        for _ in 0..2 {
            let spline = HullCurve::Spline {
                knots: &knots,
                points: &points,
            };
            let bound = hull_gap_bound(&cone, &spline, [0.0, 2.0], [0.658125, 2.0 / 3.0]);
            assert!(bound.is_some_and(|b| b > 2.0 / 3.0), "{bound:?}");
            points.reverse();
        }
    }

    #[test]
    fn a_curve_starting_past_a_cones_apex_is_still_searched_past_it() {
        let cone = HullSurface::Round {
            origin: v(0.0, 0.0, 0.0),
            x: v(1.0, 0.0, 0.0),
            y: v(0.0, 1.0, 0.0),
            radius: 1.0,
            half_angle: Some(std::f64::consts::FRAC_PI_4),
        };
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let a = 2.32 * std::f64::consts::SQRT_2;
        let mut points = [
            [0.003, 0.0, -1.001, 1.0],
            [4.0 + a, 0.0, 3.0, 1.0],
            [8.0 - a, 0.0, 7.0, 1.0],
            [12.0, 0.0, 11.0, 1.0],
        ];
        for _ in 0..2 {
            let spline = HullCurve::Spline {
                knots: &knots,
                points: &points,
            };
            let bound = hull_gap_bound(&cone, &spline, [0.0, 1.0], [0.664_212_416, 2.0 / 3.0]);
            assert!(bound.is_some_and(|b| b > 2.0 / 3.0), "{bound:?}");
            points.reverse();
        }
    }

    #[test]
    fn a_weighted_curve_that_runs_out_of_halvings_below_an_apex_is_still_bounded() {
        // Weights so far apart that the halvings run out with leaves below the apex, and the
        // curve 0.7 off the cone close to its end.
        let cone = HullSurface::Round {
            origin: v(0.0, 0.0, 0.0),
            x: v(1.0, 0.0, 0.0),
            y: v(0.0, 1.0, 0.0),
            radius: 1.0,
            half_angle: Some(std::f64::consts::FRAC_PI_4),
        };
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let mut points = [
            (-0.1, 0.2, 8192.0),
            (0.4, 1.2, 1.0),
            (0.9, 0.2, 1.0 / 8192.0),
        ]
        .map(|(r, g, w)| {
            [
                (r + std::f64::consts::SQRT_2 * g) * w,
                0.0,
                (r - 1.0) * w,
                w,
            ]
        });
        for _ in 0..2 {
            let spline = HullCurve::Spline {
                knots: &knots,
                points: &points,
            };
            let limits = [0.203_648_735_074_738_3, 2.0 / 3.0];
            let bound = hull_gap_bound(&cone, &spline, [0.0, 1.0], limits);
            assert!(bound.is_some_and(|b| b > 2.0 / 3.0), "{bound:?}");
            points.reverse();
        }
    }

    #[test]
    fn a_point_below_a_cones_apex_is_measured_to_the_apex() {
        // A line along the axis, from on the apex to 3 below it.
        let cone = HullSurface::Round {
            origin: v(0.0, 0.0, 0.0),
            x: v(1.0, 0.0, 0.0),
            y: v(0.0, 1.0, 0.0),
            radius: 1.0,
            half_angle: Some(std::f64::consts::FRAC_PI_4),
        };
        let line = HullCurve::Line {
            start: v(0.0, 0.0, -1.0),
            end: v(0.0, 0.0, -4.0),
        };
        let bound = hull_gap_bound(&cone, &line, [0.0, 1.0], [0.0, 10.0]);
        assert!(bound.is_some_and(|b| (b - 3.0).abs() < 1e-9), "{bound:?}");
    }
}
