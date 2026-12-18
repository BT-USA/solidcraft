//! [`solidcore::query::hull_gap`] on record surfaces and curves.

use solidcore::geom::vector3d::Vec3;
use solidcore::query::hull_gap::{hull_gap_bound as bound, HullCurve, HullSurface};
use solidcore_record::brep::{Curve, Surface};

fn vec([x, y, z]: [f64; 3]) -> Vec3 {
    Vec3::new(x, y, z)
}

/// A proved upper bound on the distance from `curve` over `interval` to `surface`, with the
/// meaning of `enough` and `over` of the kernel's `hull_gap_bound`. `None` also for a surface
/// other than a plane, cylinder or cone, and a polyline or intersection curve.
#[must_use]
pub fn hull_gap_bound(
    surface: &Surface,
    curve: &Curve,
    interval: [f64; 2],
    limits: [f64; 2],
) -> Option<f64> {
    let surface = match surface {
        Surface::Plane {
            origin,
            u_axis,
            v_axis,
        } => HullSurface::Plane {
            origin: vec(*origin),
            u: vec(*u_axis),
            v: vec(*v_axis),
        },
        Surface::PlaneThrough {
            origin,
            u_point,
            v_point,
        } => HullSurface::Plane {
            origin: vec(*origin),
            u: vec(*u_point) - vec(*origin),
            v: vec(*v_point) - vec(*origin),
        },
        Surface::Cylinder { frame, radius } => HullSurface::Round {
            origin: vec(frame.origin),
            x: vec(frame.x_axis),
            y: vec(frame.y_axis),
            radius: *radius,
            half_angle: None,
        },
        Surface::Cone {
            frame,
            radius_at_origin,
            half_angle,
        } => HullSurface::Round {
            origin: vec(frame.origin),
            x: vec(frame.x_axis),
            y: vec(frame.y_axis),
            radius: *radius_at_origin,
            half_angle: Some(*half_angle),
        },
        _ => return None,
    };
    let points: Vec<[f64; 4]>;
    let curve = match curve {
        Curve::Line { start, end } => HullCurve::Line {
            start: vec(*start),
            end: vec(*end),
        },
        Curve::Circle { frame, radius } => HullCurve::Conic {
            centre: vec(frame.origin),
            x: vec(frame.x_axis),
            y: vec(frame.y_axis),
            radii: [*radius; 2],
        },
        Curve::Ellipse { frame, radii } => HullCurve::Conic {
            centre: vec(frame.origin),
            x: vec(frame.x_axis),
            y: vec(frame.y_axis),
            radii: *radii,
        },
        Curve::Spline { knots, points: of } => {
            points = of.iter().map(|&[x, y, z]| [x, y, z, 1.0]).collect();
            HullCurve::Spline {
                knots,
                points: &points,
            }
        }
        Curve::RationalSpline { knots, homogeneous } => HullCurve::Spline {
            knots,
            points: homogeneous,
        },
        _ => return None,
    };
    bound(&surface, &curve, interval, limits)
}
