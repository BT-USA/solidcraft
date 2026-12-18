//! Regression test for WR-531 (the fork's tangency-labs/smlib@d5dadaa, capi test
//! `shelled_box_with_a_drilled_hole`): a box with a blind drilled hole (r 3, a 118
//! degree tip) shelled 2 mm inward, open at a side and, separately, at the top. The
//! hole's tip is a cone's apex whose seam is its only edge: the extended offset builds
//! no offset there, so the cone's offset ends open on a circle. Pinned SMLib returns
//! that non-manifold offset as a success (`SmOffsetExecutive.cpp:255-262`). Here the
//! apex's offset is a sphere zone of radius 2 (WR-531's caps) and the shell is a closed
//! solid.
//!
//! The successful result must pass the level-2 check (`check_brep`) clean.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)] // test helpers
use solidcore::math::det;

#[path = "support/offset_fixture.rs"]
mod offset_fixture;

use offset_fixture::{planar_faces_at, shell, volume};
use solidcore::boolean::api_brep::{boolean_difference, boolean_union};
use solidcore::curve::curve::Curve;
use solidcore::math::{Point3, Vec3};
use solidcore::primitive::api_curves::create_line_segment;
use solidcore::primitive::api_primitives::{create_box, create_cylinder};
use solidcore::query::api_queries::brep_is_manifold_solid;
use solidcore::surface::surface::SurfaceKind;
use solidcore::sweep::api_brep::create_rotational_sweep;
use solidcore::topology::brep::validation::{check_brep, CheckLevel};
use solidcore::topology::vertex::{edges, tolerance};
use solidcore::{Brep, Kernel};

/// A 40 x 40 x 20 box with a hole r 3 drilled 10 deep from the top at (20, 20), its
/// tip a 118 degree cone.
fn drilled_box(k: &mut Kernel) -> Brep {
    let (r, top, depth) = (3.0, 20.0, 10.0);
    let tip = r / det::tan(59.0_f64.to_radians());
    let bottom = top - depth;
    let at = |x: f64, z: f64| Point3::new(20.0 + x, 20.0, z);
    let profile = [
        (at(0.0, bottom - tip), at(r, bottom)),
        (at(r, bottom), at(r, top + 1.0)),
        (at(r, top + 1.0), at(0.0, top + 1.0)),
        (at(0.0, top + 1.0), at(0.0, bottom - tip)),
    ];
    let curves: Vec<Curve> = profile
        .iter()
        .map(|&(a, b)| Curve::from(create_line_segment(a, b).unwrap()))
        .collect();
    let curves: Vec<Option<&Curve>> = curves.iter().map(Some).collect();
    let drill = create_rotational_sweep(
        k,
        &curves,
        at(0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        360.0,
        true,
    )
    .unwrap();
    let block = create_box(k, Point3::new(0.0, 0.0, 0.0), 40.0, 40.0, 20.0).unwrap();
    boolean_difference(k, block, drill).unwrap()
}

/// The hole's tip (the cone's apex): the swept profile's end on the axis, exact.
fn tip() -> Point3 {
    Point3::new(20.0, 20.0, 10.0 - 3.0 / det::tan(59.0_f64.to_radians()))
}

/// The drilled box's vertex at the hole's tip (its one vertex with a single edge):
/// its point and tolerance.
fn tip_vertex(part: &Brep) -> (Point3, f64) {
    let tips: Vec<_> = part
        .vertex_list()
        .iter()
        .copied()
        .filter(|&v| edges(part, v, None).unwrap().len() == 1)
        .collect();
    assert_eq!(tips.len(), 1, "one vertex with a single edge");
    (
        part.vertex(tips[0]).unwrap().point,
        tolerance(part, tips[0]).unwrap(),
    )
}

/// The drilled box shelled 2 inward, open at the top or at x = 0, with the drilled box's
/// tip vertex ([`tip_vertex`]).
fn shelled(open_top: bool) -> solidcore::Result<(Kernel, Brep, (Point3, f64))> {
    let mut k = Kernel::default();
    let part = drilled_box(&mut k);
    let tip = tip_vertex(&part);
    let open = if open_top {
        planar_faces_at(&k, &part, 2, 20.0)
    } else {
        planar_faces_at(&k, &part, 0, 0.0)
    };
    assert_eq!(open.len(), 1, "the open face");
    let b = shell(&mut k, part, -2.0, &open)?;
    Ok((k, b, tip))
}

/// The level-2 check's failure count and report lines.
fn check(k: &mut Kernel, b: &mut Brep) -> (usize, Vec<String>) {
    let c = check_brep(k, b, CheckLevel::Level2).unwrap();
    (c.failure_count(), c.lines())
}

/// The radius and centre of each face's sphere.
fn spheres(b: &Brep) -> Vec<(f64, Point3)> {
    b.face_list()
        .iter()
        .filter_map(|&f| match b.face(f).unwrap().surface.as_ref()?.kind() {
            SurfaceKind::Sphere(s) => Some((s.radius(), s.base().position().origin())),
            _ => None,
        })
        .collect()
}

#[test]
fn wr_531_drilled_hole_shells_with_a_sphere_cap() {
    for open_top in [false, true] {
        let case = format!("open_top {open_top}");
        let (mut k, mut b, (tip_point, tip_tol)) = shelled(open_top).unwrap();
        assert!(
            brep_is_manifold_solid(&b).unwrap(),
            "{case}: not a closed solid"
        );
        let caps = spheres(&b);
        assert_eq!(caps.len(), 1, "{case}: one cap on a sphere");
        let (radius, centre) = caps[0];
        // The cap stands in for the tip vertex (`BuildOffsetOfVertex`): it is the exact
        // offset of that vertex, the sphere of the shell's distance 2 about the exact tip,
        // to within the vertex's tolerance, the accuracy the kernel declares there. Its
        // radius is not the distance copied: `create_sphere_from_arcs` fits it to the rim
        // arcs, which are evaluated on the offset cone at coordinates of about 30, so no
        // few-ulps-of-2 bound holds and the vertex's tolerance is the claim. `radius - 2`
        // is exact (Sterbenz: the radius is within a factor 2 of 2). The centre goes
        // through the sphere's placement arithmetic: within the vertex's tolerance of the
        // vertex's point, which lies within the same tolerance of the exact tip (the seam
        // edge, a line swept about the axis through its end, ends at the tip exactly), so
        // within twice it of the tip; the level-2 check below confirms the cap meets its rim.
        assert!((radius - 2.0).abs() <= tip_tol, "{case}: radius {radius}");
        assert!(
            centre.distance(tip_point) <= tip_tol,
            "{case}: centre {centre:?}, tip vertex {tip_point:?}, tolerance {tip_tol}"
        );
        assert!(
            centre.distance(tip()) <= 2.0 * tip_tol,
            "{case}: centre {centre:?} off the tip by more than {}",
            2.0 * tip_tol
        );
        let (failed, lines) = check(&mut k, &mut b);
        assert_eq!(failed, 0, "{case}: {lines:?}");
    }
}

// A pad's side bitten by a hole: a vertical hole beside a pad on a block, the wall wide enough
// that the shell's offset of the hole reaches into the pad's inset column (a shell that is
// refused today with "an edge vanishes": the strip of the pad's side face the hole leaves
// beside it closes at a wall of its own, `closing_wall`, and the shell has to drop it).

/// A 20 x 20 x 10 block, a 3 x 3 x 2 pad centred on its top at (10, 10), and a hole r 1.25
/// (axis z through (10, `y`), from z 5 to 12, so through the pad and 5 deep into the block).
/// The pad's side faces are at x and y 8.5 and 11.5; the hole bites into the y = 8.5 one when
/// `y` > 7.25.
fn pad_with_hole(k: &mut Kernel, y: f64) -> Brep {
    let block = create_box(k, Point3::new(0.0, 0.0, 0.0), 20.0, 20.0, 10.0).unwrap();
    let pad = create_box(k, Point3::new(8.5, 8.5, 10.0), 3.0, 3.0, 2.0).unwrap();
    let joined = boolean_union(k, block, pad).unwrap();
    let hole = create_cylinder(k, Point3::new(10.0, y, 5.0), 1.25, 7.0).unwrap();
    boolean_difference(k, joined, hole).unwrap()
}

/// The pad part shelled `wall` inward, closed (no open face), with its volume.
fn shelled_pad(y: f64, wall: f64) -> solidcore::Result<(Kernel, Brep, f64)> {
    let mut k = Kernel::default();
    let part = pad_with_hole(&mut k, y);
    let mut b = shell(&mut k, part, -wall, &[])?;
    let v = volume(&k, &mut b)?;
    Ok((k, b, v))
}

/// The wall at which the strip of the pad's side face beside a hole at `y` closes. Along the
/// pad's offset side, y = 8.5 + t, the strip runs from the offset pad corner, x = 8.5 + t, to
/// the offset hole, x = 10 - sqrt((1.25 + t)^2 - (8.5 + t - y)^2); its width is zero when
/// t^2 + (2 d - 5.5) t + (0.6875 + d^2) = 0 with d = 8.5 - y (its smaller root; the larger is
/// past the block). For y = 8, d = 1/2: (4.5 - sqrt(16.5)) / 2.
fn closing_wall(y: f64) -> f64 {
    let d = 8.5 - y;
    let b = 2.0 * d - 5.5;
    (-b - det::sqrt(b * b - 4.0 * (0.6875 + d * d))) / 2.0
}

/// The shell built with `y`, `wall`: closed solid, level-2 check clean, volume `expected`
/// (relative `rel`).
fn assert_pad_shell(y: f64, wall: f64, expected: f64, rel: f64) {
    let case = format!("hole centre {y}, wall {wall}");
    let (mut k, mut b, v) = shelled_pad(y, wall).unwrap_or_else(|e| panic!("{case}: {e}"));
    assert!(
        brep_is_manifold_solid(&b).unwrap(),
        "{case}: not a closed solid"
    );
    let (failed, lines) = check(&mut k, &mut b);
    assert_eq!(failed, 0, "{case}: {lines:?}");
    assert!(
        (v - expected).abs() <= rel * expected,
        "{case}: volume {v}, by hand {expected}"
    );
}

// The hand volumes: the shell is the block-and-pad minus its inward offset. The block and pad
// are 4018 less the hole: pi 1.25^2 5 below the top, and in the pad twice the part of the
// hole's disc inside the pad's footprint. The offset is the box [t, 20 - t]^2 x [t, 10 - t]
// and the pad's inset column [8.5 + t, 11.5 - t]^2 x [10 - t, 12 - t], less the hole's offset,
// a cylinder of radius 1.25 + t from z 5 - t up through both (the offset surfaces meet
// sharp, as the shell's extended offset makes them). The strip is closed at the wall:
// nothing of it is in the offset.

#[test]
fn pad_hole_beside_the_pad_shells() {
    // controls: the offset of the hole does not reach the pad's inset side (9.7): nothing
    // new in these, and 7.25 is tangent to the pad's side (the offset reaches 9.7 exactly)
    for y in [6.0, 7.0, 7.25] {
        assert_pad_shell(y, 1.2, 1732.847_356_909_693_2, 1e-6);
    }
}

#[test]
fn pad_hole_centre_7_5_drops_the_closed_strip() {
    // the original strip is 0.75 wide (x 8.5 to 9.25); it closes at the wall 0.5774, below 1.2.
    // The offset hole meets the pad's inset side planes at y = 9.931563: the column survives
    // from there to its back (10.3), 0.2136817758 of its section is left.
    assert_pad_shell(7.5, 1.2, 1732.629_052_393_078, 1e-6);
}

#[test]
fn pad_hole_centre_8_drops_the_closed_strip_and_the_column() {
    // the offset hole meets the inset side planes at y = 10.431563, beyond the column's back
    // (10.3): the farthest column corner is 2.32 from the axis, inside 2.45, the whole column
    // is gone.
    assert_pad_shell(8.0, 1.2, 1731.090_252_456_159_3, 1e-6);
}

// The wall at which the strip closes at centre 8, and the walls either side of it: under it the
// strip is still there, over it the strip has turned inside out.

#[test]
fn pad_hole_centre_8_wall_under_the_closing_wall() {
    assert_pad_shell(8.0, 0.2189, 355.212_307_687_233_5, 1e-6);
}

#[test]
fn pad_hole_centre_8_wall_at_the_closing_wall() {
    let t = closing_wall(8.0);
    assert!((t - (4.5 - det::sqrt(16.5)) / 2.0).abs() < 1e-15, "{t}");
    assert_pad_shell(8.0, t, 355.355_257_019_696_6, 1e-6);
}

#[test]
fn pad_hole_centre_8_wall_over_the_closing_wall() {
    assert_pad_shell(8.0, 0.2191, 355.528_567_114_714_7, 1e-6);
}

// The hole's edge bites 0.018 and 0.020 into the pad's side (y = 7.25 + bite), the wall 1.2:
// the strips are tiny and close at a wall far under 1.2.

#[test]
fn pad_hole_bite_0_018() {
    assert_pad_shell(7.268, 1.2, 1732.851_436_146_747, 1e-6);
}

#[test]
fn pad_hole_bite_0_020() {
    assert_pad_shell(7.27, 1.2, 1732.852_096_324_862_5, 1e-6);
}
