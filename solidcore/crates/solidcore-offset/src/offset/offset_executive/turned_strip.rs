//! A hole that bites into the side wall of a pad: the thin strip it leaves turns inside out.
//!
//! Where a drilled hole cuts a sliver off a pad's side face, the source keeps a strip of that
//! face narrower than twice the wall. The inward offset of the strip's two long edges cross,
//! so the offset strip has no width left (it is turned inside out) and the offset faces the
//! hole cut through (the pad's side wall, the hole's cylinder and the faces inside the hole's
//! circle) leave a surviving section whose edges no longer meet their neighbours.
//!
//! This module finds such strips, names the hole they bite into by its cylinder face, drops the
//! offset faces inside that hole, and repairs the loops of the faces around it: the offset edges
//! left with no partner are deleted or slid to where the hole's circle meets the surviving
//! faces. Anything it cannot place with certainty (no single cylinder, a second hole circle,
//! an edge with two partners, an end outside the hole's height range) is refused before or
//! while it edits, as an edge that vanishes, and the shell reports the refusal as before.
//!
//! Upstream: none (regularized inner offsets).

use std::collections::BTreeSet;

use super::p1::OffsetExecutive;
use super::p2::OffsetNotifications;
use super::step_gaps::{edgeuse_vertex, null, point_at, set_edge_curve};
use crate::curve::curve::{Curve, CurveKind};
use crate::error::Result;
use crate::geom::axis2_placement::Axis2Placement;
use crate::kernel::Kernel;
use crate::math::{Point3, Vec3};
use crate::nurbs::b_spline_curve::{BSplineCurve, NurbCircleParam};
use crate::surface::surface::p2::SurfaceKind;
use crate::surface::surface::Surface;
use crate::topology::brep::p1 as bp1;
use crate::topology::brep::p3::squeeze_edge;
use crate::topology::edge::{self, NotificationStores, NotifyState};
use crate::topology::edgeuse::p1 as eu;
use crate::topology::face::{p2 as face2, p4 as face4};
use crate::topology::{loopuse, Brep, EdgeId, EdgeuseId, FaceId, VertexId};

/// A strip is turned when its two long edges run back over the source edge by at least this
/// (its offset width is gone).
const STRIP_WIDTH: f64 = 1.0e-7;

/// Two points that are the same point, and a point on the hole's circle or at the end of its
/// height range.
const NEAR: f64 = 1.0e-6;

/// Two edges over one curve: the ends and the middle points agree to this.
const PARTNER_NEAR: f64 = 1.0e-4;

/// The hole a turned strip bites into: its circle, its height range along the circle's axis
/// (all heights measured from `centre`, in this one frame) and the offset faces that touch the
/// turned strip, whose loops the repair may edit.
#[derive(Clone, Debug)]
pub(super) struct TurnedHole {
    centre: Point3,
    axis: Vec3,
    radius: f64,
    lo: f64,
    hi: f64,
    affected: BTreeSet<FaceId>,
}

impl TurnedHole {
    fn height(&self, p: Point3) -> f64 {
        (p - self.centre).dot(self.axis)
    }

    fn radial(&self, p: Point3) -> f64 {
        let d = p - self.centre;
        (d - self.axis * d.dot(self.axis)).length()
    }

    fn in_span(&self, p: Point3) -> bool {
        let h = self.height(p);
        h >= self.lo - NEAR && h <= self.hi + NEAR
    }

    /// The centre of the circle's section at the height of `p`.
    fn centre_at(&self, p: Point3) -> Point3 {
        self.centre + self.axis * self.height(p)
    }
}

/// A run of open edges in one loop, with the edge before it and the edge after it.
struct OpenRun {
    edges: Vec<EdgeId>,
    before: Option<EdgeId>,
    after: Option<EdgeId>,
}

/// A lamina edge as one face runs it: its ends in the face's order and a point in its middle.
struct EdgeOnFace {
    face: FaceId,
    edge: EdgeId,
    from: Point3,
    to: Point3,
    middle: Point3,
}

fn vertex_point(b: &Brep, v: VertexId) -> Result<Point3> {
    Ok(b.vertex(v)?.point)
}

/// The loops of the face's front side, each as its edge uses in order.
fn loops_of(b: &Brep, f: FaceId) -> Result<Vec<Vec<EdgeuseId>>> {
    let (Some(fu), _) = face2::faceuses(b, f)? else {
        return Ok(Vec::new());
    };
    let mut loops = Vec::new();
    for lu in eu::faceuse_loopuses(b, fu, false, None)? {
        loops.push(loopuse::edgeuses(b, lu, None, None)?);
    }
    Ok(loops)
}

/// The two end vertices of an edge, where it has both.
fn ends_of(b: &Brep, e: EdgeId) -> Result<Option<(VertexId, VertexId)>> {
    Ok(match edge::start_end_vertices(b, e)? {
        (Some(a), Some(z)) => Some((a, z)),
        _ => None,
    })
}

/// The free end of `e` in a chain: the end that `other` (the next edge in the chain) does not
/// share.
fn free_end(b: &Brep, e: EdgeId, other: EdgeId) -> Result<Option<VertexId>> {
    let (Some((a, z)), Some((oa, oz))) = (ends_of(b, e)?, ends_of(b, other)?) else {
        return Ok(None);
    };
    Ok(Some(if a == oa || a == oz { z } else { a }))
}

fn squeeze(
    kernel: &mut Kernel,
    b: &mut Brep,
    notifications: &mut OffsetNotifications<'_>,
    e: EdgeId,
    keep: VertexId,
) -> Result<()> {
    let mut stores = NotificationStores {
        records: &mut *notifications.records,
        attributes: &mut *notifications.attributes,
        key_of: notifications.result_key_of,
    };
    NotifyState::from_kernel_stores(&mut stores)
        .with_kernel_env(kernel, |kernel, env| squeeze_edge(kernel, b, env, e, keep))?;
    Ok(())
}

/// Replace an edge's curve and its parameter interval.
fn redraw(
    kernel: &mut Kernel,
    b: &mut Brep,
    notifications: &mut OffsetNotifications<'_>,
    e: EdgeId,
    curve: BSplineCurve,
) -> Result<()> {
    let ivl = curve.natural_interval();
    set_edge_curve(kernel, b, e, curve, notifications)?;
    edge::set_interval(b, e, &ivl)
}

impl OffsetExecutive {
    /// The source faces whose offset strip turned inside out: four straight edges whose two
    /// long edges both run back over the source edge they were offset from. Each offset
    /// face's corners are rebuilt from its edge curves (not the stored vertices, which earlier
    /// passes have merged) and each corner-to-corner edge is measured against its source edge:
    /// the offset displacement along the source edge, negative where the edge runs back.
    pub(super) fn find_turned_strips(
        &mut self,
        kernel: &Kernel,
        original: &Brep,
        b: &mut Brep,
    ) -> Result<()> {
        self.turned_sources.clear();
        for f in bp1::faces(b, None)? {
            let src = match self.faceuse_to_faces.firsts(f).as_slice() {
                [fu] => eu::faceuse_face(original, *fu)?,
                _ => None,
            };
            let Some(src) = src else {
                continue;
            };
            let Some(uses) = loops_of(b, f)?.into_iter().next() else {
                continue;
            };
            let n = uses.len();
            if n != 4 {
                continue;
            }
            let Some(corners) = Self::straight_corners(kernel, b, &uses)? else {
                continue;
            };
            let mut reversed_at: Vec<usize> = Vec::new();
            for (i, &u) in uses.iter().enumerate() {
                let Some(m) = eu::mate(b, u)? else {
                    continue;
                };
                let (mut sources, mut flip) = (self.edgeuse_to_edgeuses.firsts(u), 1.0);
                if sources.is_empty() {
                    sources = self.edgeuse_to_edgeuses.firsts(m);
                    flip = -1.0;
                }
                let [so] = sources.as_slice() else {
                    continue;
                };
                let Some(sm) = eu::mate(original, *so)? else {
                    continue;
                };
                let (q0, q1) = (
                    vertex_point(original, edgeuse_vertex(original, *so)?)?,
                    vertex_point(original, edgeuse_vertex(original, sm)?)?,
                );
                let (Some(&p0), Some(&p1)) = (corners.get((i + n - 1) % n), corners.get(i)) else {
                    continue;
                };
                let (d, e) = (q1 - q0, (p1 - p0) * flip);
                let len = d.length();
                if len <= 0.0 {
                    continue;
                }
                if d.dot(e) / len < STRIP_WIDTH {
                    reversed_at.push(i);
                }
            }
            // a strip: its two opposite long edges are both reversed
            if let [first, second] = reversed_at.as_slice() {
                if *second == *first + 2 {
                    self.turned_sources.insert(src);
                }
            }
        }
        Ok(())
    }

    /// The corners of a face of straight edges: each corner is where an edge's line meets the
    /// next one's. `None` where an edge is not a constant-speed line or two lines are parallel.
    fn straight_corners(
        kernel: &Kernel,
        b: &mut Brep,
        uses: &[EdgeuseId],
    ) -> Result<Option<Vec<Point3>>> {
        let n = uses.len();
        let mut lines: Vec<(Point3, Vec3)> = Vec::new();
        for &u in uses {
            let (p, q, r) = (
                point_at(kernel, b, u, 0.3)?,
                point_at(kernel, b, u, 0.5)?,
                point_at(kernel, b, u, 0.7)?,
            );
            // the edge's own curve must be a constant-speed line (seven samples), not three
            // collinear samples of something curved
            let Some(e) = eu::edge(b, u)? else {
                return Ok(None);
            };
            let straight = match edge::create_trimmed_nurbs_curve(kernel, b, e)?
                .as_ref()
                .map(Curve::kind)
            {
                Some(CurveKind::BSpline(c)) => c.is_line(7, 1e-9)?.is_some(),
                _ => false,
            };
            if !straight {
                return Ok(None);
            }
            lines.push((q, r - p));
        }
        let mut corners: Vec<Point3> = Vec::new();
        for i in 0..n {
            let (Some(&(p0, d0)), Some(&(p1, d1))) = (lines.get(i), lines.get((i + 1) % n)) else {
                return Ok(None);
            };
            let w = p1 - p0;
            let (a, bb, c) = (d0.dot(d0), d0.dot(d1), d1.dot(d1));
            let det = a * c - bb * bb;
            if det.abs() <= 1.0e-12 * a * c {
                return Ok(None);
            }
            let s0 = (w.dot(d0) * c - w.dot(d1) * bb) / det;
            corners.push(p0 + d0 * s0);
        }
        Ok(Some(corners))
    }

    /// The offset faces across a closed edge whose source is a turned strip: they are gone
    /// too. Each is returned with the source face it was offset from.
    pub(super) fn turned_faces_across(
        &self,
        original: &Brep,
        b: &Brep,
        closed_edges: &[(FaceId, Option<(EdgeId, FaceId)>)],
        gone: &BTreeSet<FaceId>,
    ) -> Result<Vec<(FaceId, FaceId)>> {
        let mut found: Vec<(FaceId, FaceId)> = Vec::new();
        if self.turned_sources.is_empty() {
            return Ok(found);
        }
        let all_faces = bp1::faces(b, None)?;
        for &(_, across) in closed_edges {
            let Some((_, across_orig)) = across else {
                continue;
            };
            if !self.turned_sources.contains(&across_orig) {
                continue;
            }
            for &f in &all_faces {
                if gone.contains(&f) || found.iter().any(|&(g, _)| g == f) {
                    continue;
                }
                let src = match self.faceuse_to_faces.firsts(f).as_slice() {
                    [fu] => eu::faceuse_face(original, *fu)?,
                    _ => None,
                };
                if src == Some(across_orig) {
                    found.push((f, across_orig));
                }
            }
        }
        Ok(found)
    }

    /// The hole the turned strips bite into, and the offset faces of the surviving section
    /// inside it (the faces to delete with the strips).
    ///
    /// The hole is named by the one CYLINDER face that touches a turned source strip in the
    /// original body: its circle (centre, axis, radius) is fitted from a closed edge of that
    /// face, and its height range is the face's span along the axis. A second cylinder
    /// face, a cylinder with no circle, two different circles, or none at all refuse: this
    /// returns `None` and the caller refuses the shell before anything is deleted. A cap face
    /// is a neighbour of the strips whose every vertex lies within the circle and the height
    /// range, with at least one strictly inside the circle.
    pub(super) fn turned_hole_caps(
        &mut self,
        kernel: &Kernel,
        original: &Brep,
        b: &mut Brep,
        strips: &[FaceId],
    ) -> Result<Option<Vec<FaceId>>> {
        self.turned_hole = None;
        if self.turned_sources.is_empty() {
            return Ok(Some(Vec::new()));
        }
        // the source faces beside a turned strip
        let mut touching: BTreeSet<FaceId> = BTreeSet::new();
        for &src in &self.turned_sources {
            for e in face4::edges(original, src, None, false, None)? {
                for g in edge::faces(original, e, None)? {
                    if g != src && !self.turned_sources.contains(&g) {
                        touching.insert(g);
                    }
                }
            }
        }
        // their offset faces
        let mut neighbours: Vec<FaceId> = Vec::new();
        for f in bp1::faces(b, None)? {
            if strips.contains(&f) {
                continue;
            }
            let src = match self.faceuse_to_faces.firsts(f).as_slice() {
                [fu] => eu::faceuse_face(original, *fu)?,
                _ => None,
            };
            if src.is_some_and(|s| touching.contains(&s)) {
                neighbours.push(f);
            }
        }
        let mut cylinders: Vec<FaceId> = Vec::new();
        for &g in &neighbours {
            let is_cylinder = match b.face(g)?.surface.as_ref().map(Surface::kind) {
                Some(SurfaceKind::Cone(c)) => c.apex(kernel)?.is_cylinder,
                _ => false,
            };
            if is_cylinder {
                cylinders.push(g);
            }
        }
        // no cylinder beside the strip: not a hole biting into a wall (a step wall that moved
        // past its neighbour, say), so the strip is left to the ordinary closing
        if cylinders.is_empty() {
            self.turned_sources.clear();
            return Ok(Some(Vec::new()));
        }
        // one hole is one cylinder face: two (coaxial spans with a gap between them would
        // read as one tall hole) are not told apart here
        let [cylinder] = cylinders.as_slice() else {
            return Ok(None);
        };
        let Some((centre, axis, radius)) = Self::cylinder_circle(kernel, b, *cylinder)? else {
            return Ok(None);
        };
        let (mut lo, mut hi) = (f64::MAX, f64::MIN);
        for e in face4::edges(b, *cylinder, None, false, None)? {
            if let Some((a, z)) = ends_of(b, e)? {
                for v in [a, z] {
                    let h = (vertex_point(b, v)? - centre).dot(axis);
                    lo = lo.min(h);
                    hi = hi.max(h);
                }
            }
        }
        if lo > hi {
            return Ok(None);
        }
        let hole = TurnedHole {
            centre,
            axis,
            radius,
            lo,
            hi,
            affected: neighbours.iter().copied().collect(),
        };
        let mut caps: Vec<FaceId> = Vec::new();
        for &f in &neighbours {
            if Self::inside_hole(b, f, &hole)? {
                caps.push(f);
            }
        }
        self.turned_hole = Some(hole);
        Ok(Some(caps))
    }

    /// The circle (centre, unit axis, radius) of a cylinder face, fitted through three points
    /// of each of its closed edges; `None` for a face with no closed edge or whose closed
    /// edges are not one circle's sections.
    fn cylinder_circle(
        kernel: &Kernel,
        b: &mut Brep,
        g: FaceId,
    ) -> Result<Option<(Point3, Vec3, f64)>> {
        let mut circle: Option<(Point3, Vec3, f64)> = None;
        for e in face4::edges(b, g, None, false, None)? {
            let Some((a, z)) = ends_of(b, e)? else {
                continue;
            };
            if a != z {
                continue;
            }
            let u = edge::edgeuses(b, e, None, None)?
                .first()
                .copied()
                .ok_or_else(|| null("edge without use"))?;
            let (p, q, r) = (
                point_at(kernel, b, u, 0.15)?,
                point_at(kernel, b, u, 0.5)?,
                point_at(kernel, b, u, 0.85)?,
            );
            let (ab, ac) = (q - p, r - p);
            let n = ab.cross(ac);
            let n2 = n.dot(n);
            if n2 < 1.0e-18 {
                continue;
            }
            let centre =
                p + (n.cross(ab) * ac.dot(ac) + ac.cross(n) * ab.dot(ab)) * (1.0 / (2.0 * n2));
            let found = (centre, n * (1.0 / n2.sqrt()), (p - centre).length());
            if let Some((c0, a0, r0)) = circle {
                let off = c0 - found.0;
                if (off - found.1 * off.dot(found.1)).length() > NEAR
                    || (r0 - found.2).abs() > NEAR
                    || a0.dot(found.1).abs() < 1.0 - 1.0e-9
                {
                    return Ok(None);
                }
            }
            circle = Some(found);
        }
        Ok(circle)
    }

    /// Whether every vertex of the face lies in the hole's disc and height range, and one of
    /// them strictly inside the disc.
    fn inside_hole(b: &Brep, f: FaceId, hole: &TurnedHole) -> Result<bool> {
        let mut strictly = false;
        for e in face4::edges(b, f, None, false, None)? {
            let Some((a, z)) = ends_of(b, e)? else {
                return Ok(false);
            };
            for v in [a, z] {
                let p = vertex_point(b, v)?;
                let radial = hole.radial(p);
                if radial > hole.radius + NEAR || !hole.in_span(p) {
                    return Ok(false);
                }
                strictly |= radial < hole.radius - NEAR;
            }
        }
        Ok(strictly)
    }

    /// The edges of the faces around the hole that have no partner over their curve are the
    /// ones the removed faces left open: delete them, closing the loops. A single open edge from
    /// the circle to a point inside it is a flap: the inside corner slides along its other edge to
    /// where that edge leaves the disc. A chain of open edges from the circle to the circle
    /// collapses to one arc. Every vertex at a flap's ends moves to the new corner, and each
    /// edge that ends at a moved vertex is redrawn.
    ///
    /// Only the faces beside the strips are edited, but an edge's partner is looked for on
    /// every surviving face. Two partners for one edge, or an open end that would leave the
    /// hole's height range, refuse.
    pub(super) fn delete_open_edges(
        &self,
        kernel: &mut Kernel,
        b: &mut Brep,
        notifications: &mut OffsetNotifications<'_>,
    ) -> Result<()> {
        let Some(hole) = self.turned_hole.clone() else {
            return Ok(());
        };
        let faces: Vec<FaceId> = bp1::faces(b, None)?;
        let local: Vec<FaceId> = faces
            .iter()
            .copied()
            .filter(|f| hole.affected.contains(f))
            .collect();
        let open = Self::open_edges(kernel, b, &faces, &hole.affected)?;
        let open_set: BTreeSet<EdgeId> = open.iter().copied().collect();
        let runs = Self::open_runs(b, &local, &open_set)?;
        let mut flaps: Vec<(Point3, Point3, Point3)> = Vec::new();
        for run in runs {
            if let Some(flap) = Self::slide_flap(kernel, b, notifications, &hole, &run)? {
                flaps.push(flap);
                continue;
            }
            Self::collapse_chain(kernel, b, notifications, &hole, &run)?;
        }
        Self::move_flap_corners(kernel, b, notifications, &hole, &local, &flaps)
    }

    /// The edges of the `candidates` faces that are lamina edges with no partner on any face:
    /// an edge over the same curve (same ends either way, same middle point) on another face.
    /// Two partners for one edge refuse.
    fn open_edges(
        kernel: &mut Kernel,
        b: &mut Brep,
        faces: &[FaceId],
        candidates: &BTreeSet<FaceId>,
    ) -> Result<Vec<EdgeId>> {
        let mut on_faces: Vec<EdgeOnFace> = Vec::new();
        for &f in faces {
            for uses in loops_of(b, f)? {
                for (i, &u) in uses.iter().enumerate() {
                    let Some(e) = eu::edge(b, u)? else {
                        continue;
                    };
                    let (Some(sv), Some(ev)) = edge::start_end_vertices(b, e)? else {
                        continue;
                    };
                    if sv == ev || !edge::is_lamina(b, e)? {
                        continue;
                    }
                    // each use starts at its own vertex and ends at the next use's
                    let Some(&next) = uses.get((i + 1) % uses.len()) else {
                        continue;
                    };
                    on_faces.push(EdgeOnFace {
                        face: f,
                        edge: e,
                        from: vertex_point(b, edgeuse_vertex(b, u)?)?,
                        to: vertex_point(b, edgeuse_vertex(b, next)?)?,
                        middle: point_at(kernel, b, u, 0.5)?,
                    });
                }
            }
        }
        let mut open: Vec<EdgeId> = Vec::new();
        for mine in on_faces.iter().filter(|m| candidates.contains(&m.face)) {
            let mut partners = 0;
            for other in &on_faces {
                if other.face == mine.face || other.middle.distance(mine.middle) >= PARTNER_NEAR {
                    continue;
                }
                // which way each face runs the curve is not told here: the level-2 check owns
                // the radial order
                let opposite = other.from.distance(mine.to) < PARTNER_NEAR
                    && other.to.distance(mine.from) < PARTNER_NEAR;
                let same = other.from.distance(mine.from) < PARTNER_NEAR
                    && other.to.distance(mine.to) < PARTNER_NEAR;
                if opposite || same {
                    partners += 1;
                }
            }
            if partners > 1 {
                return Err(null("an edge with more than one partner on its curve"));
            }
            if partners == 0 {
                open.push(mine.edge);
            }
        }
        Ok(open)
    }

    /// The runs of consecutive open edges in the loops of `faces`.
    fn open_runs(b: &Brep, faces: &[FaceId], open: &BTreeSet<EdgeId>) -> Result<Vec<OpenRun>> {
        let mut runs: Vec<OpenRun> = Vec::new();
        for &f in faces {
            for uses in loops_of(b, f)? {
                let n = uses.len();
                let flags: Vec<bool> = uses
                    .iter()
                    .map(|&u| eu::edge(b, u).map(|e| e.is_some_and(|e| open.contains(&e))))
                    .collect::<Result<_>>()?;
                let flag = |k: usize| flags.get(k % n).copied().unwrap_or(false);
                let edge_at = |k: usize| -> Result<Option<EdgeId>> {
                    match uses.get(k % n) {
                        Some(&u) => eu::edge(b, u),
                        None => Ok(None),
                    }
                };
                for i in 0..n {
                    if !flag(i) || flag(i + n - 1) {
                        continue;
                    }
                    let mut edges = Vec::new();
                    let mut j = i;
                    while flag(j) && edges.len() < n {
                        if let Some(e) = edge_at(j)? {
                            edges.push(e);
                        }
                        j += 1;
                    }
                    runs.push(OpenRun {
                        edges,
                        before: edge_at(i + n - 1)?,
                        after: edge_at(j)?,
                    });
                }
            }
        }
        Ok(runs)
    }

    /// A run that is one edge from a point on the circle to a point inside it: squeeze it onto
    /// the inside end and return the corner's move: (the inside end, the circle end, where
    /// the neighbour edge leaves the disc). `None` where the run is not a flap, or where its
    /// neighbour does not leave the disc between its ends.
    fn slide_flap(
        kernel: &mut Kernel,
        b: &mut Brep,
        notifications: &mut OffsetNotifications<'_>,
        hole: &TurnedHole,
        run: &OpenRun,
    ) -> Result<Option<(Point3, Point3, Point3)>> {
        let [e] = run.edges.as_slice() else {
            return Ok(None);
        };
        let Some((sv, ev)) = ends_of(b, *e)? else {
            return Ok(None);
        };
        let (ps, pe) = (vertex_point(b, sv)?, vertex_point(b, ev)?);
        if !hole.in_span(ps) || !hole.in_span(pe) {
            return Ok(None);
        }
        let (rs, re) = (hole.radial(ps), hole.radial(pe));
        let (keep, inside, on) = if (rs - hole.radius).abs() < NEAR && re < hole.radius - NEAR {
            (ev, pe, ps)
        } else if (re - hole.radius).abs() < NEAR && rs < hole.radius - NEAR {
            (sv, ps, pe)
        } else {
            return Ok(None);
        };
        // the neighbour at the inside end
        let mut far: Option<Point3> = None;
        for g in [run.before, run.after].into_iter().flatten() {
            if let Some((gs, ge)) = ends_of(b, g)? {
                let (qs, qe) = (vertex_point(b, gs)?, vertex_point(b, ge)?);
                if qs.distance(inside) < NEAR {
                    far = Some(qe);
                } else if qe.distance(inside) < NEAR {
                    far = Some(qs);
                }
            }
        }
        let Some(far) = far else {
            return Ok(None);
        };
        // where the neighbour edge leaves the disc: the larger root of |inside + t d - c|^2 = r^2
        // in the plane across the axis
        let d = far - inside;
        let dp = d - hole.axis * d.dot(hole.axis);
        let vc = inside - hole.centre;
        let vc = vc - hole.axis * vc.dot(hole.axis);
        let (qa, qb, qc) = (
            dp.dot(dp),
            2.0 * vc.dot(dp),
            vc.dot(vc) - hole.radius * hole.radius,
        );
        let disc = qb * qb - 4.0 * qa * qc;
        if qa <= 0.0 || disc < 0.0 {
            return Ok(None);
        }
        let t = (-qb + disc.sqrt()) / (2.0 * qa);
        if t <= 0.0 || t >= 1.0 {
            return Ok(None);
        }
        let new = inside + d * t;
        if !hole.in_span(new) {
            // the corner would slide out of the hole's height range
            return Err(null(
                "an open edge's corner would leave the hole's height range",
            ));
        }
        squeeze(kernel, b, notifications, *e, keep)?;
        Ok(Some((inside, on, new)))
    }

    /// A chain of open edges that runs from the circle to the circle at one height: squeeze it
    /// to one edge and draw that as the circle's arc. Another run (the sides of the surviving
    /// section) follows its corners and is left. A chain whose ends or inner points lie outside
    /// the hole's height range refuse.
    fn collapse_chain(
        kernel: &mut Kernel,
        b: &mut Brep,
        notifications: &mut OffsetNotifications<'_>,
        hole: &TurnedHole,
        run: &OpenRun,
    ) -> Result<()> {
        let Some((&last, head)) = run.edges.split_last() else {
            return Ok(());
        };
        // the chain's two free ends: the ends of the first and last edge that no neighbour in
        // the chain shares
        let (first_free, last_free) = if let [only] = run.edges.as_slice() {
            match ends_of(b, *only)? {
                Some(ends) => ends,
                None => return Ok(()),
            }
        } else {
            let (Some(&second), Some(&first)) = (run.edges.get(1), run.edges.first()) else {
                return Ok(());
            };
            let Some(&before_last) = run.edges.get(run.edges.len().saturating_sub(2)) else {
                return Ok(());
            };
            match (free_end(b, first, second)?, free_end(b, last, before_last)?) {
                (Some(a), Some(z)) => (a, z),
                _ => return Ok(()),
            }
        };
        let (pa, pz) = (vertex_point(b, first_free)?, vertex_point(b, last_free)?);
        let on_circle = (hole.radial(pa) - hole.radius).abs() < NEAR
            && (hole.radial(pz) - hole.radius).abs() < NEAR;
        let ring_ends = on_circle && (pa - pz).dot(hole.axis).abs() < 1.0e-9;
        if !ring_ends {
            return Ok(());
        }
        if !(hole.in_span(pa) && hole.in_span(pz)) {
            return Err(null(
                "an open chain on the hole circle lies outside its height range",
            ));
        }
        for &e in &run.edges {
            if let Some((a, z)) = ends_of(b, e)? {
                for v in [a, z] {
                    if !hole.in_span(vertex_point(b, v)?) {
                        return Err(null(
                            "an open chain's inner point lies outside the hole's height range",
                        ));
                    }
                }
            }
        }
        for &e in head {
            squeeze(kernel, b, notifications, e, first_free)?;
        }
        let Some((s, t)) = ends_of(b, last)? else {
            return Ok(());
        };
        let (p, q) = (vertex_point(b, s)?, vertex_point(b, t)?);
        let arc = BSplineCurve::create_arc_from_points(
            hole.centre_at(p),
            p,
            q,
            NurbCircleParam::Quadratic,
        )?;
        redraw(kernel, b, notifications, last, arc)
    }

    /// Move every vertex at a flap's two ends to its new corner, then redraw each edge of
    /// `faces` that ends at a moved vertex: a line stays a line, an arc stays the same way round
    /// on the hole's circle.
    fn move_flap_corners(
        kernel: &mut Kernel,
        b: &mut Brep,
        notifications: &mut OffsetNotifications<'_>,
        hole: &TurnedHole,
        faces: &[FaceId],
        flaps: &[(Point3, Point3, Point3)],
    ) -> Result<()> {
        let mut local_vertices: BTreeSet<VertexId> = BTreeSet::new();
        for &f in faces {
            for e in face4::edges(b, f, None, false, None)? {
                if let Some((a, z)) = ends_of(b, e)? {
                    local_vertices.insert(a);
                    local_vertices.insert(z);
                }
            }
        }
        let mut moved: BTreeSet<VertexId> = BTreeSet::new();
        for &v in &local_vertices {
            let at = vertex_point(b, v)?;
            for &(inside, on, new) in flaps {
                if at.distance(inside) < NEAR || at.distance(on) < NEAR {
                    b.vertex_mut(v)?.point = new;
                    moved.insert(v);
                    break;
                }
            }
        }
        let mut to_redraw: BTreeSet<EdgeId> = BTreeSet::new();
        for &f in faces {
            for e in face4::edges(b, f, None, false, None)? {
                if let Some((a, z)) = ends_of(b, e)? {
                    if moved.contains(&a) || moved.contains(&z) {
                        to_redraw.insert(e);
                    }
                }
            }
        }
        for e in to_redraw {
            let Some((sv, ev)) = ends_of(b, e)? else {
                continue;
            };
            let (p, q) = (vertex_point(b, sv)?, vertex_point(b, ev)?);
            let Some(old) = edge::create_trimmed_nurbs_curve(kernel, b, e)? else {
                continue;
            };
            let CurveKind::BSpline(old) = old.kind().clone() else {
                continue;
            };
            let new = if old.is_line(7, NEAR)?.is_some() {
                BSplineCurve::create_line_segment(3, p, q)?
            } else {
                Self::redrawn_arc(hole, &old, p, q)?
            };
            redraw(kernel, b, notifications, e, new)?;
        }
        Ok(())
    }

    /// The arc of the hole's circle from `p` to `q` that runs the same way round as `old`.
    fn redrawn_arc(
        hole: &TurnedHole,
        old: &BSplineCurve,
        p: Point3,
        q: Point3,
    ) -> Result<BSplineCurve> {
        let ivl = old.natural_interval();
        let (os, om, oe) = (
            old.evaluate_point(ivl.min())?,
            old.evaluate_point(ivl.evaluate(0.5))?,
            old.evaluate_point(ivl.max())?,
        );
        let across = |c: Point3, x: Point3| -> Result<Vec3> {
            let d = x - c;
            (d - hole.axis * d.dot(hole.axis)).unitize()
        };
        let c = hole.centre_at(p);
        let ex = across(c, os)?;
        let ey = hole.axis.cross(ex);
        let tau = std::f64::consts::TAU;
        let angle = |x: Point3| {
            let d = x - c;
            crate::math::det::atan2(d.dot(ey), d.dot(ex)).rem_euclid(tau)
        };
        let ccw = angle(om) < angle(oe);
        let (ap, aq) = (angle(p), angle(q));
        let sweep = if ccw {
            (aq - ap).rem_euclid(tau)
        } else {
            (ap - aq).rem_euclid(tau)
        };
        let fx = across(c, p)?;
        let fy = if ccw {
            hole.axis.cross(fx)
        } else {
            hole.axis.cross(fx) * -1.0
        };
        BSplineCurve::create_circle_segment(
            3,
            &Axis2Placement::new(c, fx, fy),
            (p - c).length(),
            0.0,
            sweep.to_degrees(),
            NurbCircleParam::Quadratic,
        )
    }
}
