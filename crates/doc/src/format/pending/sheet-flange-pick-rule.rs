//! An edge flange on a sheet made from surfaces can carry `pick_rule` (#34762): `covering_end`
//! for a flange picked since the end of a covering flange's grown lap became that flange's end
//! edge, found at the outline the flange bends from and ranked by the edge as it stands. It is
//! saved only when it is `covering_end`; an older design has none, which reads `legacy`, and its
//! flanges keep finding the edges they were built on, however the design is saved again. The last
//! release opens a design with it with a warning that a newer SolidCraft saved it: it ignores the
//! key, so those flanges find their edges as before, and keeps it as it saves again, so the flanges
//! read `covering_end` once more when the design is opened here.
