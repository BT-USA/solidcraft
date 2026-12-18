//! A sheet in a design's saved model records `strip_sides` (#34074): the sides of the strips its
//! flanges added to panels that run square from the flange's edge, so that a flange added beside
//! one stands square there. A sheet saved before has none: saved flanges are evaluated again once,
//! which records them. The last release opens a design saved by this build with a warning about
//! its newer format number, ignores `strip_sides`, and evaluates its flanges its own way.
