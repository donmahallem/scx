// Written for solidcorex. Apache-2.0.
//! What [`super::plan`] reads of one flat face beside a pick: the face itself ([`Ground`]), and the feet of the
//! walls that stand on it ([`Footing`]).

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::{
    Carried, Cones, Foot, Groups, RoundWall, Wall, blended, carried_wall, ends, standing, wall_of,
};
use crate::carry_on::concave_edge;
use crate::fill_past_rim::frame_square_to;
use crate::insert::InsertError;
use crate::opening::{self};
use crate::past_opening::faces_of;

/// What a plan is asked ([`super::plan`]), and what is read once for all its faces.
pub(super) struct Asked<'a> {
    pub(super) body: &'a Brep,
    pub(super) picked: &'a [EdgeId],
    pub(super) size: f64,
    pub(super) carry: Cones,
    pub(super) stand: bool,
    /// The picks joined end to end, read where `stand`.
    pub(super) groups: &'a Groups,
    /// Where the picks end ([`pick_tips`]).
    pub(super) tips: &'a BTreeSet<VertexId>,
    /// That of the columns ([`WallColumn::tolerance`]).
    pub(super) tolerance: f64,
}

/// The vertices the picks end at, for the cones planned there alone ([`Cones::AtEnds`]); empty for any other `carry`.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn pick_tips(
    body: &Brep,
    picked: &[EdgeId],
    carry: Cones,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<VertexId>, InsertError> {
    // where the picks end, for the cones planned there alone
    let mut tips = BTreeSet::new();
    if carry == Cones::AtEnds {
        let mut budget = cx.budget();
        for &q in picked {
            opening::pay(&mut budget, cx.stop)?;
            tips.extend(ends(body, q).into_iter().flatten());
        }
        cx.scratch.note_charged(budget.used());
    }
    Ok(tips)
}

/// A flat face beside a pick.
pub(super) struct Ground<'a> {
    pub(super) f: FaceId,
    /// Its plane, as the body holds it.
    pub(super) natural: &'a Plane,
    pub(super) origin: Point3,
    /// The face's outward normal.
    pub(super) up: Vec3,
    /// Whether `up` runs against the plane's own normal.
    pub(super) against: bool,
    /// The frame on the face, its z axis `up`.
    pub(super) frame: Frame,
    /// Its loops' uses, in order: each edge with whether the loop runs against it.
    pub(super) edges: Vec<(EdgeId, bool)>,
    /// The picks that may stand on a wall here ([`standing`]), and the others.
    pub(super) clear: Vec<EdgeId>,
    pub(super) held: Vec<EdgeId>,
}

impl<'a> Ground<'a> {
    /// The face `f` of `asked`'s body; `None` where it isn't flat.
    pub(super) fn of(asked: &Asked<'a>, f: FaceId) -> Option<Self> {
        let Asked {
            body,
            picked,
            stand,
            groups,
            ..
        } = *asked;
        let Ok(plane) = scx_bodyq::outward_plane(body, f) else {
            return None;
        };
        let (origin, up) = (plane.point, plane.outward);
        // a forward use has its face on the left seen from the side the plane's own normal
        // points to: seen from the outward side, on the right where that is the inside
        let Some(Surface::Plane(natural)) = body.face(f).map(scx_brep::Face::surface) else {
            return None;
        };
        let against = natural.frame().z().as_vec().dot(up) < 0.0;
        let frame = frame_square_to(origin, up)?;
        // the face's loops' uses, in order: each edge with whether the loop runs against it
        let edges: Vec<(EdgeId, bool)> = body
            .face(f)?
            .uses()
            .map(|u| (u.edge().id(), u.sense() == Sense::Reversed))
            .collect();
        // the picks that may stand on a wall here, and the others
        let clear = if stand {
            standing(body, picked, groups, &edges)
        } else {
            Vec::new()
        };
        let held: Vec<EdgeId> = picked
            .iter()
            .copied()
            .filter(|q| !clear.contains(q))
            .collect();
        Some(Self {
            f,
            natural,
            origin,
            up,
            against,
            frame,
            edges,
            clear,
            held,
        })
    }
}

/// The feet of the walls that stand on a face near the picks, by how each wall is carried on.
pub(super) struct Footing {
    /// Those of the walls ruled along the face's normal, each with whether the face's loop runs against it, and
    /// those walls.
    pub(super) feet: Vec<(EdgeId, bool)>,
    pub(super) walls: Vec<Wall>,
    /// Those of the walls carried on as their own solids.
    pub(super) cones: Vec<(EdgeId, Carried)>,
    /// Those on planes square to the face (they are in `feet` too), and those on planes at any other slope and on
    /// [`RoundWall`]s.
    pub(super) planar: Vec<Foot>,
    pub(super) slanted: Vec<Foot>,
    /// Whether one of `slanted` is on a [`RoundWall`].
    pub(super) round_walls: bool,
    /// Those on every other wall, whichever way it is carried on.
    pub(super) curved: Vec<Foot>,
}

impl Footing {
    /// The feet on the face `ground`; `None` where no wall on it is carried on.
    ///
    /// # Errors
    ///
    /// A spent budget, a stop or a defect.
    pub(super) fn of(
        asked: &Asked<'_>,
        ground: &Ground<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Self>, InsertError> {
        let Asked {
            body,
            picked,
            size,
            carry,
            stand,
            tips,
            tolerance,
            ..
        } = *asked;
        let Ground {
            f,
            up,
            ref edges,
            ref held,
            ..
        } = *ground;
        // the concave edges of the face not picked whose walls are ruled along its normal
        let mut feet = Vec::new();
        let mut walls = Vec::new();
        // under [`WallFoot::Stop`], the feet of walls carried on as their own solids
        let mut cones = Vec::new();
        // the feet on planes: square to the face, and at any other slope (row PF6516)
        let mut planar: Vec<Foot> = Vec::new();
        let mut slanted: Vec<Foot> = Vec::new();
        // whether one of them is a [`RoundWall`]
        let mut round_walls = false;
        // the feet on every other wall
        let mut curved: Vec<Foot> = Vec::new();
        for &(g, reversed) in edges {
            if picked.contains(&g) || feet.iter().any(|&(x, _)| x == g) {
                continue;
            }
            let mut budget = cx.budget();
            let concave = concave_edge(body, g, size, &mut budget, cx);
            cx.scratch.note_charged(budget.used());
            if concave? != Some(true) {
                continue;
            }
            let others: Vec<FaceId> = faces_of(body, g).into_iter().filter(|w| *w != f).collect();
            let [w] = others.as_slice() else {
                continue;
            };
            // a wall a picked edge runs on is blended itself, never given back whole (a
            // pocket's next side, its rim chamfered with this one, row PF5612): the run of
            // this face's feet ends at it (an open run's end, below)
            if blended(body, *w, g, held, size, cx)? {
                continue;
            }
            if scx_bodyq::outward_plane(body, *w).is_err() && RoundWall::of(body, *w, up).is_none()
            {
                curved.push((g, *w));
            }
            if let Some(wall) = wall_of(body, *w, up, cx.promotes()) {
                if matches!(wall, Wall::Plane) {
                    planar.push((g, *w));
                }
                feet.push((g, reversed));
                walls.push(wall);
            } else if (carry == Cones::Every
                || carry == Cones::AtEnds
                    && ends(body, g).is_some_and(|vs| vs.iter().any(|v| tips.contains(v))))
                && let Some(c) = carried_wall(body, *w, g, tolerance)
            {
                // its own solid given back holds no standing pick
                if !stand || !blended(body, *w, g, picked, size, cx)? {
                    cones.push((g, c));
                }
            } else if scx_bodyq::outward_plane(body, *w).is_ok()
                || RoundWall::of(body, *w, up).is_some()
            {
                slanted.push((g, *w));
                round_walls |= RoundWall::of(body, *w, up).is_some();
            }
        }
        if feet.is_empty() && cones.is_empty() && slanted.is_empty() {
            return Ok(None);
        }
        Ok(Some(Self {
            feet,
            walls,
            cones,
            planar,
            slanted,
            round_walls,
            curved,
        }))
    }
}
