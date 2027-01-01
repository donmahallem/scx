// Written for solidcorex. Apache-2.0.
//! What [`super::plan`] reads of one flat face beside a pick: the face itself ([`Ground`]).

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::{Cones, Groups, ends, standing};
use crate::fill_past_rim::frame_square_to;
use crate::insert::InsertError;
use crate::opening::{self};

/// What a plan is asked ([`super::plan`]), and what is read once for all its faces.
pub(super) struct Asked<'a> {
    pub(super) body: &'a Brep,
    pub(super) picked: &'a [EdgeId],
    pub(super) stand: bool,
    /// The picks joined end to end, read where `stand`.
    pub(super) groups: &'a Groups,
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
