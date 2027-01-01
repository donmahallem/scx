// Written for solidcorex. Apache-2.0.
//! The steps of [`super::plan`] for the runs of walls ruled along the face's normal: the picks whose end walls are
//! planned ([`picks_walled`]).

use scx_brep::EdgeId;
use scx_brep::op::Cx;

use super::side::{Asked, Side};
use super::{Chain, beside, closes_to_point};
use crate::insert::InsertError;
use crate::opening::{self};

/// The picks whose end walls are planned: where a run of `found` closes the face to a point against one, or a blend
/// was judged to reach a foot on this face.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn picks_walled(
    side: &Side<'_>,
    found: &[Chain],
    loops: &mut opening::Loops,
    cx: &mut Cx<'_>,
) -> Result<Vec<EdgeId>, InsertError> {
    let Asked {
        body,
        picked,
        judged,
        ..
    } = *side.asked;
    let f = side.ground.f;
    // the picked edges whose ends' walls are planned, both ends together: the box below
    // takes both walls away, so one left out would be cut under (row PF6593). Where the
    // face closes to a point at either end (a wall's foot meets the edge at an acute
    // angle, the pin's `FaceClosesToPoint`, row PF5420); or, at any angle, where the
    // blend was judged to reach a foot on this face (a window's filled corner past its
    // straight or widening side, row PF6617). Plain square or open ends name the size
    // that fits instead (SolidCraft's chamfer wider than its wall)
    let on_this = judged.iter().filter(|j| j.side == f);
    let mut walled: Vec<EdgeId> = on_this.map(|j| j.pick).collect();
    for run in found.iter().filter(|c| !c.closed) {
        let (Some(&(first, _)), Some(&(last, _))) = (run.edges.first(), run.edges.last()) else {
            continue;
        };
        for (end, ahead) in [(first, false), (last, true)] {
            if let Some(g) = beside(body, f, end, ahead, loops, cx)?
                && picked.contains(&g)
                && closes_to_point(body, g, end)
            {
                walled.push(g);
            }
        }
    }
    Ok(walled)
}
