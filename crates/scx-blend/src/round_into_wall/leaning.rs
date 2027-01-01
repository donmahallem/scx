// Written for solidcorex. Apache-2.0.
//! The steps of [`super::plan`] for the runs with a wall that leans over the face or is round along it (rows
//! `PF6516` and `PF12540`): which runs there are ([`leaning_runs`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::EdgeId;
use scx_brep::op::Cx;

use super::side::{Asked, Footing, Ground, Side};
use super::{
    Chain, PicksOn, ReadRun, Rounded, RoundedRun, carried_run, ends, picks_beside, rounded_runs,
};
use crate::insert::InsertError;
use crate::opening::{self};
use crate::past_opening::faces_of;

/// The runs of a face with a leaning wall.
pub(super) struct LeaningRuns {
    /// Each run with its walls where they are read already, and the earlier rounds between them.
    pub(super) carried: Vec<(ReadRun, Vec<Rounded>)>,
    /// The picks beside each foot ([`picks_beside`]).
    pub(super) beside_feet: BTreeMap<EdgeId, Vec<EdgeId>>,
    /// The feet left out.
    pub(super) leant: Vec<EdgeId>,
}

/// The runs of the feet `there` with a leaning wall, joined with the square planar walls that are in no closed one of
/// the upright runs `found`.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
pub(super) fn leaning_runs(
    side: &Side<'_>,
    there: &Footing,
    found: &[Chain],
    loops: &mut opening::Loops,
    cx: &mut Cx<'_>,
) -> Result<LeaningRuns, InsertError> {
    let Asked {
        body, size, reach, ..
    } = *side.asked;
    let Ground { f, up, frame, .. } = side.ground;
    let on_face = &side.on_face;
    let Footing {
        round_walls,
        ref planar,
        ref slanted,
        ref curved,
        ..
    } = *there;
    // the runs with a leaning wall (row PF6516): its feet and the square planar ones
    // that close no loop
    let mut open = slanted.clone();
    if !slanted.is_empty() {
        let in_loop = |g: EdgeId| {
            found
                .iter()
                .any(|c| c.closed && c.edges.iter().any(|&(x, _)| x == g))
        };
        open.extend(planar.iter().filter(|(g, _)| !in_loop(*g)));
    }
    let mut leant: Vec<EdgeId> = Vec::new();
    // the picks beside the feet of those runs
    let mut budget = cx.budget();
    let beside_feet = if slanted.is_empty() {
        Ok(BTreeMap::new())
    } else {
        picks_beside(
            body,
            f,
            on_face.iter().copied(),
            loops,
            &mut budget,
            cx.stop,
        )
    };
    cx.scratch.note_charged(budget.used());
    let beside_feet = beside_feet?;
    let (joined, left_out) = if slanted.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        // (at a sharp edge the contact line lies farther in than the size; asked only beside
        // curved walls)
        let mut blend = [0.0_f64; 2];
        for &q in on_face.iter().filter(|_| !curved.is_empty()) {
            blend[0] = blend[0].max(reach(q, f, cx)?.most());
            for w in faces_of(body, q) {
                blend[1] = blend[1].max(reach(q, w, cx)?.most());
            }
        }
        let mut budget = cx.budget();
        let set = (size, blend, &frame);
        let read = rounded_runs(body, up, (&open, curved), on_face, set, &mut budget, cx);
        cx.scratch.note_charged(budget.used());
        read?
    };
    leant.extend(left_out);
    let mut carried: Vec<(ReadRun, Vec<Rounded>)> = Vec::new();
    if round_walls {
        let mut picks = PicksOn {
            deep: Vec::with_capacity(on_face.len()),
            ends: BTreeSet::new(),
        };
        for &q in on_face {
            picks.deep.push((q, reach(q, f, cx)?.most()));
            picks.ends.extend(ends(body, q).into_iter().flatten());
        }
        let mut budget = cx.budget();
        let mut read = Ok(());
        for RoundedRun { walls: run, rounds } in joined {
            if !rounds.is_empty() {
                carried.push(((run, None), rounds));
                continue;
            }
            let on = (up, &frame, size);
            match carried_run(body, run, on, &picks, &mut budget, cx) {
                Ok(more) => carried.extend(more.into_iter().map(|run| (run, Vec::new()))),
                Err(e) => {
                    read = Err(e);
                    break;
                }
            }
        }
        cx.scratch.note_charged(budget.used());
        read?;
    } else {
        let runs = joined.into_iter();
        carried.extend(runs.map(|run| ((run.walls, None), run.rounds)));
    }
    Ok(LeaningRuns {
        carried,
        beside_feet,
        leant,
    })
}
