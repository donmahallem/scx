// Written for solidcorex. Apache-2.0.
//! The traced answer of a pair no closed form answers: what the strips, the bands and the corners
//! leave of its faces' boxes, asked of the general intersector piece by piece (module doc of
//! [`cross`](super)).

use std::collections::BTreeMap;

use scx_brep::UvSide;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::{Accuracy, Length, coincident};
use scx_num::vector3d::Point3;
use scx_ssi::general::{March, Traced};
use scx_ssi::{SsiError, general};

use self::asking::Asking;
use self::banding::Banding;
use self::cuts::Cuts;
use self::nets::Nets;
use self::strips::Strips;
use super::band::crease::halves::HalvesEnd;
use super::corner::Local;
use super::joints::Joints;
use super::meeting::{Ended, Kept, Meeting, Question};
use super::{
    BoxKey, Halt, LOOSE, Tried, WITHIN, apart_across_meridian, apart_along_axis, band, beside_owed,
    box_key, corner, crease_clean, crossing_tolerance, crown, grown, hulls, keep_for_last,
    names_a_net_shared, on_share, parted, refined, span_of_box, widened,
};
use crate::error::CheckError;
use crate::findings::{Undecided, Why};
use crate::gaps::{Found, Lifts};

mod asking;
mod banding;
mod cuts;
mod nets;
mod strips;

/// What the intersector answers of a pair, and what was taken out of its asks before.
pub(super) struct Answers {
    /// The answer of each ask; none where the pair is answered in closed form.
    pub(super) traced: Vec<Traced>,
    /// Where each traced answer's ask lies in space, for a shared piece it finds (module doc,
    /// "Coincident surfaces", "A shared piece found by an ask"): the images of the ask's two
    /// boxes (`None` where one is not enclosed), and the nets' pads.
    pub(super) scopes: Vec<([Option<Extent3d>; 2], f64)>,
    /// Whether an ask whose surfaces are proved apart in direction is left with a shared piece
    /// and no curve known (module doc, "Narrow asks across a crossing").
    pub(super) unsettled: bool,
    /// The curves two rounds with one crown plane share in an ask that found a shared piece, by the
    /// answer they belong to (module `crown`).
    pub(super) crowned: BTreeMap<usize, crown::Crowns>,
    /// The balls proved about places inside a shared edge ([`band::graze`]).
    pub(super) grazes: Vec<Local>,
    /// How far the bands' dropped tube end runs reach from each of [`corners_in`](super::corners_in)
    /// (0 where none, and where nothing is traced).
    pub(super) runs: Vec<f64>,
    /// How far each laid edge's trims lie from it.
    pub(super) trims: band::Trims,
}

impl Answers {
    /// Those of a pair answered in closed form: nothing is traced.
    pub(super) fn none(meeting: &Meeting<'_>, joints: &Joints) -> Self {
        Self {
            traced: Vec::new(),
            scopes: Vec::new(),
            unsettled: false,
            crowned: BTreeMap::new(),
            grazes: Vec::new(),
            runs: Vec::new(),
            trims: band::Trims::of(meeting.body, &joints.shared),
        }
    }
}

/// Asks the intersector what the proofs before it leave of the pair, one piece of either face's box
/// against one of the other's at a time. The pair ends here where a proof or an ask settles it,
/// refuses it, or runs out.
pub(super) fn trace<'n, 'b: 'n>(
    meeting: &Meeting<'b>,
    joints: &Joints,
    question: Question,
    mut tried: Tried,
    lifts: Lifts,
    kept: &mut Kept<'n, 'b>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<Answers, Ended> {
    let &Meeting {
        a,
        b,
        ia,
        ib,
        res,
        zone,
        size,
        allowed,
        ..
    } = meeting;
    let whole = meeting.whole();
    let &Joints {
        ref shared, slow, ..
    } = joints;
    let check_contact = question.check_contact;
    let mut scopes: Vec<([Option<Extent3d>; 2], f64)> = Vec::new();
    let mut unsettled = false;
    let mut crowned: BTreeMap<usize, crown::Crowns> = BTreeMap::new();
    // Two walls either side of a plane that the rims of both lie on, or of a surface through the rim
    // they share (module doc, "Either side of a plane"): every common point is within the allowance
    // of one of the rims, so no crossing farther from both than that.
    // Whether shells apart touch there is left to the search.
    // perf: the cells of two faces for a pair of analytic walls about to be traced.
    // perf: where the shared rim lies on no plane, its pieces and their pairs too, 1,000 to 7,100
    // units where two tubes were proved and 10,000 at most, proved or not; the pair is then not
    // traced where it is proved (PF11512).
    if !check_contact {
        match scx_bodyq::meet_at_rims_on_a_plane(a, b, allowed, budget, stop) {
            Ok(Some(near)) if near <= allowed => return Err(Ended::Answered),
            Ok(_) => {}
            Err(e) => return meeting.halt(e.into(), out),
        }
    }
    // A plane and a ring that no closed form answers, from the ring's heights over the plane.
    // perf: a pair the cells leave open pays for them, 4,096 at most, and is traced as before.
    if tried.ringed && !slow {
        tried.creased = true;
        let most = band::crease::Cells::Most;
        if crease_clean(
            whole,
            shared,
            zone,
            &mut kept.spans,
            most,
            budget,
            &mut out.asked,
        ) {
            return Err(Ended::Answered);
        }
    }
    let within = Length::from_mm(allowed * WITHIN);
    // The rim strips (module doc): two units, one a face.
    if budget.charge(2).is_err() {
        out.undecided.push(meeting.open(Why::Exhausted));
        return Err(Ended::Answered);
    }
    let nets = Nets::of(meeting, shared, kept, budget, stop, out)?;
    let strips = Strips::of(
        meeting,
        joints,
        check_contact,
        &nets,
        kept,
        budget,
        stop,
        out,
    )?;
    let (banding, mut corner_reads) = Banding::of(
        meeting, joints, &nets, &strips, within, lifts, kept, budget, stop, out,
    )?;
    let mut asked = banding.asks(meeting, strips.face_speeds[0].as_ref());
    let asking = Asking::of(meeting, joints, &nets, &banding);
    let mut cuts = Cuts::of(
        &asking,
        &mut corner_reads,
        &mut kept.hole_speeds,
        budget,
        stop,
        out,
    )?;
    cuts.out_of(banding.boxes, &mut asked);
    cuts::past_ends(&asking, &mut asked);
    cuts::vanishing(&asking, &mut asked, budget, stop, out);
    let (pads, asked_accs) = (nets.pads, nets.asked_accs);
    let [pad_a, pad_b] = pads;
    let (bands, at_corners) = (&banding.bands, &strips.at_corners);
    let Cuts {
        balls,
        mut tip,
        grazes,
        runs,
        ..
    } = cuts;
    let &Asking {
        surfaces: [sa, sb],
        kept_as,
        charted,
        refused_at_once,
        ..
    } = &asking;
    let Kept { spans, cells, .. } = kept;
    // An ask whose two boxes lie apart by more than the coincidence is not asked (module
    // doc, "Asks apart"): decided from the boxes before the intersector is called, and
    // never for a procedural surface asked as itself, which is refused at its first ask,
    // before any work: only that pair is formed.
    let reach = allowed.max(coincident(res, asked_accs[0], asked_accs[1]).mm());
    // The asks are every piece of one face's box against every piece of the other's, so a
    // piece comes up in as many asks as the other face has pieces: each piece's image and
    // whether it is spent (below) are worked out once and kept for the rest, the same
    // answers (row PF4980: the parted pin's ball and ring were asked over 59272 such
    // pairs of pieces, each enclosing both pieces' images again). Only the pairs whose
    // images are not apart are formed, by a sweep (`asks`), in the list's order: the 73
    // to 99% of the list `boxes_apart` dropped are never made.
    let mut images: [BTreeMap<BoxKey, Option<Extent3d>>; 2] = Default::default();
    let surfaces = [sa, sb];
    let formed: Vec<(Extent2d, Extent2d)> = if refused_at_once {
        asked.first().into_iter().collect()
    } else {
        asked.pairs(reach, |k, bx| {
            let (Some(m), Some(s)) = (images.get_mut(k), surfaces.get(k)) else {
                return None;
            };
            *m.entry(box_key(bx)).or_insert_with(|| s.box_over(bx))
        })
    };
    let mut all = Vec::with_capacity(formed.len());
    let mut spent_kept: [BTreeMap<BoxKey, bool>; 2] = Default::default();
    let mut ranges = BTreeMap::new();
    let mut sides = [a.cell_sides(), b.cell_sides()];
    // Chosen from the topology and the two normals before anything is asked. A common point
    // of the faces within `allowed - gap` of a shared vertex is within the allowance of an
    // edge's end there, on one face or the other, so no crossing.
    let runs_on = !check_contact && !refused_at_once && pads == [0.0; 2] && {
        let [box_a, box_b] = meeting.boxes;
        let span = span_of_box(box_a).min(span_of_box(box_b));
        at_corners
            .iter()
            .any(|&v| corner::runs_on([a, b], charted, v, span, allowed))
    };
    let held: Vec<(Point3, f64)> = if runs_on {
        (meeting.corners().iter())
            .filter(|k| k.gap < allowed)
            .map(|k| (k.at, allowed - k.gap))
            .collect()
    } else {
        Vec::new()
    };
    // Whether records loosen the pair's allowance past what its surfaces' own places need, and
    // what the surfaces are asked at without them (module doc, "Loose records").
    let tight = coincidence_reach_3d(res, Accuracy::ZERO, Accuracy::ZERO, size).mm();
    let bare = grown([Accuracy::ZERO; 2], pads);
    let loose = allowed > LOOSE * tight && bare.is_ok();
    let own = (
        bare.unwrap_or([Accuracy::ZERO; 2]),
        Length::from_mm(within.mm().min(res.zone().mm())),
    );
    let mut pieces = hulls::Pieces::default();
    for (ea, eb) in formed {
        // A box whose image lies in a proved ball (module doc, "Corners decided first"),
        // or that holds no point of its face (module doc, "Outside the face"), leaves no
        // common point to find.
        // perf: an image enclosure per piece and ball, and a cell's side per piece (row
        // PF2378, docs/research/88 "split-gaps-1 slice 2").
        let mut spent = |k: usize, bx: Extent2d| {
            let (Some(kept), Some(side), Some(&s)) =
                (spent_kept.get_mut(k), sides.get_mut(k), charted.get(k))
            else {
                return false;
            };
            *kept.entry(box_key(bx)).or_insert_with(|| {
                balls.iter().any(|&(at, r)| corner::within(s, bx, at, r))
                    || side.side_of(bx) == Some(UvSide::Outside)
            })
        };
        if !refused_at_once && (spent(0, ea) || spent(1, eb)) {
            continue;
        }
        // Two surfaces that run on into each other at the one vertex their faces share
        // (module doc, "Surfaces that run on past a shared vertex", row PF8567).
        // perf: PF8567: up to `parted::PAIRS` pairs of cells an ask, only on such a pair; an
        // ask they do not part is asked as before.
        if runs_on {
            match parted::parted([a, b], [ea, eb], &held, reach, parted::PAIRS, budget, stop) {
                Ok(true) => continue,
                Ok(false) => {}
                Err(h) => return meeting.halt(h, out),
            }
        }
        if !bands.is_empty() {
            match apart_along_axis([sa, sb], [ea, eb], reach, &mut ranges, budget, stop) {
                Ok(true) => continue,
                Ok(false) => {}
                Err(h) => return meeting.halt(h, out),
            }
            // perf: the net's clipped hulls once more for each ask left between a net and
            // a cone (row PF1992)
            match apart_across_meridian([sa, sb], [ea, eb], reach, budget, stop) {
                Ok(true) => continue,
                Ok(false) => {}
                Err(h) => return meeting.halt(h, out),
            }
        }
        // Two pieces of nets with a plane between them (module doc, "Asks apart").
        // perf: PF7284: each piece's patches once a pair of faces, and up to 64 pairs of them an ask;
        // it takes the place of the intersector's ask where it proves the pair.
        if !refused_at_once {
            match pieces.apart([sa, sb], [ea, eb], reach, budget, stop) {
                Ok(true) => continue,
                Ok(false) => {}
                Err(h) => return meeting.halt(h, out),
            }
        }
        // The crease proof where it was not tried before the strips (above).
        if !tried.creased {
            tried.creased = true;
            if crease_clean(
                whole,
                shared,
                zone,
                spans,
                band::crease::Cells::Most,
                budget,
                &mut out.asked,
            ) {
                return Err(Ended::Answered);
            }
        }
        // perf: charge the cell proof to the pair's existing share for
        // boundary proofs. Anything left open takes the usual ask.
        // perf: PF10001: a pair it does not settle pays for up to `Joint`'s cap of cell pairs
        // and is asked as before. PF10203: of 6,396 pairs of rounded segments whose cells run past
        // the 1,024th pair (radius 0.3 to 0.6), 19 are left so, none of them a torus's; the rest are settled
        // in about a third of the units and half of the time they took with the cells alone.
        if let Some(joint) = &mut tip
            && on_share(budget, &mut out.asked, |own| {
                joint.clear([a, b], [ea, eb], &mut sides, allowed, own, stop)
            })
            .is_some()
        {
            continue;
        }
        // What two nets that a plane may part keep of the grant for that proof, asked last
        // ([`HALVES_SHARE`]).
        if !tried.aside {
            tried.aside = true;
            match keep_for_last([a, b], shared, budget, stop, &mut out.asked) {
                Ok(()) => {}
                Err(HalvesEnd::Exhausted) => return meeting.halt(Halt::Exhausted, out),
                Err(HalvesEnd::Cancelled) => return meeting.halt(Halt::Cancelled, out),
            }
        }
        let asked = match kept_as {
            Some((ka, kb)) => general::intersect_kept(
                ka, &ea, kb, &eb, asked_accs, res, within, cells, budget, stop,
            ),
            None => general::intersect_marched(
                sa,
                &ea,
                sb,
                &eb,
                asked_accs,
                res,
                within,
                cells.march(),
                budget,
                stop,
            ),
        };
        // A shared piece named by an ask too narrow to tell a crossing from one surface at
        // the allowance (module doc, "Narrow asks across a crossing").
        // perf: a second ask, at a finer tolerance, only where the first names a shared piece
        // of two analytic surfaces proved apart in direction; what it does not settle leaves
        // the pair open.
        // perf: likewise a proved ask without the records, only where they loosen the pair, a net
        // is asked and the first names a shared piece (module doc, "Loose records").
        let finer = match &asked {
            Ok(t) if !t.coincident.is_empty() => {
                crossing_tolerance([sa, sb], [ea, eb], allowed, reach)
            }
            _ => None,
        };
        let asked = match (asked, finer) {
            (Ok(first), Some(t)) => {
                let (answer, open) = refined(
                    first,
                    general::intersect_marched(
                        sa,
                        &ea,
                        sb,
                        &eb,
                        [Accuracy::default(); 2],
                        t,
                        Length::from_mm(within.mm().min(t.zone().mm())),
                        cells.march(),
                        budget,
                        stop,
                    ),
                );
                unsettled |= open;
                answer
            }
            (Ok(first), None) if loose && names_a_net_shared(&first, [sa, sb]) => {
                let (accs, within) = own;
                match general::intersect_marched(
                    sa,
                    &ea,
                    sb,
                    &eb,
                    accs,
                    res,
                    within,
                    March::PROVED,
                    budget,
                    stop,
                ) {
                    Ok(t) if t.coincident.is_empty() => Ok(t),
                    Err(SsiError::Stopped) => Err(SsiError::Stopped),
                    _ => Ok(first),
                }
            }
            (asked, _) => asked,
        };
        match asked {
            // A net within a bound of its face widens each branch's distance from the
            // faces' intersection by both bounds (module doc, "Procedural faces as their nets").
            Ok(t) => {
                // The tangent curves are read as they stand; that the faces may meet beside
                // them is listed, not passed over (row PF7402).
                out.owed.extend(beside_owed(&t, [ia, ib]));
                // perf: two box enclosures per ask that finds a shared piece.
                let images = if t.coincident.is_empty() {
                    [None, None]
                } else {
                    [sa.box_over(ea), sb.box_over(eb)]
                };
                // perf: up to 512 chords, only for a shared piece of two tori.
                if !t.coincident.is_empty() {
                    match crown::Crowns::of([sa, sb], images, &t.coincident, allowed, budget, stop)
                    {
                        Ok(Some(c)) => {
                            crowned.insert(all.len(), c);
                        }
                        Ok(None) => {}
                        Err(h) => return meeting.halt(h, out),
                    }
                }
                scopes.push((images, pad_a + pad_b));
                all.push(widened(t, pad_a + pad_b));
            }
            Err(SsiError::Stopped) => return Err(CheckError::Cancelled.into()),
            Err(SsiError::Budget(_)) => {
                out.undecided.push(meeting.open(Why::Exhausted));
                return Err(Ended::Answered);
            }
            Err(cause) => {
                out.undecided.push(Undecided::SsiRefused {
                    a: ia,
                    b: ib,
                    cause,
                });
                return Err(Ended::Answered);
            }
        }
    }
    Ok(Answers {
        traced: all,
        scopes,
        unsettled,
        crowned,
        grazes,
        runs,
        trims: banding.trims,
    })
}
