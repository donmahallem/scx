// Written for solidcorex. Apache-2.0.
//! The traced answer of a pair no closed form answers: what the strips, the bands and the corners
//! leave of its faces' boxes, asked of the general intersector piece by piece (module doc of
//! [`cross`](super)).

use core::f64::consts::FRAC_PI_2;
use std::borrow::Cow;
use std::collections::BTreeMap;

use scx_brep::{Edge, EdgeId, Face, UvSide, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::{Accuracy, Length, coincident};
use scx_num::vector3d::Point3;
use scx_ssi::general::{March, Traced};
use scx_ssi::{SsiError, general};
use scx_surface::Surface;

use super::band::crease::halves::HalvesEnd;
use super::corner::Local;
use super::joints::Joints;
use super::meeting::{Ended, Kept, Meeting, Question};
use super::{
    Asked, BoxKey, CornerCut, Halt, LOOSE, RIM, Tried, WITHIN, apart_across_meridian,
    apart_along_axis, asks, band, beside_owed, box_key, corner, crease_clean, crossing_tolerance,
    crown, cusp, dropped_at, flank, grown, hulls, inner, keep_for_last, kept_net,
    names_a_net_shared, narrow, net_accuracy, net_room, on_share, opposite, parted,
    past_joint_ends, pole_runs, refined, rims_touch, ruling, searched_accuracy,
    shares_unbanded_joint, span_of_box, toward_run, widened,
};
use crate::error::CheckError;
use crate::findings::{Undecided, VanishingTouch, Why};
use crate::gaps::{Found, Lifts};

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
        body,
        a,
        b,
        ia,
        ib,
        near,
        accs,
        accs_mm,
        res,
        zone,
        size,
        allowed,
        ea,
        eb,
        ..
    } = meeting;
    let [ba, bb] = &meeting.bounds;
    let limit = meeting.limit();
    let whole = meeting.whole();
    let &Joints {
        ref shared,
        slow,
        ref slow_edges,
        ref creases,
        ..
    } = joints;
    let check_contact = question.check_contact;
    let asked = kept.asked;
    let Kept {
        speeds,
        spans,
        hole_speeds: kept_speeds,
        uses,
        cells,
        boxes,
        narrows,
        ..
    } = kept;
    let mut scopes: Vec<([Option<Extent3d>; 2], f64)> = Vec::new();
    let mut unsettled = false;
    let mut crowned: BTreeMap<usize, crown::Crowns> = BTreeMap::new();
    let mut grazes: Vec<Local> = Vec::new();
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
        if crease_clean(whole, shared, zone, spans, most, budget, &mut out.asked) {
            return Err(Ended::Answered);
        }
    }
    let within = Length::from_mm(allowed * WITHIN);
    // The rim strips (module doc): two units, one a face.
    if budget.charge(2).is_err() {
        out.undecided.push(meeting.open(Why::Exhausted));
        return Err(Ended::Answered);
    }
    // Each face's surface as the general intersector is asked it: a blend as its exact
    // net (module doc, "Blend faces"), whose speeds and partials the strips and bands
    // read too, so all three are of the same points.
    let as_nets = (
        kept_net(asked, a, budget, stop),
        kept_net(asked, b, budget, stop),
    );
    let [(net_a, pad_a), (net_b, pad_b)] = match as_nets {
        (Ok(x), Ok(y)) => [x, y],
        (Err(h), _) | (_, Err(h)) => return meeting.halt(h, out),
    };
    let nets = [net_a, net_b];
    let pads = [pad_a, pad_b];
    // A face whose accuracy on its net reaches the allowance is refused below. Where that
    // accuracy is a gap its build left to samples, stated at twice what they saw, the gap is
    // searched first: the refusal is then for how far its trims stand, not for the doubling.
    // Only where no record is past the zone: one that is (a gap is left to samples up to its
    // edge's own reach) has widened `allowed` itself, and a gap found smaller is not to be
    // judged by the width its own record gave.
    // perf: such a pair was refused at once and is now asked, in every mode: the full check of a
    // coil of two turns joined through a cylinder's wall takes 53,452 units for 20,341.
    let mut accs = accs;
    let unwidened = accs.iter().all(|acc| acc.length().mm() <= zone);
    if unwidened && (!shared.is_empty() || !meeting.corners().is_empty()) {
        for ((acc, pad), (face, rim)) in accs.iter_mut().zip(pads).zip(meeting.rimmed()) {
            let own = rim.accuracy == Some(*acc) && near.is_none_or(|n| n < *acc);
            let room = |gap| net_accuracy(gap, pad) < allowed;
            if pad > 0.0 && own && !room(acc.length().mm()) {
                match searched_accuracy(face, rim, room, zone, budget, stop) {
                    Ok(Some(found)) if found < *acc => {
                        *acc = near.filter(|&n| n > found).unwrap_or(found);
                    }
                    Ok(_) => {}
                    Err(h) => return meeting.halt(h, out),
                }
            }
        }
    }
    // A procedural face's net is within its bound of the face's surface (module doc,
    // "Procedural faces as their nets"): each face's accuracy as asked carries it. A face whose
    // grown accuracy is no accuracy is refused as its surface would be (PF1632).
    let asked_accs = match grown(accs, [pad_a, pad_b]) {
        Ok(asked) => asked,
        Err(operand) => {
            out.undecided.push(Undecided::SsiRefused {
                a: ia,
                b: ib,
                cause: SsiError::Procedural { operand },
            });
            return Err(Ended::Answered);
        }
    };
    // Each face's strips, narrow ends and bands are read on its net, so every distance
    // they bound ends a pad from the face's points at each end (module doc, "Procedural
    // faces as their nets"): each narrow strip is narrower by twice its face's pad, and
    // each face's accuracy on its net is its own plus twice the pad (0 for a face asked as
    // itself or as its exact net).
    let narrow = pads.map(|pad| net_room(allowed * RIM, pad) / 3.0);
    let on_net =
        [(accs[0], pad_a), (accs[1], pad_b)].map(|(acc, pad)| net_accuracy(acc.length().mm(), pad));
    // Where the nets' pads alone leave a shared edge no band (`band` module doc,
    // "Procedural definitions"), the bands read each fitted procedural face's definition
    // that encloses its partials over the face's box: its points are the face's, so its
    // bands carry no pad. Elsewhere they read the nets, a pad off (a drafted wall fitted
    // within 1e-6, whose definition's enclosures are wider than its net's). A straight
    // meridian flank whose net would be refused with the rim records included (#742)
    // can also use its definition. This only chooses what to try before an ask.
    // perf: one definition `axis_speeds` per such face (kept for its other pairs), and
    // the band proof's enclosures on the definition's formula in place of the net's, only
    // on pairs whose bands the nets are predicted not to prove (row PF2461).
    // The sharpest crease the pair shares as its edges' midpoint readings see it (`band`
    // module doc, "Sharp creases"); a right angle where none is read. It predicts when the
    // individual through-edge estimate consumes the allowance, to choose the surface the
    // band proof reads: it discards nothing, and the proof still settles every cut.
    let sharpest = shared
        .iter()
        .filter_map(|&e| crate::parting(body.edge(e)?, [ia, ib], zone))
        .fold(FRAC_PI_2, f64::min);
    let by_definition = !shared.is_empty() && band::pads_leave_no_band(pads, allowed, sharpest);
    let mut own_speeds = [None; 2];
    for (own, (f, bx, pad, acc, grown)) in own_speeds.iter_mut().zip([
        (a, ea, pad_a, accs[0], on_net[0]),
        (b, eb, pad_b, accs[1], on_net[1]),
    ]) {
        if pad <= 0.0 {
            continue;
        }
        // perf: such a pair was refused at once; its bands and asks now run (PF10904).
        let wall = !shared.is_empty()
            && grown >= allowed
            && acc.length().mm() < allowed
            && flank::is_meridian(f.surface(), zone);
        let key = (f.id(), true);
        *own = match speeds.get(&key) {
            Some(&kept) if by_definition || wall => kept,
            None if by_definition => *speeds
                .entry(key)
                .or_insert_with(|| band::axis_speeds(f.surface(), bx)),
            None if wall => match flank::speeds(f.surface(), bx, budget, stop) {
                Ok(read) => *speeds.entry(key).or_insert(read),
                Err(h) => return meeting.halt(h, out),
            },
            _ => None,
        };
    }
    // A face whose accuracy on its net reaches the allowance leaves no room under it:
    // no strip, band or claim read on the net can settle anything, so the pair is refused
    // as its surface would be, decided from the bounds before anything is asked (a draft
    // wall's fit at half the allowance: module doc, "Procedural faces as their nets").
    // Not where the face is read by its definition at the pair's shared edges and its own
    // accuracy is under the allowance (row PF2580, `band` module doc, "Procedural
    // definitions"): there the bands are proved on the definition, the strips read on
    // the net have no width, and the pair is refused as before unless every shared edge
    // is banded (below).
    // Nor on a pair that shares no edge and no vertex, where the two pads together are
    // within the ask's coincidence (row PF2671: opposite walls of a twisted sweep, 10 mm
    // apart): it has no strip, band or claim under the allowance to settle, only whether
    // the faces meet, and a common point of the faces has points of the two nets within
    // the pads' sum of each other, which the intersector does not drop (it drops a piece
    // pair only when proved apart by more than the coincidence) and so cannot answer
    // empty. It is asked on the nets as any pair is. Decided from the topology and the
    // bounds before anything is asked.
    let pads_within = (Ivl::from(pad_a) + Ivl::from(pad_b)).hi
        <= coincident(res, asked_accs[0], asked_accs[1]).mm();
    let apart = pads_within && shared.is_empty() && meeting.corners().is_empty();
    let [(held_a, lifted_a), (held_b, lifted_b)] = [
        (pads[0], on_net[0], own_speeds[0], accs[0]),
        (pads[1], on_net[1], own_speeds[1], accs[1]),
    ]
    .map(|(pad, on_net, own, acc)| {
        let held = pad > 0.0 && on_net >= allowed && !apart;
        (held, held && own.is_some() && acc.length().mm() < allowed)
    });
    let lifted = [lifted_a, lifted_b];
    if let Some(operand) = [held_a && !lifted_a, held_b && !lifted_b]
        .iter()
        .position(|&r| r)
    {
        out.undecided.push(Undecided::SsiRefused {
            a: ia,
            b: ib,
            cause: SsiError::Procedural { operand },
        });
        return Err(Ended::Answered);
    }
    // Wide strips only beside a slow parting, where the faces part too slowly for the
    // search to separate them at the narrow strip's rim (module doc).
    let wide = [(on_net[0], narrow[0]), (on_net[1], narrow[1])].map(|(acc, narrow)| {
        if slow {
            (allowed - acc).max(0.0)
        } else {
            narrow
        }
    });
    // Each face's narrow ends (module doc, "Narrow ends"), decided from the geometry
    // before anything is asked: no common point with its parameters there crosses.
    let ends = [(a, &nets[0], ea, on_net[0]), (b, &nets[1], eb, on_net[1])]
        .map(|(f, net, bx, acc)| narrows.ends(f, net, bx, (allowed - acc).max(0.0), budget));
    // Each face's speeds over its box, as asked (the same net and box in every pair).
    let face_speeds = [(a, &nets[0], ea), (b, &nets[1], eb)].map(|(f, net, bx)| {
        *speeds
            .entry((f.id(), false))
            .or_insert_with(|| band::axis_speeds(net, bx))
    });
    // On a pair meeting only at shared vertices, the sides along the curve edges that end
    // there are cut wide (module doc, "Rim strips"; row PF2470), chosen from the topology
    // before anything is asked.
    let at_corners: Vec<VertexId> = if shared.is_empty() {
        meeting.corners().iter().map(|k| k.vertex).collect()
    } else {
        Vec::new()
    };
    // So are the sides along a shared edge that is known to its faces no nearer than the
    // narrow strips are wide (module doc, "Rim strips"; row PF1992).
    // Between two analytic faces the narrow strips stand: a wider cut only moves the
    // search's cell edges there (two tubes at a bend's end were no longer decided).
    let traced = [a, b].map(|f| matches!(f.surface(), Surface::Procedural(_)));
    let loose: Vec<EdgeId> = (shared.iter().copied())
        .filter(|_| traced.contains(&true))
        .filter(|&e| {
            let known = |f: Face<'_>| {
                f.uses().filter(|u| u.edge().id() == e).any(|u| {
                    crate::gaps::stated(u.bound(), 0.0)
                        .max(crate::gaps::stated(u.edge().accuracy(), 0.0))
                        > narrow[0].min(narrow[1])
                })
            };
            known(a) || known(b)
        })
        .collect();
    let corner_wide = on_net.map(|acc| (allowed - acc).max(0.0));
    let [at_a, at_b] = corner_wide.map(|w| (w, at_corners.as_slice(), loose.as_slice()));
    // A rim strip can rule out a crossing, but it contains precisely
    // the edge and corner witnesses needed for shell contact.
    // At an existing point joint, keep the corner strips chosen
    // above. A tangency there belongs to the recorded vertex.
    // Faces proved apart hold no witness of either kind, and are not asked: an ask over a
    // whole rim can end on the rim's own curve, where the branch only touches the ask's
    // side and the intersector refuses it (row PF6567). A witness lies within the
    // allowance of each face, and each face's rim within it of the rim's edges.
    // Not where both faces fill their windows: no part of a window is trimmed away for a
    // branch to lie in, and the cells would only do the intersector's work before it.
    // Chosen from the two trims before either is asked; it clears no pair by itself.
    // perf: each boundary pcurve enclosed once a face, against up to `PAIRS` pairs of cells.
    let filled = || {
        [(ba, ea), (bb, eb)].iter().all(|(rim, window)| {
            let &(seen, filled) = rim
                .fills
                .get_or_init(|| (*window, parted::fills(rim, *window)));
            if seen == *window {
                filled
            } else {
                parted::fills(rim, *window)
            }
        })
    };
    if check_contact && at_corners.is_empty() && !filled() {
        match parted::parted(
            [a, b],
            [ea, eb],
            &[],
            4.0 * allowed,
            parted::PAIRS,
            budget,
            stop,
        ) {
            Ok(true) => return Err(Ended::Answered),
            Ok(false) => {}
            Err(h) => return meeting.halt(h, out),
        }
    }
    let (ia_box, ib_box) = if check_contact && at_corners.is_empty() {
        (ea, eb)
    } else {
        let (Some(ia_box), Some(ib_box)) = (
            inner(
                a,
                &nets[0],
                ea,
                face_speeds[0].as_ref(),
                narrow[0],
                wide[0],
                at_a,
            )
            .and_then(|x| narrow::less(x, &ends[0])),
            inner(
                b,
                &nets[1],
                eb,
                face_speeds[1].as_ref(),
                narrow[1],
                wide[1],
                at_b,
            )
            .and_then(|x| narrow::less(x, &ends[1])),
        ) else {
            // A face wholly within its strips (or its narrow ends) scores within them
            // everywhere.
            if check_contact {
                let (rims, at) = (meeting.edges(), (allowed, size, limit));
                rims_touch(body, [a, b], rims, meeting.corners(), at, budget, stop, out)?;
                return Err(Ended::Answered);
            }
            return Err(Ended::Answered);
        };
        (ia_box, ib_box)
    };
    if !shared.is_empty() {
        match ruling::scan(budget, stop, |share| {
            ruling::past_end([(a, corner_wide[0]), (b, corner_wide[1])], share, stop)
        }) {
            Ok(true) => return Err(Ended::Answered),
            Ok(false) => {}
            Err(h) => return meeting.halt(h, out),
        }
    }
    // The bands beside shared edges (module doc): each edge's two bands are proved
    // apart, so the first face less all its bands is asked against the other as the
    // strips cut it, and each band of the first against the second less that edge's band.
    // Decided before anything is asked. A pair answered in closed form is asked whole
    // (module doc, "The band").
    // A face whose surface is procedural as asked either way, its net or itself, is
    // refused at the pair's first ask, whatever its bands, and so is the pair (module doc,
    // "Blend faces"); the first face's operand where both would be, and the second's only
    // where the first is asked as no procedural surface either way. Then the bands are
    // proved only where they might leave nothing to ask (`band::banded`, row PF2396).
    let procedural = |s: &Surface| matches!(s, Surface::Procedural(_));
    let refused = procedural(&nets[0]) || (!procedural(a.surface()) && procedural(&nets[1]));
    let band::Banded {
        mut corner_reads,
        bands,
        trims: banded_trims,
        short,
    } = if general::in_closed_form(a.surface(), &ea, b.surface(), &eb, res, within) {
        band::Banded {
            trims: band::Trims::of(body, shared),
            corner_reads: corner::KeptCorners::over(uses),
            ..Default::default()
        }
    } else {
        // Each face as its bands read it (`by_definition` above): its definition, no
        // pad, or its net.
        let read = [
            (a, &nets[0], pad_a, face_speeds[0], own_speeds[0]),
            (b, &nets[1], pad_b, face_speeds[1], own_speeds[1]),
        ]
        .map(|(f, net, pad, net_speeds, own)| match own {
            Some(sp) => (f.surface(), 0.0, Some(sp)),
            None => (&**net, pad, net_speeds),
        });
        band::banded(
            body,
            [a, b],
            read.map(|r| r.0),
            [ea, eb],
            [&ends[0], &ends[1]],
            [ba, bb],
            shared,
            read.map(|r| r.2),
            read.map(|r| r.1),
            own_speeds.iter().any(Option::is_some),
            allowed,
            refused.then_some(ia_box),
            boxes,
            uses,
            lifts,
            budget,
            stop,
        )
    };
    out.asked.short |= short;
    // A face trimmed past its seam has pcurves outside the one turn its box is cut to: its
    // tubes are read where the box holds them (module doc, "The band").
    let domains = [nets[0].domain(), nets[1].domain()];
    let bands: Vec<_> = bands
        .into_iter()
        .map(|(e, [s, t])| {
            let strips = [
                s.turned_into(domains[0], ia_box),
                t.turned_into(domains[1], ib_box),
            ];
            (e, strips)
        })
        .collect();
    // Where no band holds the shared edges' ends, a net is asked all round a pole one of them
    // ends at (module doc, "Round a net's pole"; row PF4788).
    // perf: a wider ask of such a pair, whose crossings past the trim are traced too; the
    // general method refused the narrower one. The check costs 10 to 16% more on two bodies
    // measured, both undecided before. None where the pole's end was already cut off the box.
    let (ia_box, ib_box) = if bands.is_empty() {
        let at: Vec<VertexId> = shared
            .iter()
            .filter_map(|&e| body.edge(e))
            .flat_map(Edge::ends)
            .collect();
        (
            corner::round_poles(a, b, &at, ea, ia_box),
            corner::round_poles(b, a, &at, eb, ib_box),
        )
    } else {
        (ia_box, ib_box)
    };
    // A face read on its definition past its net's room (`lifted`, above) leaves the pair
    // to its bands: where a shared edge is not banded the pair is refused as before,
    // decided from the bands before anything is asked (row PF2580).
    // perf: SD297 (row PF2580): such a pair's bands are proved where it was refused at
    // once: the framed quarter-turn sheets' whole Full check goes 0.72e9 -> 5.81e9
    // instructions (twist), 0.64e9 -> 5.13e9 (end scale) and 0.94e9 -> 9.22e9 (upright,
    // proved at 128 pieces; test profile), the images enclosed apart on the definitions
    // (`band::images_apart`); a cancellation through the frame law is the lever.
    if let Some(operand) = lifted.iter().position(|&l| l)
        && shared.iter().any(|e| !bands.iter().any(|(b, _)| b == e))
    {
        out.undecided.push(Undecided::SsiRefused {
            a: ia,
            b: ib,
            cause: SsiError::Procedural { operand },
        });
        return Err(Ended::Answered);
    }
    // A face whose box is longer than a period is asked over one period of it, and each band's
    // part past that lies in it a period over (`band` module doc, "Windows longer than a
    // period", row PF7435): taken out there too, and asked with the band.
    // perf: such a pair's asks run to their end where the first refused before.
    let periods = [&nets[0], &nets[1]].map(|n| {
        let d = n.domain();
        [d.u.period(), d.v.period()]
    });
    let laps: Vec<[Vec<Extent2d>; 2]> = bands
        .iter()
        .map(|(_, [band_a, band_b])| {
            [
                band_a.laps(ea, ia_box, periods[0]),
                band_b.laps(eb, ib_box, periods[1]),
            ]
        })
        .collect();
    let rest = band::beyond_all(
        bands
            .iter()
            .zip(&laps)
            .map(|((_, [s, _]), [lap, _])| (s, lap.as_slice())),
        ia_box,
    );
    // How wide a box of the first face is at least along each axis to reach the allowance
    // across (0 where its speeds are not had: no box is narrower).
    // perf: PF8080: a sweep over a band's boxes, and fewer asks where one is joined.
    let least = face_speeds[0]
        .as_ref()
        .and_then(band::speeds_of)
        .map_or([0.0; 2], |m| {
            m.map(|m| if m > 0.0 { allowed / m } else { 0.0 })
        });
    // The box pairs asked: the first face's rest against the second's box, then each
    // band's pieces against the second face's box less that band (`asks`).
    let mut asked = asks::Asks::new(
        core::iter::once((rest, vec![ib_box])).chain(bands.iter().zip(&laps).map(
            |((_, [band_a, band_b]), [lap_a, lap_b])| {
                let mut within = band::with_slivers_joined(band_a.within(ia_box), least);
                within.extend_from_slice(lap_a);
                let other = core::iter::once((band_b, lap_b.as_slice()));
                (within, band::beyond_all(other, ib_box))
            },
        )),
    );
    // A blend face is asked as its net, whose points it is (module doc, "Blend faces"),
    // except beside a slow parting whose bands are not proved: decided from the pair's
    // shared edges and their bands before anything is asked (PF1501, PF1579).
    // perf: a pair whose unbanded slow edges are all creased at an end was refused at once;
    // now its nets are asked (row PF6383)
    let banded = |e: EdgeId| bands.iter().any(|(b, _)| *b == e);
    let unbanded = shares_unbanded_joint(body, slow_edges, banded, [ia, ib], zone);
    let (sa, sb) = match Asked::of_pair(unbanded) {
        Asked::BlendAsNet => (&*nets[0], &*nets[1]),
        Asked::AsIs => (a.surface(), b.surface()),
    };
    // The same two surfaces where both are the body's own or kept nets (`asked`, row
    // PF3955), so that the intersector keeps their cells for the faces' other pairs (row
    // PF3428).
    let own = |n: &Cow<'n, Surface>| match n {
        Cow::Borrowed(s) => Some(*s),
        Cow::Owned(_) => None,
    };
    let kept_as = match Asked::of_pair(unbanded) {
        Asked::BlendAsNet => own(&nets[0]).zip(own(&nets[1])),
        Asked::AsIs => Some((a.surface(), b.surface())),
    };
    // The corner holes (module doc, "Corners decided first"): at a vertex the faces
    // share (with no edge, or where a shared edge's tube drops an end run), a ball the
    // geometry proves holds no common point past its inner disc takes a uv box of each
    // face about the vertex out of every ask. Each face is read as its
    // net where that net is exactly its points (a blend's, row `PF1653`), else as itself.
    // Where a shared edge's tube drops an end run at the vertex, the ball reaches at least
    // past the run (`band` module doc, "Tubes").
    let charted = [(a, &nets[0], pad_a), (b, &nets[1], pad_b)]
        .map(|(f, net, pad)| if pad == 0.0 { &**net } else { f.surface() });
    // A procedural surface asked as itself is refused at the first ask, before any work
    // (module doc, "Blend faces"): no hole would save an ask, so no ball is proved.
    let refused_at_once = [sa, sb].iter().any(|s| matches!(s, Surface::Procedural(_)));
    let runs: Vec<f64> = meeting
        .corners()
        .iter()
        .map(|k| dropped_at(body, &bands, k.vertex))
        .collect();
    let mut tip = None;
    // The balls proved, each by its centre and radius: an ask with a box inside one is
    // not asked (module doc, "Corners decided first").
    let mut balls: Vec<(Point3, f64)> = Vec::new();
    // What the corners take out of the asks, taken out once every corner is read: the holes
    // of two corners on one side of a face are brought to one width first where they differ
    // by a rounding (`corner::levelled`).
    let mut cuts: Vec<CornerCut> = Vec::new();
    for (k, &least) in meeting
        .corners()
        .iter()
        .zip(&runs)
        .filter(|_| !refused_at_once)
    {
        // With a shared edge, only a vertex a tube drops an end run at is left to the asks
        // near the joint; elsewhere the bands decide it and the ball would save no ask.
        // perf: a ball proved at every shared-edge vertex cost the blend room checks of
        // rig 021 +8% (65.2e9 -> 70.6e9 instructions) with no verdict moved. At the
        // dropped runs' vertices only (row PF1653, SD row asked): rig 021 +3.9% (67.7e9),
        // every-block cylinder crease r1 +1.7%, 1207 r0-5 round and check 60.2e9 ->
        // 67.6e9 (its two refused pairs now asked and decided).
        // So too where a shared edge's side band is cut short of either face's box at
        // the vertex (row PF2392; module doc, "Corners decided first"): the strip past the
        // cut is asked with the rest of the box up to the vertex, where the faces touch
        // along the joint's line run on past the edge.
        // perf: a ball proved at such vertices only, found by one `corner::foot` a face
        // and its bands read at a shared-edge vertex with no dropped run; a private loft
        // body's full check 4,391,286 units with one pair left Exhausted -> 1,434,504, all
        // decided (row PF2392, docs/research/88 "sc-hangs-4 slice 2").
        let short = || {
            [(a, ia_box), (b, ib_box)]
                .iter()
                .enumerate()
                .any(|(j, &(f, bx))| {
                    // Every foot: a face whose seam runs into the vertex has one at each
                    // end of its box across it (row PF2850).
                    corner::feet(f, k.vertex).into_iter().any(|at| {
                        bands.iter().any(|(e, strips)| {
                            body.edge(*e).is_some_and(|e| e.ends().contains(&k.vertex))
                                && strips.get(j).is_some_and(|s| s.cut_short_at(at, bx))
                        })
                    })
                })
        };
        // And where both faces are collapsed to the vertex (row `PF2850`, the pf87 dome's
        // halves at their pole): the bands along the shared edges run to within a hair of
        // the pole, and the asks between them meet there, where both faces lie within the
        // allowance of each other all round.
        // perf: one walk of each face's loop per shared-edge vertex, and a ball where both
        // faces are collapsed there.
        let poles = || corner::collapsed_at(a, k.vertex) && corner::collapsed_at(b, k.vertex);
        // And at an end of a crease the bands do not decide (module doc, "Corners decided
        // first", a crease's unbanded end; rows PF3031, PF3032): the pair is asked whole
        // there, and where the crease closes to one tangent plane at its end the faces lie
        // within the allowance of each other beside the vertex. Only a crease: at a smooth
        // joint's end the holes leave a sliver along the joint the asks do not resolve.
        let unbanded_crease = || {
            creases.iter().any(|&e| {
                !bands.iter().any(|(b, _)| *b == e)
                    && body.edge(e).is_some_and(|e| e.ends().contains(&k.vertex))
            })
        };
        if !shared.is_empty() && least == 0.0 && !short() && !poles() && !unbanded_crease() {
            continue;
        }
        // Where both faces are collapsed to the vertex, a side band's dropped run there
        // too (row `PF2850`, [`pole_runs`]).
        let towards = [(a, ia_box, 0), (b, ib_box, 1)].map(|(f, bx, j)| {
            let mut runs = toward_run(body, &bands, k.vertex, j);
            if poles() {
                runs.extend(pole_runs(body, &bands, f, bx, k.vertex, j));
            }
            runs
        });
        // Two pole charts cusped at the vertex (row `PF5556`, [`cusp`] module doc): each
        // core decided alone is taken out of its face's asks, and the products proved to
        // meet only along the joint (the cores', the transition's out past the tubes'
        // dropped runs there) out of those products only.
        // The budget's exhaustion or the check's stop there ends the pair as anywhere else.
        if poles() {
            match cusp::taken(
                [(a, ea, &towards[0]), (b, eb, &towards[1])],
                k,
                shared,
                accs_mm,
                allowed,
                budget,
                stop,
            ) {
                Ok(Some(taken)) => cuts.push(CornerCut::Cusp(taken)),
                Ok(None) | Err(cusp::Open::Unread | cusp::Open::Cells) => {}
                Err(cusp::Open::Exhausted) => return meeting.halt(Halt::Exhausted, out),
                Err(cusp::Open::Cancelled) => return meeting.halt(Halt::Cancelled, out),
            }
        }
        // Two faces collapsed to the vertex on opposite sides of it (row `PF7206`,
        // [`opposite`] module doc): the product of their regions there, proved to meet
        // only at the vertex, is taken out. A shared edge into the vertex leaves it on one
        // side of any plane, so there is nothing to try with one.
        let joined = |e: &EdgeId| body.edge(*e).is_some_and(|e| e.ends().contains(&k.vertex));
        if poles() && !shared.iter().any(joined) {
            let faces = [(a, ea), (b, eb)];
            match opposite::taken(faces, k.vertex, k.at, accs_mm, allowed, budget, stop) {
                Ok(Some(regions)) => cuts.push(CornerCut::Product(regions)),
                Ok(None) | Err(cusp::Open::Unread | cusp::Open::Cells) => {}
                Err(cusp::Open::Exhausted) => return meeting.halt(Halt::Exhausted, out),
                Err(cusp::Open::Cancelled) => return meeting.halt(Halt::Cancelled, out),
            }
        }
        // The ball's reach is chosen once, from the geometry, before anything is asked:
        // at least the dropped runs' reach, and far enough that the certified image of
        // each face's uv hull of the foot and its dropped runs lies in it, so the hole
        // can take the whole run (row `PF2307`, `corner::reach_toward`). One ball, no
        // second try at another radius.
        // perf: one hull image enclosure per face here, and the ball's charts and holes of
        // the wider reach; touching_flat round and check fell (r14 124.8e9 -> 53.8e9
        // instructions, r16 214.5e9 -> 39.5e9), r3 unchanged (row PF2307).
        let near = corner::least_ball(allowed).max(least);
        let mut walk = corner::Walk::over(&corner_reads.uses, body, budget, stop);
        let reach = [(a, ea, 0), (b, eb, 1)]
            .iter()
            .filter_map(|&(f, uv, j)| {
                let at = body.vertex(k.vertex)?.point();
                corner::reach_toward(
                    &mut walk,
                    f,
                    charted.get(j)?,
                    uv,
                    (k.vertex, near),
                    at,
                    towards.get(j)?,
                )
            })
            .fold(least, f64::max);
        if let Err(h) = walk.ended() {
            return meeting.halt(h, out);
        }
        let Local::Ball { at, r, .. } = corner::local(
            &mut corner_reads,
            body,
            [a, b],
            charted,
            [ba, bb],
            k.vertex,
            k.gap,
            allowed,
            0.0,
            reach,
            &banded_trims,
            budget,
            stop,
        ) else {
            // A tube ending at a net's pole can leave a run the corner
            // cannot read as a graph. Decide the remaining boxes directly
            // on the two trimmed faces where possible (parted::Joint).
            if least > 0.0
                && pads == [0.0; 2]
                && let [id] = shared.as_slice()
                && let Some(edge) = body.edge(*id)
                && edge.ends().contains(&k.vertex)
                && [a, b].iter().any(|&f| {
                    matches!(f.surface(), Surface::Nurbs(_)) && corner::collapsed_at(f, k.vertex)
                })
            {
                tip = parted::Joint::new(edge, k.vertex);
            }
            continue;
        };
        balls.push((at, r));
        // Each face's hole on its own: a common point with either face's parameters in
        // its hole lies in the ball, so one face's hole is taken out where the other's is
        // not found (row `PF2715`: a short edge of the other face's at the vertex lies in
        // the ball whole, and its passage is not read).
        let mut walk = corner::Walk::over(&corner_reads.uses, body, budget, stop);
        let found = [
            corner::hole(
                &mut corner_reads,
                &mut walk,
                a,
                charted[0],
                ea,
                k.vertex,
                at,
                r,
                &towards[0],
                kept_speeds,
            ),
            corner::hole(
                &mut corner_reads,
                &mut walk,
                b,
                charted[1],
                eb,
                k.vertex,
                at,
                r,
                &towards[1],
                kept_speeds,
            ),
        ];
        if let Err(h) = walk.ended() {
            return meeting.halt(h, out);
        }
        if found.iter().all(Option::is_none) {
            continue;
        }
        // perf: where one hole is found and the other not, the found one is grown and cut
        // out where before the asks were left whole: `corner::spent`'s cells for that face,
        // and its asks cut in up to four.
        // Each hole grown, as one box, over the cells beside it whose image lies in the
        // ball (row `PF2331`, `corner::spent`, `corner::grown`), and, where a tube dropped
        // a run at the vertex, the run's own hull beside it (`corner::run_hole`, row
        // PF2458): the square about the foot stops where its far corner across the run
        // leaves the ball, short of the kept tube. A face with the square alone is cut by
        // it as before ([`corner::less`]); a face with none is not cut.
        let [ha, hb] = found;
        let holes = [(a, 0, ea, ha), (b, 1, eb, hb)].map(|(f, j, uv, h)| {
            let Some(h) = h else {
                return Vec::new();
            };
            let h = charted.get(j).map_or(h, |s| {
                let sx = corner::seam_box(&mut walk, f, s, (k.vertex, r), uv);
                corner::grown(h, &corner::spent(f, s, sx, k.vertex, at, r, h), sx)
            });
            let run = towards.get(j).and_then(|t| {
                corner::run_hole(&mut walk, f, charted.get(j)?, uv, k.vertex, at, r, t)
            });
            let mut hs = vec![h];
            // perf: a seam's copies of the hole, only where a face's seam runs into the
            // vertex (row PF2850).
            if let Some(s) = charted.get(j) {
                hs.extend(corner::seam_copies(&mut walk, f, s, (k.vertex, r), h));
                // Only where both faces are collapsed to the vertex (row `PF2850`): beside
                // a face that is not (11429 call 6's revolved face on its axis against a
                // plane), the strip changed the asks and two pairs were refused.
                if poles() {
                    hs.extend(corner::pole_holes(
                        &mut walk,
                        f,
                        s,
                        uv,
                        k.vertex,
                        at,
                        r,
                        kept_speeds,
                    ));
                }
            }
            hs.extend(run);
            // Each hole a period over too, where the face is asked over one period of a longer
            // box (row PF7435), as its bands are.
            if let (Some(&asked), Some(&turns)) = ([ia_box, ib_box].get(j), periods.get(j)) {
                hs.extend(band::laps(&hs, uv, asked, turns));
            }
            hs
        });
        if let Err(h) = walk.ended() {
            return meeting.halt(h, out);
        }
        cuts.push(CornerCut::Holes(holes));
    }
    // The places inside a shared edge its bands do not decide where the faces turn tangent
    // (module `band::graze`, row PF12572): a ball proved there is taken out as a corner's is.
    // perf: PF12572: one walk of each face's loops where there is such an edge, 64 readings of
    // the two normals along each, and a proof a place found, in place of the intersector's stall there.
    if !refused_at_once && pads == [0.0; 2] {
        let [on_a, on_b] = charted;
        let [per_a, per_b] = periods;
        let one = (a, ea, on_a, ia_box, per_a);
        let two = (b, eb, on_b, ib_box, per_b);
        let open_edges: Vec<_> = (shared.iter().filter(|&&e| !banded(e)))
            .filter_map(|&e| body.edge(e))
            .collect();
        let read = band::graze::balls(
            &open_edges,
            [one, two].map(|(face, uv, surface, _, _)| band::graze::Side { face, surface, uv }),
            allowed,
            budget,
            stop,
        );
        let read = match read {
            Ok(read) => read,
            Err(h) => return meeting.halt(h, out),
        };
        for ball in read {
            balls.push((ball.at, ball.r));
            grazes.push(Local::Ball {
                at: ball.at,
                r: ball.r,
                inner: allowed,
            });
            let [p, q] = ball.feet;
            let holes = [(one, p), (two, q)].map(|((f, uv, on, asked, turns), foot)| {
                let hole = corner::hole_at(f, on, uv, foot, ball.at, ball.r, &[], kept_speeds);
                let mut hs = Vec::from_iter(hole);
                hs.extend(band::laps(&hs, uv, asked, turns));
                hs
            });
            cuts.push(CornerCut::Holes(holes));
        }
    }
    for (j, &bx) in [ia_box, ib_box].iter().enumerate() {
        corner::levelled(
            bx,
            cuts.iter_mut()
                .filter_map(|c| match c {
                    CornerCut::Holes(holes) => holes.get_mut(j),
                    CornerCut::Cusp(_) | CornerCut::Product(_) => None,
                })
                .flatten(),
        );
    }
    for cut in &cuts {
        cut.out_of(&mut asked);
    }
    // Past a slow joint's end (module doc, "Past a joint's end", row PF3438): each face's
    // side band's strip past its stretch toward each end of the edge, where proved outside
    // that face, is taken out of every ask. Decided from the bands and the faces' trims
    // before anything is asked.
    // perf: up to (PAST_HALVINGS + 1) widths of up to 2 * PAST_HALVINGS + 2 cell side
    // tests each along each side band's strip past its stretch, on slow joints only, and
    // the asks cut by the nested boxes taken.
    let outside = [(a, ia_box, 0), (b, ib_box, 1)]
        .map(|(f, bx, k)| past_joint_ends(body, &bands, slow_edges, f, bx, k));
    if outside.iter().any(|o| !o.is_empty()) {
        let [out_a, out_b] = &outside;
        // Each band's boxes cut the rest across the band's side (`corner::less_along`).
        let less = |bx: Extent2d, out: &[(usize, Vec<Extent2d>)]| {
            out.iter().fold(vec![bx], |parts, (axis, boxes)| {
                parts
                    .into_iter()
                    .flat_map(|p| corner::less_along(p, boxes, *axis))
                    .collect()
            })
        };
        let (cut_a, cut_b) = (|x| less(x, out_a), |y| less(y, out_b));
        asked.cut([&cut_a, &cut_b]);
    }
    // A face vanishing at a vertex the pair shares, beside one of its supports (module
    // doc of `corner`, "A face vanishing at the vertex", row PF5286): its run from the
    // vertex proved within the allowance of its supports on its own net
    // (`corner::vanishing_run`) is the faces' touch there, recorded, and taken out of
    // every ask on that face, so the intersector does not meet the faces lying one within
    // the allowance there.
    // perf: a few control-point hulls of the net per piece of the run, only for a pair
    // with a face vanishing at a shared vertex.
    if !refused_at_once {
        for (k, (f, g, s)) in [(a, b, sa), (b, a, sb)].into_iter().enumerate() {
            for (vertex, hole) in corner::vanishing_run(body, f, g, s, allowed, budget, stop) {
                let touch = VanishingTouch {
                    a: ia,
                    b: ib,
                    vertex,
                };
                // recorded only where the run takes something out of an ask
                if !asked.any_on(k, |cut| corner::less(cut, hole) != [cut]) {
                    continue;
                }
                if !out.touches.contains(&touch) {
                    out.touches.push(touch);
                }
                let whole = |bx: Extent2d| vec![bx];
                let less = |bx: Extent2d| corner::less(bx, hole);
                let cut: [&dyn Fn(Extent2d) -> Vec<Extent2d>; 2] = if k == 0 {
                    [&less, &whole]
                } else {
                    [&whole, &less]
                };
                asked.cut(cut);
            }
        }
    }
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
        trims: banded_trims,
    })
}
