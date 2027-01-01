// Written for solidcorex. Apache-2.0.
//! How the two faces of a pair are handed to the general intersector, and the asks (module doc of
//! [`cross`](crate::cross)).

use std::borrow::Cow;

use scx_brep::EdgeId;
use scx_surface::Surface;

use crate::cross::joints::Joints;
use crate::cross::meeting::Meeting;
use crate::cross::trace::banding::Banding;
use crate::cross::trace::nets::Nets;
use crate::cross::{Asked, Corner, corner, shares_unbanded_joint};

/// A pair about to be asked: what the steps before read of it, and the surfaces it is asked as.
pub(in crate::cross) struct Asking<'s, 'n, 'b> {
    pub(in crate::cross) meeting: &'s Meeting<'b>,
    pub(in crate::cross) joints: &'s Joints,
    pub(in crate::cross) nets: &'s Nets<'n>,
    pub(in crate::cross) banding: &'s Banding,
    /// The two surfaces as asked.
    pub(in crate::cross) surfaces: [&'s Surface; 2],
    /// The same two where the intersector may keep their cells.
    pub(in crate::cross) kept_as: Option<(&'n Surface, &'n Surface)>,
    /// The surfaces the corners' balls and holes are read on.
    pub(in crate::cross) charted: [&'s Surface; 2],
    /// Whether the first ask is refused before any work.
    pub(in crate::cross) refused_at_once: bool,
}

impl<'s, 'n, 'b: 'n> Asking<'s, 'n, 'b> {
    /// How the pair `meeting` is asked.
    pub(in crate::cross) fn of(
        meeting: &'s Meeting<'b>,
        joints: &'s Joints,
        nets: &'s Nets<'n>,
        banding: &'s Banding,
    ) -> Self {
        let &Meeting {
            body,
            a,
            b,
            ia,
            ib,
            zone,
            ..
        } = meeting;
        let slow_edges = &joints.slow_edges;
        let asked_on = nets;
        let (nets, [pad_a, pad_b]) = (&asked_on.surfaces, asked_on.pads);
        // A blend face is asked as its net, whose points it is (module doc, "Blend faces"),
        // except beside a slow parting whose bands are not proved: decided from the pair's
        // shared edges and their bands before anything is asked (PF1501, PF1579).
        // perf: a pair whose unbanded slow edges are all creased at an end was refused at once;
        // now its nets are asked (row PF6383)
        let banded = |e: EdgeId| banding.holds(e);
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
        // Each face is read at the corners as its
        // net where that net is exactly its points (a blend's, row `PF1653`), else as itself.
        let charted = [(a, &nets[0], pad_a), (b, &nets[1], pad_b)]
            .map(|(f, net, pad)| if pad == 0.0 { &**net } else { f.surface() });
        // A procedural surface asked as itself is refused at the first ask, before any work
        // (module doc, "Blend faces"): no hole would save an ask, so no ball is proved.
        let refused_at_once = [sa, sb].iter().any(|s| matches!(s, Surface::Procedural(_)));
        Self {
            meeting,
            joints,
            nets: asked_on,
            banding,
            surfaces: [sa, sb],
            kept_as,
            charted,
            refused_at_once,
        }
    }

    /// Whether both faces are collapsed to the corner `k`.
    ///
    /// A ball is proved there too (row `PF2850`, the pf87 dome's
    /// halves at their pole): the bands along the shared edges run to within a hair of
    /// the pole, and the asks between them meet there, where both faces lie within the
    /// allowance of each other all round.
    /// perf: one walk of each face's loop per shared-edge vertex, and a ball where both
    /// faces are collapsed there.
    pub(in crate::cross) fn poles(&self, k: &Corner) -> bool {
        let &Meeting { a, b, .. } = self.meeting;
        corner::collapsed_at(a, k.vertex) && corner::collapsed_at(b, k.vertex)
    }
}
