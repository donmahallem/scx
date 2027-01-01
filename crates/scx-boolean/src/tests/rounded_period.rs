// Written for solidcorex. Apache-2.0.
//! A wall on a net closed round the z axis whose knots start so far out that the first and the period,
//! rounded, end a whole quarter of the turn before the last knot. A face over that quarter is cut
//! there as on knots from 0 to 1.

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_testkit::bodies::made::block;
use scx_testkit::bodies::{ROUNDED_SHORT, quarter_arcs, round_net, round_sheet};

use super::{pt, run};
use crate::faceface::face_face;
use crate::geom::Operands;

/// `[x, y]` turned by `quarter` quarters about the origin.
fn turned([x, y]: [f64; 2], quarter: usize) -> [f64; 2] {
    (0..quarter).fold([x, y], |[x, y], _| [-y, x])
}

/// The lengths of what `wall` and `tool` are cut in, end to end.
fn cuts(wall: &Brep, tool: &Brep) -> Vec<f64> {
    let mut met = run(wall, tool).unwrap();
    let ops = Operands { a: wall, b: tool };
    let got = face_face(ops, &mut met, &mut Budget::unlimited(), &Stop::new()).unwrap();
    got.sections
        .iter()
        .map(|s| s.curve.point(s.t.min()).distance(s.curve.point(s.t.max())))
        .collect()
}

/// A wall 6 high that is no cylinder, its last quarter bulged, and a block whose corner edge stands
/// inside it: two of the block's sides cut that quarter in an upright line each, whichever way the net
/// runs, wherever it starts, and however far out its knots do.
#[test]
fn a_wall_is_cut_past_its_rounded_period() {
    let doc = Document::default();
    for quarter in 0..4 {
        let mut ring = quarter_arcs(5.0, 0);
        ring[7][0] = 6.0;
        let rows = [2.0, 8.0].map(|z| {
            ring.map(|p| {
                let [x, y] = turned(p, quarter);
                [x, y, z]
            })
        });
        let [x, y] = turned([1.0, 3.0], quarter);
        let [along, up] = turned([1.0, 0.0], quarter);
        let frame = Frame::new(pt([x, y, -5.0]), Vec3::Z, Vec3::new(along, up, 0.0)).unwrap();
        let tool = block(&frame, [20.0; 3].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        for axis in [ParamAxis::U, ParamAxis::V] {
            for corners in [[0.0, 0.25, 0.5, 0.75, 1.0], ROUNDED_SHORT] {
                let net = round_net(axis, corners, &rows).unwrap();
                for from in [2, 3] {
                    let over = [corners[from], corners[4]];
                    let (wall, _) = round_sheet(&net, axis, over, &doc).unwrap();
                    let what = format!("{axis:?} {corners:?} from {quarter}, over {over:?}");
                    for got in [cuts(&wall, &tool), cuts(&tool, &wall)] {
                        assert_eq!(got.len(), 2, "{what}: {got:?}");
                        assert!(
                            got.iter().all(|l| (l - 6.0).abs() < 1e-4),
                            "{what}: {got:?}"
                        );
                    }
                }
            }
        }
    }
}
