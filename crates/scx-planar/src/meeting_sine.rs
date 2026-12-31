// Written for solidcorex. Apache-2.0.
//! [`meeting_sine`]: how steeply a line through a point meets a straight segment. For example, an
//! app that ends a panel at a bend line sets the panel's edge back along itself by the distance
//! wanted square to the bend, divided by this sine.

use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::fmath;
use scx_num::line::nearest_on_segment_2d;
use scx_num::math::unit_2d;
use scx_num::vector2d::{Point2, Vec2};

/// The sine of the angle between `segment` and the line through `p` along `d`, where `p` lies on
/// `segment`: 1 where they meet squarely, above 0 and at most 1. The length and the sign of `d`
/// and the way `segment` runs make no difference.
///
/// `None` where they don't meet at an angle:
///
/// - `p` is farther than `tol` from the nearest point of `segment`, its ends included. `tol` is a
///   distance in millimetres and has no say in the angle. One below 0, or not a number, puts no
///   point on the segment.
/// - `d` runs along `segment`: the angle between them is at most the kernel's parallel angle,
///   [`PARALLEL_ANGLE_RAD`] (half a degree, a sine of 0.0087).
/// - `d` or `segment` has no length, or a number is not finite.
///
/// ```
/// use scx_num::vector2d::{Point2, Vec2};
/// use scx_planar::meeting_sine;
///
/// let bend = [Point2::new(1.0, 2.0), Point2::new(11.0, 2.0)];
/// let sine = meeting_sine(bend, Point2::new(3.0, 2.0), Vec2::new(3.0, 4.0), 1e-6);
/// assert!(sine.is_some_and(|s| (s - 0.8).abs() < 1e-15));
/// ```
#[must_use]
pub fn meeting_sine(segment: [Point2; 2], p: Point2, d: Vec2, tol: f64) -> Option<f64> {
    let [start, end] = segment;
    let [ax, ay] = unit_2d([end.x - start.x, end.y - start.y])?;
    let [dx, dy] = unit_2d([d.x, d.y])?;
    // false for a distance or a tolerance that is not a number
    let on = p.distance(nearest_on_segment_2d(p, start, end).0) <= tol;
    // the product of two unit vectors, rounded, may be a hair over 1
    let sine = (ax * dy - ay * dx).abs().min(1.0);
    (on && sine > fmath::sin(PARALLEL_ANGLE_RAD)).then_some(sine)
}

#[cfg(test)]
mod tests {
    use super::*;

    const TOL: f64 = 1e-6;

    /// The answer for the segment and for it turned round, for `d` and for `-d`, asserted the
    /// same, and with `d` of other lengths.
    fn sine(segment: [Point2; 2], p: Point2, d: Vec2) -> Option<f64> {
        let [a, b] = segment;
        let sine = meeting_sine(segment, p, d, TOL);
        for (segment, d) in [([b, a], d), ([a, b], -d), ([b, a], -d)] {
            assert_eq!(meeting_sine(segment, p, d, TOL), sine, "{segment:?} {d:?}");
        }
        for by in [1e-200, 0.3, 7.0, 1e200] {
            let long = meeting_sine(segment, p, d * by, TOL);
            assert_eq!(long.is_some(), sine.is_some(), "{by}");
            let (long, sine) = (long.unwrap_or(0.0), sine.unwrap_or(0.0));
            assert!((long - sine).abs() <= 1e-15, "{by}: {long} for {sine}");
        }
        sine
    }

    /// The table of #3482, as drawn and with everything turned by 30 degrees.
    #[test]
    fn a_line_meets_a_segment_at_its_angle() {
        let rows = [
            ([3.0, 2.0], [0.0, 1.0], Some(1.0)),
            ([3.0, 2.0], [0.6, 0.8], Some(0.8)),
            ([3.0, 2.0], [1.0, 0.0], None),
            ([3.0, 2.1], [0.0, 1.0], None),
            ([12.0, 2.0], [0.0, 1.0], None),
        ];
        for angle in [0.0, 30.0_f64.to_radians()] {
            let (s, c) = (fmath::sin(angle), fmath::cos(angle));
            let turned = |[x, y]: [f64; 2]| [c * x - s * y, s * x + c * y];
            let point = |p| Point2::from(turned(p));
            let segment = [point([1.0, 2.0]), point([11.0, 2.0])];
            for (p, d, want) in rows {
                let [x, y] = turned(d);
                let got = sine(segment, point(p), Vec2::new(x, y));
                assert_eq!(got.is_some(), want.is_some(), "{p:?} {d:?}: {got:?}");
                let (got, want) = (got.unwrap_or(0.0), want.unwrap_or(0.0));
                assert!((got - want).abs() <= 1e-15, "{p:?} {d:?}: {got}");
            }
        }
    }

    /// The tolerance is a distance, past the ends as beside the segment, whatever its length.
    #[test]
    fn the_tolerance_is_a_distance_from_the_segment() {
        for length in [1e-3, 10.0, 1e5] {
            let segment = [Point2::new(0.0, 0.0), Point2::new(length, 0.0)];
            for (off, on) in [(0.9 * TOL, true), (1.1 * TOL, false)] {
                for p in [
                    Point2::new(0.5 * length, off),
                    Point2::new(-off, 0.0),
                    Point2::new(length + off, 0.0),
                ] {
                    let got = sine(segment, p, Vec2::new(0.0, 1.0));
                    assert_eq!(got.is_some(), on, "{p:?} on {length}");
                }
            }
        }
    }

    /// Half a degree is the least angle, whatever the tolerance.
    #[test]
    fn a_direction_within_the_parallel_angle_runs_along() {
        let segment = [Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)];
        for (degrees, meets) in [
            (0.49_f64, false),
            (0.51, true),
            (179.49, true),
            (179.51, false),
        ] {
            let a = degrees.to_radians();
            let d = Vec2::new(fmath::cos(a), fmath::sin(a));
            let got = sine(segment, Point2::new(4.0, 0.0), d);
            assert_eq!(got.is_some(), meets, "{degrees}: {got:?}");
        }
    }

    #[test]
    fn what_has_no_direction_or_place_meets_nothing() {
        let (o, up) = (Point2::ORIGIN, Vec2::new(0.0, 1.0));
        let segment = [o, Point2::new(10.0, 0.0)];
        let nan = f64::NAN;
        for got in [
            meeting_sine(segment, o, Vec2::new(0.0, 0.0), TOL),
            meeting_sine([o, o], o, up, TOL),
            meeting_sine(segment, Point2::new(nan, 0.0), up, TOL),
            meeting_sine(segment, o, Vec2::new(nan, 1.0), TOL),
            meeting_sine([o, Point2::new(f64::INFINITY, 0.0)], o, up, TOL),
            meeting_sine(segment, o, up, nan),
            meeting_sine(segment, o, up, -1.0),
        ] {
            assert_eq!(got, None);
        }
    }
}
