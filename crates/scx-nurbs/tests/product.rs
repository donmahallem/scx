// Written for solidcorex. Apache-2.0.
//! Products of a function and a curve, and derivative curves (the pin's `funcs_adv`): each
//! evaluates as the product or the derivative it stands for, with the pin's degree, knots
//! and refusals.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

fn func(values: &[f64], p: usize, knots: &[f64]) -> NurbsCurve<1> {
    let kv = KnotVector::new(p, knots.to_vec()).unwrap();
    NurbsCurve::new(kv, values.iter().map(|&v| [v]).collect(), None).unwrap()
}

fn at1(f: &NurbsCurve<1>, u: f64) -> f64 {
    f.point(u, Approach::Below).unwrap()[0]
}

/// The pin's `deriv_matches_evaluator`.
#[test]
fn derivative_curves_match_the_evaluator() {
    let f = func(
        &[1.0, -2.0, 3.0, 0.5, 4.0],
        3,
        &[0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0],
    );
    let d1 = f.derivative_curve(1).unwrap();
    let d2 = f.derivative_curve(2).unwrap();
    assert_eq!(d1.degree(), 2);
    assert_eq!(d1.knots(), &[0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0]);
    for k in 0..=10 {
        let u = f64::from(k) / 10.0;
        let ds = f.derivs::<3>(u, Approach::Below).unwrap();
        assert!((ds[1][0] - at1(&d1, u)).abs() < 1e-9);
        assert!((ds[2][0] - at1(&d2, u)).abs() < 1e-9);
    }
    // Degree 0 has no curve here (the pin returns the constant function).
    assert_eq!(
        f.derivative_curve(3),
        Err(NurbsError::DerivativeOrder { order: 3, max: 2 })
    );
    assert_eq!(f.derivative_curve(0).unwrap(), f);
}

/// A derivative that would jump at a C0 knot is refused, as is a rational curve's.
#[test]
fn derivative_curves_refuse_jumps_and_weights() {
    let c0 = func(
        &[0.0, 1.0, 0.0, 2.0, 1.0],
        2,
        &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
    );
    assert_eq!(
        c0.derivative_curve(1),
        Err(NurbsError::DerivativeOrder { order: 1, max: 0 })
    );
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let arc = NurbsCurve::new(
        kv,
        vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        Some(vec![1.0, 0.5_f64.sqrt(), 1.0]),
    )
    .unwrap();
    assert_eq!(arc.derivative_curve(1), Err(NurbsError::Rational));
}

/// The pin's `product_of_functions_evaluates_to_product`.
#[test]
fn a_product_of_functions_evaluates_to_the_product() {
    let f = func(
        &[1.0, -2.0, 3.0, 0.5],
        2,
        &[0.0, 0.0, 0.0, 0.3, 1.0, 1.0, 1.0],
    );
    let g = func(
        &[2.0, 1.0, -1.0, 0.25, 3.0],
        3,
        &[0.0, 0.0, 0.0, 0.0, 0.6, 1.0, 1.0, 1.0, 1.0],
    );
    let h = g.times(&f).unwrap();
    assert_eq!(h.degree(), 5);
    // Each knot at the multiplicity the product keeps: max(q + m_f, p + m_g).
    assert_eq!(h.knot_vector().multiplicity(0.3), 4);
    assert_eq!(h.knot_vector().multiplicity(0.6), 3);
    for k in 0..=20 {
        let u = f64::from(k) / 20.0;
        assert!(
            (at1(&f, u) * at1(&g, u) - at1(&h, u)).abs() < 1e-10,
            "u={u}"
        );
    }
}

/// Shared knots of several multiplicities, and a knot each factor has once.
#[test]
fn a_product_over_shared_and_repeated_knots_evaluates_to_the_product() {
    let f = func(
        &[1.0, 2.0, -1.0, 0.5, 2.0, 1.0],
        3,
        &[0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 1.0, 1.0, 1.0, 1.0],
    );
    let g = func(
        &[0.5, -1.0, 2.0, 1.0, 3.0, -2.0],
        2,
        &[0.0, 0.0, 0.0, 0.25, 0.25, 0.75, 1.0, 1.0, 1.0],
    );
    let h = g.times(&f).unwrap();
    assert_eq!(h.degree(), 5);
    assert_eq!(h.knot_vector().multiplicity(0.25), 5);
    assert_eq!(h.knot_vector().multiplicity(0.5), 3);
    assert_eq!(h.knot_vector().multiplicity(0.75), 4);
    for k in 0..=40 {
        let u = f64::from(k) / 40.0;
        assert!(
            (at1(&f, u) * at1(&g, u) - at1(&h, u)).abs() < 1e-10,
            "u={u}"
        );
    }
}

/// The pin's `product_rescales_shorter_range`: the product is over the longer domain, and
/// here neither input changes.
#[test]
fn a_product_is_over_the_longer_domain() {
    let f = func(&[1.0, 2.0, 0.0], 2, &[0.0, 0.0, 0.0, 2.0, 2.0, 2.0]);
    let g = func(&[1.0, 3.0], 1, &[0.0, 0.0, 1.0, 1.0]);
    let h = g.times(&f).unwrap();
    assert_eq!(g.knots(), &[0.0, 0.0, 1.0, 1.0]);
    assert_eq!(h.knots().first(), Some(&0.0));
    assert_eq!(h.knots().last(), Some(&2.0));
    for k in 0..=8 {
        let u = f64::from(k) / 4.0;
        assert!((at1(&f, u) * at1(&g, u / 2.0) - at1(&h, u)).abs() < 1e-12);
    }
}

/// The pin's `product_degree_limit`, at scx's cap.
#[test]
fn a_product_past_the_degree_cap_is_refused() {
    let k: Vec<f64> = [vec![0.0; 17], vec![1.0; 17]].concat();
    let f = func(&[1.0; 17], 16, &k);
    assert_eq!(
        f.times(&f),
        Err(NurbsError::Degree {
            degree: 32,
            max: 31
        })
    );
}

/// The pin's `product_with_curve`: `times` keeps the weights' function (raised), so the
/// points are `f C`; `reweighted` multiplies the weights by `f`, so the points stay.
#[test]
fn a_product_with_a_rational_curve() {
    let f = func(&[1.0, 2.0, 0.5], 2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let weights = [1.0, 2.0, 1.0, 1.0];
    let c = NurbsCurve::new(
        kv.clone(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 1.0],
            [3.0, 0.0, 1.0],
            [4.0, 1.0, 0.0],
        ],
        Some(weights.to_vec()),
    )
    .unwrap();
    let h = c.times(&f).unwrap();
    let h4 = c.reweighted(&f).unwrap();
    assert_eq!(h.degree(), 4);
    assert_eq!(h.knots(), h4.knots());
    let w = NurbsCurve::new(kv, weights.iter().map(|&w| [w]).collect(), None).unwrap();
    let wf = w.times(&f).unwrap();
    for (a, b) in h4.weights().unwrap().iter().zip(wf.points()) {
        assert!((a - b[0]).abs() < 1e-12);
    }
    for k in 0..=20 {
        let u = f64::from(k) / 20.0;
        let (s, p) = (at1(&f, u), c.point(u, Approach::Below).unwrap());
        let (q, q4) = (
            h.point(u, Approach::Below).unwrap(),
            h4.point(u, Approach::Below).unwrap(),
        );
        for i in 0..3 {
            assert!((s * p[i] - q[i]).abs() < 1e-12, "u={u}");
            assert!((p[i] - q4[i]).abs() < 1e-12, "u={u}");
        }
    }
}

/// A curve of degree `p` on `[0, 2]` with the simple interior knots `inner`, its coefficients
/// and weights (positive) from a fixed sequence.
fn wavy<const D: usize>(p: usize, inner: &[f64], weights: bool) -> NurbsCurve<D> {
    let knots = [&vec![0.0; p + 1], inner, &vec![2.0; p + 1]].concat();
    let kv = KnotVector::new(p, knots).unwrap();
    let n = kv.point_count();
    let at = |i: usize| (i * 7919 % 97) as f64 / 97.0;
    let points = (0..n)
        .map(|i| core::array::from_fn(|k| 1.0 + at(3 * i + k + 1)))
        .collect();
    let weights = weights.then(|| (0..n).map(|i| 0.5 + at(5 * i + 2)).collect());
    NurbsCurve::new(kv, points, weights).unwrap()
}

/// A span far shorter than its neighbours, in both factors or in one of them: the products and
/// the sums built of them are the curves' own at every parameter. Solved to a fixed middle, the
/// removal of the knots was up to `1e21` off on such curves.
#[test]
fn a_product_across_a_very_short_span_evaluates_to_the_product() {
    for (p, q) in [(3, 3), (5, 5), (3, 7), (7, 3), (7, 7), (9, 9)] {
        for ratio in [1e-3, 1e-6, 1e-9, 1e-12] {
            let all = [0.5, 0.5 + 0.5 * ratio, 1.25];
            for (fi, ci) in [
                (&all[..], &all[..]),
                (&all[..], &[][..]),
                (&[][..], &all[..]),
                (&all[..1], &all[1..]),
            ] {
                let f = wavy::<1>(p, fi, false);
                let (plain, c) = (wavy::<2>(q, ci, false), wavy::<2>(q, ci, true));
                let other = wavy::<2>(p, fi, true);
                let products = [plain.times(&f), c.times(&f), c.reweighted(&f)];
                let [fp, fc, same] = products.map(Result::unwrap);
                let (sum, less) = (other.sum(&c).unwrap(), other.difference(&c).unwrap());
                let steps = |a: f64, b: f64| (0..=8).map(move |k| a + (b - a) * f64::from(k) / 8.0);
                for u in [
                    (0.0, all[0]),
                    (all[0], all[1]),
                    (all[1], all[2]),
                    (all[2], 2.0),
                ]
                .into_iter()
                .flat_map(|(a, b)| steps(a, b))
                {
                    let at = |c: &NurbsCurve<2>| c.point(u, Approach::Below).unwrap();
                    let (s, a, b, o) = (at1(&f, u), at(&plain), at(&c), at(&other));
                    for i in 0..2 {
                        for (got, want) in [
                            (at(&fp)[i], s * a[i]),
                            (at(&fc)[i], s * b[i]),
                            (at(&same)[i], b[i]),
                            (at(&sum)[i], o[i] + b[i]),
                            (at(&less)[i], o[i] - b[i]),
                        ] {
                            let off = (got - want).abs();
                            assert!(off < 1e-13, "{p} by {q}, {ratio:e}, u={u}: {off:e}");
                        }
                    }
                }
            }
        }
    }
}

/// At a high degree with many even knots no removal keeps the product: it is refused by name
/// (it was up to `1e4` off), and answered where the other factor has the knots.
#[test]
fn a_product_whose_rounding_has_no_bound_is_refused() {
    let even: Vec<f64> = (1..16).map(|i| f64::from(i) / 8.0).collect();
    let (high, low) = (wavy::<1>(26, &even, false), wavy::<1>(5, &[], false));
    assert_eq!(low.times(&high), Err(NurbsError::Unstable));
    assert_eq!(high.times(&low), Err(NurbsError::Unstable));
    let (high, low) = (wavy::<1>(26, &[], false), wavy::<1>(5, &even, false));
    let h = low.times(&high).unwrap();
    for k in 0..=40 {
        let u = f64::from(k) / 20.0;
        assert!((at1(&h, u) - at1(&low, u) * at1(&high, u)).abs() < 1e-13);
    }
}

/// A rational factor and unclamped knots are refused.
#[test]
fn a_product_refuses_a_rational_factor_and_unclamped_knots() {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let r = NurbsCurve::new(kv, vec![[1.0], [2.0]], Some(vec![1.0, 2.0])).unwrap();
    let f = func(&[1.0, 2.0], 1, &[0.0, 0.0, 1.0, 1.0]);
    assert_eq!(f.times(&r), Err(NurbsError::Rational));
    let open = func(&[1.0, 2.0, 3.0], 1, &[0.0, 1.0, 2.0, 3.0, 4.0]);
    assert_eq!(f.times(&open), Err(NurbsError::Unclamped));
    assert_eq!(open.times(&f), Err(NurbsError::Unclamped));
}

const GOLDEN: &str = include_str!("data/funcs_adv_products.txt");

/// `-f64::MAX`: the pin's weight of a polynomial curve's point.
const NO_WEIGHT: f64 = -f64::MAX;

fn numbers(s: &str) -> Vec<f64> {
    s.split_whitespace().map(|x| x.parse().unwrap()).collect()
}

/// Whether `a` and `b` agree to `tol` of `scale`.
fn near(a: f64, b: f64, scale: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * scale.max(1.0)
}

/// The pin's golden products (SMLib's answers, recorded at the pin): where the knots come
/// out as the pin's, every coefficient agrees; where they do not (the pin merges knots
/// within `1e-12`, here they stay two), the products agree as functions.
#[test]
fn products_agree_with_the_pins_goldens() {
    let (mut same_knots, mut cases) = (0, 0);
    for line in GOLDEN.lines().filter(|l| !l.starts_with('#')) {
        let parts: Vec<&str> = line.split(" | ").collect();
        let (name, kind) = parts[0].split_once(' ').unwrap();
        let fp: usize = parts[1].parse().unwrap();
        let f = func(&numbers(parts[3]), fp, &numbers(parts[2]));
        let gp: usize = parts[4].parse().unwrap();
        let (gu, gc, hu, hc) = (
            numbers(parts[5]),
            numbers(parts[6]),
            numbers(parts[7]),
            numbers(parts[8]),
        );
        let scale = hc
            .iter()
            .filter(|x| x.abs() < f64::MAX)
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        cases += 1;
        if kind == "func" {
            let g = func(&gc, gp, &gu);
            let h = g.times(&f).unwrap();
            if h.knots() == hu.as_slice() {
                same_knots += 1;
                for (a, b) in h.points().iter().zip(&hc) {
                    assert!(near(a[0], *b, scale, 1e-12), "{name}: {a:?} {b}");
                }
            } else {
                let pin = func(&hc, fp + gp, &hu);
                for k in 0..=16 {
                    let u = hu[0] + (hu[hu.len() - 1] - hu[0]) * f64::from(k) / 16.0;
                    assert!(near(at1(&h, u), at1(&pin, u), scale, 1e-9), "{name} at {u}");
                }
            }
            continue;
        }
        let points: Vec<[f64; 3]> = gc.chunks(4).map(|c| [c[0], c[1], c[2]]).collect();
        let weights: Vec<f64> = gc.chunks(4).map(|c| c[3]).collect();
        let kv = KnotVector::new(gp, gu.clone()).unwrap();
        let rational = weights[0] != NO_WEIGHT;
        // The pin's points are homogeneous: `(w P, w)`.
        let g = if rational {
            NurbsCurve::from_homogeneous(kv, points, weights).unwrap()
        } else {
            NurbsCurve::new(kv, points, None).unwrap()
        };
        // A polynomial curve has no weight for the pin's 4D product to scale: both of its
        // products are `f C` there. The generated cases do not say which product they ran.
        let answers: Vec<NurbsCurve<3>> = match (kind, rational) {
            (_, false) | ("crv", true) => vec![g.times(&f).unwrap()],
            ("crv4d", true) => vec![g.reweighted(&f).unwrap()],
            // A negative `f` makes a weight negative: only `times` answers then.
            _ => [g.times(&f), g.reweighted(&f)]
                .into_iter()
                .filter_map(Result::ok)
                .collect(),
        };
        let agrees = |h: &NurbsCurve<3>| {
            if h.knots() != hu.as_slice() {
                return false;
            }
            let ours: Vec<f64> = match (h.weighted_points(), h.weights()) {
                (Some(p), Some(w)) => p
                    .iter()
                    .zip(w)
                    .flat_map(|(p, &w)| [p[0], p[1], p[2], w])
                    .collect(),
                _ => h
                    .points()
                    .iter()
                    .flat_map(|p| [p[0], p[1], p[2], NO_WEIGHT])
                    .collect(),
            };
            ours.len() == hc.len()
                && ours
                    .iter()
                    .zip(&hc)
                    .all(|(a, b)| a == b || near(*a, *b, scale, 1e-12))
        };
        assert!(answers.iter().any(agrees), "{name}");
        same_knots += 1;
    }
    assert!(cases > 50, "{cases}");
    assert!(same_knots * 10 >= cases * 9, "{same_knots} of {cases}");
}

fn cubic() -> NurbsCurve<3> {
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsCurve::new(
        kv,
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [3.0, 2.0, 1.0],
            [4.0, 0.0, 1.0],
            [6.0, -1.0, 0.0],
        ],
        None,
    )
    .unwrap()
}

fn quarter_circle() -> NurbsCurve<3> {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsCurve::new(
        kv,
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap()
}

fn at3(c: &NurbsCurve<3>, u: f64) -> [f64; 3] {
    c.point(u, Approach::Below).unwrap()
}

fn close3(a: [f64; 3], b: [f64; 3], tol: f64) -> bool {
    a.iter().zip(&b).all(|(x, y)| (x - y).abs() < tol)
}

/// The pin's `sum_and_difference` (crv_adv p2): polynomial curves and a rational one.
#[test]
fn sums_and_differences_evaluate_to_the_sum() {
    let a = cubic();
    let kv = a.knot_vector().clone();
    let b = NurbsCurve::new(
        kv,
        a.points().iter().map(|p| p.map(|x| 2.0 * x)).collect(),
        None,
    )
    .unwrap();
    let s = a.sum(&b).unwrap();
    let d = a.difference(&b).unwrap();
    for k in 0..=5 {
        let u = f64::from(k) / 5.0;
        let (pa, pb) = (at3(&a, u), at3(&b, u));
        assert!(close3(
            at3(&s, u),
            [pa[0] + pb[0], pa[1] + pb[1], pa[2] + pb[2]],
            1e-12
        ));
        assert!(close3(
            at3(&d, u),
            [pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2]],
            1e-12
        ));
    }
    let q = quarter_circle();
    let r = q.sum(&q).unwrap();
    let (p, c) = (at3(&r, 0.3), at3(&q, 0.3));
    assert!((p[0] - 2.0 * c[0]).abs() < 1e-12 && (p[1] - 2.0 * c[1]).abs() < 1e-12);
}

/// Curves of other degrees, knots and domains, one rational: the sum is over the longer
/// domain, the other curve's parameter mapped onto it.
#[test]
fn a_sum_of_unlike_curves_is_over_the_longer_domain() {
    let a = cubic();
    let q = quarter_circle();
    let long = {
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.5, 3.0, 3.0, 3.0]).unwrap();
        NurbsCurve::new(
            kv,
            vec![
                [0.0, 1.0, 2.0],
                [1.0, -1.0, 0.5],
                [2.0, 0.0, 1.0],
                [0.5, 2.0, -1.0],
            ],
            None,
        )
        .unwrap()
    };
    let s = a.sum(&long).unwrap();
    assert_eq!(s.degree(), 3);
    assert_eq!((s.domain().min(), s.domain().max()), (0.0, 3.0));
    let r = q.difference(&long).unwrap();
    assert!(r.is_rational());
    let t = long.sum(&q).unwrap();
    for k in 0..=12 {
        let u = 3.0 * f64::from(k) / 12.0;
        let (pa, pl, pq) = (at3(&a, u / 3.0), at3(&long, u), at3(&q, u / 3.0));
        assert!(close3(
            at3(&s, u),
            [pa[0] + pl[0], pa[1] + pl[1], pa[2] + pl[2]],
            1e-12
        ));
        assert!(close3(
            at3(&r, u),
            [pq[0] - pl[0], pq[1] - pl[1], pq[2] - pl[2]],
            1e-12
        ));
        assert!(close3(
            at3(&t, u),
            [pl[0] + pq[0], pl[1] + pq[1], pl[2] + pq[2]],
            1e-12
        ));
    }
}
