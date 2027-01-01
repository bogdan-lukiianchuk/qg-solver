//! S_C and S_D of gravitons and ghosts at p = 0 by exact integrals (docs/formulas.md, 2.2 and 2.3), gauge tr h = 0, s = 0: c = 1/2.
use crate::{func::*, sum::*};
const Q: f64 = std::f64::consts::PI * std::f64::consts::PI;
/// S_C(0) and S_D(0) as a whole, together with matter 4, 12, 24 without eta (4 and 292) and the term with eps D'(0). r - couplings x with whatever regulator is needed.
pub fn full(r: &Ready, x: &State) -> [f64; 2] { let o = origin(r, x); let e = r.eps() * x.d.jet(&var(0.))[1]; [4. + o[0] + 192. * Q * e, 292. + o[1] + 1920. * Q * e] }
/// Lines and vertices of general form: the formulas do not know what the denominators and rates are made of, as long as they are functions of -nabla^2 of the same mode. Everything that is not in the action w R + C R^2 + D Weyl^2 (mass, difference of w_T and w_S, regulator c e^{-z^2}) goes into A.
pub struct Lines<'a> { /** w in the vertices with curvature */ pub w: f64, /** C(0), D(0) and D'(0) */ pub at0: [f64; 3], /** A_T, A_S, Y_T, Y_S at z; Y dies out towards z = 6.25 */ pub four: &'a dyn Fn(f64) -> [f64; 4], /** C and D with two derivatives */ pub three: &'a dyn Fn(f64) -> [[f64; 3]; 2] }
/// S_C(0) and S_D(0) of gravitons and ghosts with such lines, with eps D'(0), without matter.
pub fn general(l: &Lines) -> [f64; 2] { let o = origin_by(l); let g = gauss(24); let eps = -(0..50).flat_map(|i| g.iter().map(move |(t, u)| (0.125 * (i as f64 + 0.5 * (t + 1.)), 0.0625 * u))).map(|(z, q)| { let [at, as_, yt, ys] = (l.four)(z); q * z * z * (5. / 3. * yt / (at * at) + ys / (12. * as_ * as_)) }).sum::<f64>() / (32. * Q); [o[0] + 192. * Q * eps * l.at0[2], o[1] + 1920. * Q * eps * l.at0[2]] }
/// The same without matter and without eps D'(0).
fn origin(r: &Ready, x: &State) -> [f64; 2] { origin_by(&Lines { w: x.w, at0: [x.c.at(0.), x.d.at(0.), 0.], four: &|z| { let (_, _, at, as_, yt, ys) = r.four(z); [at, as_, yt, ys] }, three: &|z| r.three(z) }) }
fn origin_by(l: &Lines) -> [f64; 2] { let c = 0.5; let w = l.w; let [c0, dd0, _] = l.at0; let (four, three) = (l.four, l.three); let g = gauss(24); let e: Vec<f64> = (0..=60).map(|i| 6.25 * (i as f64 / 60.).powi(2)).collect();
    let (mut sc, mut l, mut ld, mut q, mut sd, mut l1, mut qd) = (0., 0., 0., 0., 0., 0., 0.);
    for e in e.windows(2) { for (t, u) in &g { let z = e[0] + (e[1] - e[0]) * (t + 1.) / 2.; let k = 0.5 * u * (e[1] - e[0]) / 2.; let [at, as_, yt, ys] = four(z); let (g, h) = (1. / at, 1. / as_); let (t, s) = (g * g * yt, h * h * ys); let [jc, jd] = three(z); let ga = [0, 1, 2].map(|n| z.powi(n as i32 + 1) * jc[n]); let d = [0, 1, 2].map(|n| z.powi(n as i32 + 1) * jd[n]);
        q += k * z.powi(3) * (90. * t * g + 4.5 * s * h);
        l += k * (t * g * z * z * ((120. - 180. * c) * w + 60. * d[0]) + 27. * z * s + s * h * z * z * ((18. * c - 3.) * w + 27. * ga[0] - 1.5 * d[0] + 18. * ga[1] + 3. * d[1]));
        ld += k * (-10. / 3. * z * t + t * g * z * z * ((20. - 80. / 3. * c) * w + 40. / 3. * d[0]) + 13. / 3. * z * s + s * h * z * z * ((11. / 3. * c - 1.) * w + 2. * ga[0] - 0.5 * d[0] + 2. * ga[1] + d[1] / 3.));
        let ex = (10. / 9. - 20. / 9. * c + 10. / 9. * c * c) * w * w + (-10. / 3. + 10. / 3. * c) * w * ga[0] + (-10. / 9. + 10. / 9. * c) * w * d[1] + 2.5 * ga[0] * ga[0] + 5. / 3. * ga[0] * d[1] + 5. / 18. * d[1] * d[1];
        sc += k * (t * ((20. - 140. / 9. * c) * w + 10. / 3. * ga[0] + 80. / 3. * d[0] - 80. / 9. * d[1] - 40. / 9. * d[2]) + z * t * g * ((40. - 120. * c + 890. / 9. * c * c) * w * w + (40. - 380. / 9. * c) * w * d[0] + 170. / 9. * d[0] * d[0])
            + s * ((-22. / 3. + 30. * c) * w + 64. * ga[0] + 218. / 3. * ga[1] + 40. / 3. * ga[2] - 13. / 3. * d[0] + 107. / 9. * d[1] + 16. / 9. * d[2])
            + z * s * h * ((1. - 22. / 3. * c + 170. / 9. * c * c) * w * w + (-4. + 142. / 3. * c) * w * ga[0] + (-4. + 100. / 3. * c) * w * ga[1] + (1. - 11. / 3. * c) * w * d[0] + (-2. / 3. + 50. / 9. * c) * w * d[1] + 53. * ga[0] * ga[0] + 64. * ga[0] * ga[1] - 2. * ga[0] * d[0] + 32. / 3. * ga[0] * d[1] + 20. * ga[1] * ga[1] - 2. * ga[1] * d[0] + 20. / 3. * ga[1] * d[1] + 0.25 * d[0] * d[0] - d[0] * d[1] / 3. + 5. / 9. * d[1] * d[1])
            + z * (t * h + s * g) * ex);
        let ey = (100. / 9. - 200. / 9. * c + 100. / 9. * c * c) * w * w + (-100. / 3. + 100. / 3. * c) * w * ga[0] + (-100. / 9. + 100. / 9. * c) * w * d[1] + 25. * ga[0] * ga[0] + 50. / 3. * ga[0] * d[1] + 95. / 18. * d[1] * d[1];
        sd += k * (t * ((65. + 1300. / 9. * c) * w + 100. / 3. * ga[0] + 935. / 3. * d[0] - 800. / 9. * d[1] - 1385. / 18. * d[2]) + z * t * g * ((17.5 + 800. / 9. * c * c) * w * w + (70. + 1600. / 9. * c) * w * d[0] + 1430. / 9. * d[0] * d[0])
            + s * (-100. / 3. * w + 10. * ga[0] + 110. / 3. * ga[1] + 40. / 3. * ga[2] + 5. / 3. * d[0] + 35. / 9. * d[1] - 85. / 18. * d[2])
            + z * s * h * ((5. - 40. / 3. * c + 80. / 9. * c * c) * w * w + (50. - 200. / 3. * c) * w * ga[0] + (20. - 80. / 3. * c) * w * ga[1] + (5. - 20. / 3. * c) * w * d[0] + (10. / 3. - 40. / 9. * c) * w * d[1] + 125. * ga[0] * ga[0] + 100. * ga[0] * ga[1] + 25. * ga[0] * d[0] + 50. / 3. * ga[0] * d[1] + 20. * ga[1] * ga[1] + 10. * ga[1] * d[0] + 20. / 3. * ga[1] * d[1] + 1.25 * d[0] * d[0] + 5. / 3. * d[0] * d[1] + 5. / 9. * d[1] * d[1])
            + z * (t * h + s * g) * ey);
        l1 += k * (-100. / 3. * z * t + z * z * t * g * (100. / 3. * c * w + 100. / 3. * d[0]) - 5. / 3. * z * s + z * z * s * h * ((-5. + 20. / 3. * c) * w - 25. * ga[0] - 10. * ga[1] - 2.5 * d[0] - 5. / 3. * d[1]));
        qd += k * (25. * z.powi(3) * t * g + 1.25 * z.powi(3) * s * h); } }
    let [at, as_, yt, ys] = four(0.); let (a, b) = (yt / at, ys / as_); let l = l + 2. * (c0 + dd0 / 6.) * q; let ld = ld + (c0 / 3. + dd0 / 9.) * q;
    [sc - 155. / 6. * a + 209. / 18. * b - 8. + l * c0 + ld * dd0 - q * (c0 * c0 + c0 * dd0 / 3. + dd0 * dd0 / 18.), sd - 145. / 3. * a - 511. / 18. * b + 16. + l1 * dd0 + qd * dd0 * dd0] }
#[cfg(test)]
mod tests {
    use super::*;
    /// general with the lines of the previous regulator is the same as full without matter; full is as before the general form (recorded numbers): both go through origin_by, and corruption of it itself is seen only by the reference.
    #[test]
    fn same_lines() { let f = |c: f64, d: f64| Fun { c, pole: vec![(0.5, d)], l: 8., h: 0.05, ..Default::default() }; let x = State { s: 0., m: 0.03, w: 0.05, c: f(-0.02, -0.05), d: f(0.05, 0.3), reg: 1. }; let r = x.ready(-4e-9, 60.); let o = full(&r, &x); let g = general(&Lines { w: x.w, at0: [x.c.at(0.), x.d.at(0.), x.d.jet(&var(0.))[1]], four: &|z| { let (_, _, a, b, c, d) = r.four(z); [a, b, c, d] }, three: &|z| r.three(z) }); println!("{o:?} {g:?}"); for (o, e) in o.iter().zip([1.1303935242688e2, 2.3958248978669e3]) { assert!((o / e - 1.).abs() < 1e-11); } for (o, (g, m)) in o.iter().zip(g.iter().zip([4., 292.])) { assert!((o - m - g).abs() < 1e-8 * (1. + o.abs()) && g.abs() > 1.); } }
    /// Lines with a mass, different w_T and w_S and the regulator c e^{-z^2} (as in the solutions of rs/fluct) - against the direct sums sum::Table, where the vertices are taken from the general expression of the action: their values at small p continue into the formula, the pole 1/p^2 is removed by a fit.
    #[test]
    #[ignore = "17 s, 60 s of CPU time; run after an edit of zero.rs and the Ready series (--include-ignored)"]
    fn own_lines() {
        let (m, wt, ws, cut, eta) = (0.03, -0.029, -0.021, [0.041, -0.08], -0.25); let f = |c: f64, d: f64| Fun { c, pole: vec![(0.5, d)], l: 8., h: 0.05, ..Default::default() }; let x = State { s: 0., m, w: wt, c: f(0.02, 0.05), d: f(0.05, 0.3), reg: 1. };
        let extra = |i: usize| move |z: f64| { let v = var(z); let g = mulk(&exp(&mulk(&mul(&v, &v), -1.)), 0.5 * cut[i]); (add(&g, &mulk(&v, [0., 0.25 * (wt - ws)][i])), add(&mulk(&g, 4. - eta), &mulk(&mul(&v, &der(&g)), -2.))) };
        // the added term (w_T - w_S) z / 4 exists only up to z = TOP: loops at small p do not go farther - the rate is zero there
        let make = |ib: f64| { let mut r = x.ready(ib, 60.); r.rho = [0, 1].map(|i| Series::new(&Fun::constant(0.), TOP + 1., 1., |z| extra(i)(z).0)); r.y = [0, 1].map(|i| Series::new(&Fun::constant(0.), TOP + 1., 1., |z| extra(i)(z).1)); r }; let r = make(0.);
        let want = general(&Lines { w: wt, at0: [x.c.at(0.), x.d.at(0.), x.d.jet(&var(0.))[1]], four: &|z| { let (_, _, a, b, c, d) = r.four(z); [a, b, c, d] }, three: &|z| r.three(z) }); println!("exact {want:?}");
        // on grid 1 and with smaller p the discrepancy is 0.4 and 0.6; 0.8 is the same sum to 0.5, but twice faster
        let mf = make(-4e-9).mf(); let ps = [0.2, 0.25, 0.3, 0.36, 0.43]; for (k, wave, pole, tol) in [(0, 1, -2., 2.), (1, 0, 10., 4.)] { let s = ps.iter().map(|p| Table::new(*p, wave, 0., 0.8, 4).parts(&r, 4).iter().sum::<f64>() + pole * mf / (p * p)).collect(); let near = |z: f64| vec![1., z, z * z.ln(), z * z, z * z * z.ln()]; let got = solve(ps.iter().map(|p| near(p * p)).collect(), s)[0]; println!("{k}: from sums {got}, exact {}", want[k]); assert!((got - want[k]).abs() < tol); }
    }
}
