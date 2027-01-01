//! Matter loops inside graviton loops: at the scale k' = s k the graviton propagator is shifted by Delta_s, u = 1 - s^-4 from 0 to 1. The exchange and the condition on eta_h take u = 1; in <hh> a coupling of dimension d enters with weight s^d.
//! The shift is stored as a state [m, w_T, w_S, C.., D..]: in the same way it also enters the vertex couplings.
use crate::{solve::{Geom, X}, hh::Reg};
use gamma2::num::gl;
/// Node in u: the shift, its rate (also as a state) and the same on the loop rings, the weights L(0), L'(0) and of the remainder [node C, D][external z].
pub struct Node { pub x: X, pub y: X, pub vel: Vec<Vec<[f64; 2]>>, pub m: f64, pub w: f64, pub rest: Vec<Vec<f64>> }
/// at - nodes for <hh>, x and y - the limiting shift (u = 1) and its rate for the exchange and the condition on eta_h.
pub struct Dress { pub at: Vec<Node>, pub x: X, pub y: X }
/// How to take the shift: nodes in u, the first is 0. There must be no node u = 1: without a regulator on the field loop the shift at small l contains l^4 ln l, and its D and C do not exist at zero; the polynomial reaches up to u = 1; mu - the remainder of the subtraction for the mass; plain - simple substitution of Delta without weights.
#[derive(Clone, Debug)]
pub struct Mode { pub us: Vec<f64>, pub mu: f64, pub plain: bool }
/// Lagrange polynomials in u on the nodes us and their derivatives: [node][value, derivative]. The degree v^3 (v = sqrt(1 - u)) is not taken into the set: the mass weight amplifies it threefold, and the numbers stop converging in the nodes.
fn lag(us: &[f64], u: f64) -> Vec<[f64; 2]> { (0..us.len()).map(|a| { let mut o = [1., 0.]; for (b, x) in us.iter().enumerate() { if b != a { let d = us[a] - x; o = [o[0] * (u - x) / d, (o[1] * (u - x) + o[0]) / d]; } } o }).collect() }
/// Node weights for couplings of dimension 4 (mass) and 2 (w). For the mass dL/du at the last node is subtracted, and the integral goes up to it: as u -> 1 dL/du grows as ln(1 - u), and there is no constant at the point u = 1 itself.
pub fn weights(us: &[f64], mu: f64) -> Vec<[f64; 2]> {
    let top = us[us.len() - 1]; let (a, b) = (lag(us, 0.), lag(us, top)); let mut o: Vec<[f64; 2]> = a.iter().zip(&b).map(|(a, b)| [a[0] + mu * b[1], a[0]]).collect();
    // u = 1 - v^2: du / sqrt(1 - u) = 2 dv, du / (1 - u) = 2 dv / v
    for (v, q) in gl(20, (1. - top).sqrt(), 1.) { for ((o, l), b) in o.iter_mut().zip(lag(us, 1. - v * v)).zip(&b) { o[0] += 2. * q * (l[1] - b[1]) / v; } }
    for (v, q) in gl(20, 0., 1.) { for (o, l) in o.iter_mut().zip(lag(us, 1. - v * v)) { o[1] += 2. * q * l[1]; } } o
}
/// Remainder: L~[u = 1](0) + int_0^z dy d/dy L~[u = 1 - y^2 / z^2](y), L~ - from the values at the set nodes: [node u][z][node].
fn spread(b: &crate::fun::Basis, us: &[f64]) -> Vec<Vec<Vec<f64>>> {
    let n = b.z.len(); let zero = b.card(0.); let mut o = vec![vec![vec![0.; n]; n]; us.len()]; for (o, l) in o.iter_mut().zip(lag(us, 1.)) { for r in o { for (r, c) in r.iter_mut().zip(&zero) { *r += l[0] * c[0]; } } }
    for j in 1..n { for (y, q) in gl(8, b.z[j - 1], b.z[j]) { let c = b.card(y); for i in j..n { for (a, l) in lag(us, 1. - (y / b.z[i]).powi(2)).into_iter().enumerate() { let f = q * l[0]; for (o, c) in o[a][i].iter_mut().zip(&c) { *o += f * c[1]; } } } } } o
}
impl Dress {
    /// No shift.
    pub fn none(q: &Geom) -> Dress { let n = 3 + 2 * q.n(); Dress { at: vec![], x: vec![0.; n], y: vec![0.; n] } }
    pub fn new(q: &Geom, a: Reg, way: &Mode) -> Dress {
        assert!(a.own[0] == 1., "the shift is written for R = c g(z): with the old regulator it also changes R"); let us: &[f64] = if way.plain { &[1.] } else { &way.us }; assert!(way.plain || (us[0] == 0. && us.iter().all(|u| *u < 1.)));
        let shift = |u: f64| { let v = q.mat().dress(a, 1. / (1. - u).powf(0.25)); [0, 1].map(|i| q.state(&v.iter().map(|v| v[i]).collect::<Vec<_>>())) };
        let (w, m) = if way.plain { (vec![[1.; 2]], vec![]) } else { (weights(us, way.mu), spread(&q.b, us)) };
        let at = us.iter().enumerate().map(|(k, u)| { let [x, y] = shift(*u);
            let rest = if way.plain { q.rest().to_vec() } else { m[k].iter().map(|r| { let mut o = vec![0.; q.rows.z.len()]; for (c, r) in r.iter().zip(q.rest()) { for (o, r) in o.iter_mut().zip(r) { *o += c * r; } } o }).collect() };
            let vel = { let f = q.fields(&y); q.rows.along(&|z| f.kin(z).map(|k| k[0])) }; Node { vel, x, y, m: w[k][0], w: w[k][1], rest } }).collect(); let [x, y] = shift(1.); Dress { at, x, y }
    }
}
#[cfg(test)]
mod tests { use super::*; use crate::{fun::{Basis, Point}, hh::Grid, matter::{Table, MIX}, solve::*}; use std::sync::Arc;
    /// From the derivation it follows that 4 Delta - 2 z Delta' = d~Delta - L of matter at every z: in the sum with kappa from matter only the rate of the line inside T remains. The shift at s = 1 is zero, at large s it is the limiting one.
    #[test]
    fn flows() { let mut z = vec![0.]; for c in [0.3, 1.1, 4.] { z.extend([c - 0.01, c, c + 0.01]); } for g in [Reg::gauss(1.), Reg::gauss(2.5), Reg::new(1.8, higgs::reg::EXP)] { let t = Table::to(&z, &MIX, g.far(), 2); let (d, l, one, big) = (t.dress(g, f64::INFINITY), t.at(g), t.dress(g, 1.), t.dress(g, 30.)); for i in [0, 2, 5, 8] { for s in 0..2 { let k = if i == 0 { 0. } else { (d[i + 1][0][s] - d[i - 1][0][s]) / 0.02 }; let (x, y) = (4. * d[i][0][s] - 2. * z[i] * k, d[i][1][s] - l[i][0][s]); println!("{} {s}: {x:+.6} {y:+.6}", z[i]); assert!((x - y).abs() < 2e-5 * (1. + 50. * y.abs()), "{} {s}: {x} {y}", z[i]); assert!(one[i][0][s].abs() < 1e-15 && (big[i][0][s] - d[i][0][s]).abs() < 1e-3 * d[i][0][s].abs() + 1e-5); } } } }
    /// Weights on polynomials: for w the weight of u in first order is 2 (4 / (4 - 2)), for the mass 0, u^2 gives for it int_0^0.9 2 (u - 0.9) / (1 - u); what does not depend on u does not change; the remainder f(y) u gives f(0) + int (1 - y^2 / z^2) f'.
    #[test]
    fn scales() { let us = [0., 0.4, 0.9]; let w = weights(&us, 0.); let sum = |k: usize, p: i32| us.iter().zip(&w).map(|(u, w)| u.powi(p) * w[k]).sum::<f64>(); for (k, p, e) in [(0, 0, 1.), (0, 1, 0.), (0, 2, -1.8 + 0.2 * 10f64.ln()), (1, 0, 1.), (1, 1, 2.), (1, 2, 8. / 3.)] { assert!((sum(k, p) - e).abs() < 1e-12, "{k} {p}: {} {e}", sum(k, p)); }
        let b = Basis::new(20, 0.3, 324.); let m = spread(&b, &us); let f = |y: f64| 1. / (1. + y); for (i, z) in b.z.iter().enumerate() { let at = |p: i32| -> f64 { us.iter().zip(&m).map(|(u, m)| u.powi(p) * m[i].iter().zip(&b.z).map(|(m, y)| m * f(*y)).sum::<f64>()).sum() }; let e = 1. + if *z == 0. { 0. } else { (0..4000).map(|k| { let v = (k as f64 + 0.5) / 4000.; let (y, dy) = (z * v * v, 2. * z * v / 4000.); -(1. - v.powi(4)) / (1. + y).powi(2) * dy }).sum::<f64>() }; assert!((at(0) - f(*z)).abs() < 1e-5 && (at(1) - e).abs() < 1e-5, "{z}: {} {} and {} {e}", at(0), f(*z), at(1)); } }
    /// The shift as a state reconstructs the table also between nodes; at t = 0 the equations are the old ones; the Jacobian with shift against differences.
    #[test]
    fn slopes() {
        let q = Geom::to(14, Grid { nr: 3, na: 3 }, 0.02, 2, "", 0., false); let own = [1., 0.04, -0.08, 0.]; let o = |v: f64| loops::func::Fun::engine(&[0., 1., 3.], &[v, v, v], 2., 8.); let start = || Point { id: 0, a: 1., mix: higgs::reg::GAUSS, own, s: 0., vol: 0., w: 0.03, c: o(0.1), d: o(0.02), eta: higgs::Eta { phi: 0., psi: 0., a: 0. }, top: 9. };
        let model = || Model::new(&q, start(), Vert { own: 1., ws: 0. }); let base = model(); let way = Mode { us: vec![0., 0.5, 0.9], mu: 0.3, plain: false }; let d = Arc::new(Dress::new(&q, base.reg, &way));
        let z = [0.4, 1.7, 5.]; let t = Table::to(&z, &MIX, false, 2).dress(base.reg, f64::INFINITY); let f = [&d.x, &d.y].map(|x| q.fields(x)); for (z, t) in z.iter().zip(&t) { for i in 0..2 { let k = f[i].kin(*z); for s in 0..2 { assert!((k[s][0] - t[i][s]).abs() < 2e-3, "{z} {i} {s}: {} {}", k[s][0], t[i][s]); } } }
        let mut y = vec![0.03, 0.02, 0.05]; y.extend(q.b.z.iter().map(|z| 0.1 / (1. + z))); y.extend(q.b.z.iter().map(|z| 0.6 / (1. + 0.3 * z))); y.push(-0.2); let n = y.len() - 1;
        let at = |t: f64, verts: bool, hh: bool| { let mut m = model(); m.dress = Some(Shift { d: d.clone(), t, verts, hh, own: 0. }); m }; let (a, b) = (at(0., true, true).whole(&y, Dim::Scalar, false).unwrap().0, base.whole(&y, Dim::Scalar, false).unwrap().0); for (a, b) in a.iter().zip(&b) { assert!((a - b).abs() < 1e-6 * (1. + b.abs()), "{a} {b}"); }
        for (verts, hh) in [(true, true), (false, true), (true, false)] { let m = at(0.7, verts, hh); let j = m.whole(&y, Dim::Scalar, true).unwrap().1; let top: Vec<f64> = j.iter().map(|r| r.iter().fold(0f64, |a, x| a.max(x.abs()))).collect(); for k in [0, 1, 2, 3, 6, 11, 3 + 14, 3 + 14 + 5, n] { let h = 1e-5; let g = |t: f64| { let mut y = y.clone(); y[k] += t; m.whole(&y, Dim::Scalar, false).unwrap().0 }; let (u, v) = (g(h), g(-h)); for i in 0..=n { let x = (u[i] - v[i]) / (2. * h); assert!((x - j[i][k]).abs() < 1e-5 * (top[i] + 1.), "{verts} {hh} {i} {k}: {x} {}", j[i][k]); } } }
    }
}
