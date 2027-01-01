//! Far nodes by the tail formula: the loops in S_C and S_D at z >= the boundary are taken not from tables (they are not built) but from the exponent C ~ z^a, 2a = |B| [L + (13c - 5)/36 a + (a^2 + a)/24].
use crate::{engine::NB, flow::{Const, NP}, tables::{dphi, phi}};
use std::{f64::consts::PI, sync::{OnceLock, RwLock}};
/// Boundary in z; None - all nodes by tables. Set before the engine is constructed.
pub static FAR: RwLock<Option<f64>> = RwLock::new(None);
/// Boundary beyond which tables are not needed: the formula replaces both C and D.
pub fn skip() -> f64 { FAR.read().unwrap().unwrap_or(f64::INFINITY) }
/// Whether the replacement from boundary z is valid: at larger |B| the tail slope is predicted poorly. Checked on e^(-z^2), grid up to z = 289: |B| <= 2.3 - shift of w up to 0.015 % from z = 25, |B| <= 3.7 - up to 0.003 % from z = 50.
pub fn fits(b: f64, z: f64) -> bool { b <= 0. && -b <= if z >= 50. { 3.7 } else if z >= 25. { 2.3 } else { 0. } }
struct Pt { z: f64, p: f64, pp: f64, q: f64, f: [[f64; NB]; 4] }
/// One set for each a. The formula does not know another regulator exponent.
fn quad(r: &[f64]) -> &'static [Pt] { static Q: std::sync::Mutex<Vec<(u64, &'static [Pt])>> = std::sync::Mutex::new(vec![]); assert!(r[1] == 2. && r.get(2).is_none_or(|l| *l == 0.), "the tail formula is only for a e^(-z^2)"); let mut q = Q.lock().unwrap(); if let Some(p) = q.iter().find(|p| p.0 == r[0].to_bits()) { return p.1; } let p: &'static [Pt] = Box::leak(points(r[0]).into_boxed_slice()); q.push((r[0].to_bits(), p)); p }
fn points(a: f64) -> Vec<Pt> { let (n, top) = (240, 5.); let h = top / n as f64; (0..=n).map(|i| { let z = h * i as f64; let e = a * (-z * z).exp(); let p = z + e; Pt { z, p, pp: 1. - 2. * z * e, q: 2. / (16. * PI * PI) * h / 3. * z * if i == 0 || i == n { 1. } else if i % 2 == 1 { 4. } else { 2. }, f: [phi(z), dphi(z), phi(p), dphi(p)] } }).collect() }
/// B and its derivatives in the coupling rates (w', C', D').
pub fn soft(k: &Const, y: &[f64]) -> (f64, Vec<f64>) {
    let md = crate::asym::modes(k.g("B")[0]); let (u, w) = (k.su * y[0], y[1]); let (mut s, mut al) = (0., vec![0.; 1 + 2 * NB]);
    for t in quad(k.g("REG")) { let (z, p) = (t.z, t.p); for (m, at) in md.iter().zip([1 + NB, 1]) {
        let x = &y[1 + at..1 + at + NB]; let v = |f: &[f64; NB]| f.iter().zip(x).map(|(a, b)| a * b).sum::<f64>(); let (vz, gz, vp, gp) = (v(&t.f[0]), v(&t.f[1]), v(&t.f[2]), v(&t.f[3]));
        let g = m[0] * u + m[1] * w * p + m[2] * vp * p * p; let q = t.q * m[3] / (g * g);
        s += q * (4. * (m[1] * w * (p - z) + m[2] * (vp * p * p - vz * z * z)) - 2. * z * (m[1] * w * (t.pp - 1.) + m[2] * ((2. * vp * p + gp * p * p) * t.pp - 2. * vz * z - gz * z * z)));
        al[0] += q * m[1] * (p - z); for i in 0..NB { al[at + i] += q * m[2] * (t.f[2][i] * p * p - t.f[0][i] * z * z); } } }
    (s, al)
}
/// The constant part of S_D as z -> infinity, independent of the tails of C and D, and its responses to the coupling rates (w', C', D').
/// Where it comes from: the regulator stands between the projectors onto TT and the scalar in the wave background. A soft scalar q admixes a hard TT mode with amplitude eps p/q, its -nabla^2 is shifted by ~eps^2 p^4/q^2, and S_D = 10 J, J = int dz d_t(r'/K) over the scalar mode.
/// The derivation gives J, the factor 10 (1/6 in units 1/(16 pi^2)) is taken from the calculation: one number for 15 states, two regulators, s from 0 to 0.1, discrepancy up to 1 %. This is a property of the nonlocal regulator, the exact flow has no such term.
pub fn tilt(k: &Const, y: &[f64]) -> (f64, Vec<f64>) { let m = crate::asym::modes(k.g("B")[0])[1]; lean(quad(k.g("REG")), [m[0] * k.su * y[0], m[1], m[2]], y[1], &y[2..2 + NB]) }
fn lean(pts: &[Pt], m: [f64; 3], w: f64, x: &[f64]) -> (f64, Vec<f64>) {
    let v = |f: &[f64; NB]| f.iter().zip(x).map(|(a, b)| a * b).sum::<f64>(); let (mut s, mut al) = (0., vec![0.; 1 + 2 * NB]); let n = pts.len() - 1; let h = pts[1].z / 3.;
    for (i, t) in pts.iter().enumerate() { let (z, p) = (t.z, t.p); let q = 10. * h * if i == 0 || i == n { 1. } else if i % 2 == 1 { 4. } else { 2. }; let (vz, gz, vp, gp) = (v(&t.f[0]), v(&t.f[1]), v(&t.f[2]), v(&t.f[3]));
        let g = m[0] + m[1] * w * p + m[2] * vp * p * p; let g1 = (m[1] * w + m[2] * (2. * vp * p + gp * p * p)) * t.pp; let r = m[1] * w * (p - z) + m[2] * (vp * p * p - vz * z * z); let r1 = g1 - m[1] * w - m[2] * (2. * vz * z + gz * z * z);
        s += q * r1 / g * (4. - (2. * z * g1 + 4. * r - 2. * z * r1) / g);                                     // -2z r'' taken by parts
        al[0] += q * m[1] * ((t.pp - 1.) - r1 * (p - z) / g) / g; for i in 0..NB { let (a, b) = (t.f[2][i] * p * p - t.f[0][i] * z * z, (2. * t.f[2][i] * p + t.f[3][i] * p * p) * t.pp - 2. * t.f[0][i] * z - t.f[1][i] * z * z); al[1 + i] += q * m[2] * (b - r1 * a / g) / g; } }
    (s, al)
}
/// Check of the influence of tilt: QG_TILT = z0 subtracts it from S_D with weight z^2/(z^2 + z0^2), at far nodes - entirely.
fn drop() -> Option<f64> { static Z: OnceLock<Option<f64>> = OnceLock::new(); *Z.get_or_init(|| std::env::var("QG_TILT").ok().map(|v| v.parse().unwrap())) }
/// Smaller root a for the initial exponent e0 = -B L/2; NaN if there is no power tail.
pub fn power(b: f64, e0: f64, c: f64) -> f64 { let b = -b; let (a, k, e) = (b / 24., b * ((13. * c - 5.) / 36. + 1. / 24.) - 2., 2. * e0); 2. * e / (-k + (k * k - 4. * a * e).sqrt()) }
/// S_C and S_D without matter at node z with values c, d; b from soft, e0 from tilt.
pub fn node(k: &Const, y: &[f64], b: f64, e0: f64, z: f64, c: f64, d: f64) -> [f64; 2] {
    let s = k.su; let q = 0.5 * (1. - s); let l = [q * q / 27. + 17. * q / 27. - 11. / 108., 8. * q * q / 27. + q / 27. - 13. / 108.]; let (cw, dl) = (c + y[1] / (3. * z), d + y[1] / z - s * y[0] / (z * z));
    let e = [-0.5 * b * (l[0] - 10. / 9. * s * s * cw * cw / (dl * c)), -0.5 * b * (l[1] - s * s / 162. * d / c)];
    [1152. * PI * PI * power(b, e[0], q) * c, -1920. * PI * PI * power(b, e[1], q) * d + e0]
}
/// There may be more S nodes than functions (flow::own), the extra ones are near zero.
/// Loops at far nodes: without a table only the matter contribution stands there.
pub fn patch(k: &Const, s: &mut [f64], y: &[f64]) {
    let (f, t) = (skip(), drop()); if f == f64::INFINITY && t.is_none() { return; } let e0 = tilt(k, y).0; let b = if f < f64::INFINITY { soft(k, y).0 } else { 0. }; let val = |at: usize, i: usize| y[at..at + NB].iter().sum::<f64>() + y[at + i - (NP - NB)];
    for i in 1..NP { let z = k.g("P2")[i - 1]; if z < f { if let Some(z0) = t { s[NP + i] -= e0 * z * z / (z * z + z0 * z0); } continue; } let v = node(k, y, b, if t.is_some() { 0. } else { e0 }, z, val(2, i), val(2 + NB, i)); s[i] += v[0]; s[NP + i] += v[1]; }
}
/// Response of S to the rate of coupling j (in the order w, C, D): far nodes and the tilt subtraction.
pub fn response(k: &Const, s: &mut [f64], y: &[f64], j: usize) {
    let (f, t) = (skip(), drop()); if f == f64::INFINITY && t.is_none() { return; } let e1 = tilt(k, y).1[j]; let (b, al) = if f < f64::INFINITY { soft(k, y) } else { (0., vec![0.; 1 + 2 * NB]) }; let val = |at: usize, i: usize| y[at..at + NB].iter().sum::<f64>() + y[at + i - (NP - NB)];
    for i in 1..NP { let z = k.g("P2")[i - 1]; if z < f { if let Some(z0) = t { s[NP + i] -= e1 * z * z / (z * z + z0 * z0); } continue; } let (c, d) = (val(2, i), val(2 + NB, i)); let h = 1e-4 * b.abs().max(1e-3); let (p, m) = (node(k, y, b + h, 0., z, c, d), node(k, y, b - h, 0., z, c, d)); let r = |n: usize| (p[n] - m[n]) / (2. * h) * al[j]; s[i] = r(0); s[NP + i] = r(1) + if t.is_some() { 0. } else { e1 }; }
}
#[cfg(test)]
mod tests {
    /// The numbers are measured from the wave tables (nodes p = 10...24, known terms subtracted) and repeated by an independent program; at w = 0, u = 0 and constant C there is no shift.
    #[cfg(feature = "nodal")]
    #[test]
    fn scalar_tilt() { let mut c = vec![0.; super::NB]; let m = [0., -0.5, -1.5];
        for (a, u, w, c0, e) in [(1., 0., 0.01, 0.01, -1.758e-4), (1., 0., 0.2, 0.01, -7.592e-4), (2., 0., 0.02, 0.01, -4.043e-4), (2., 0., 0.04, 0.01, -6.018e-4), (2., -0.018, 0.02, 0.03, 4.809e-4), (2., -0.018, 0.01, 0.03, 6.404e-4), (2., -0.009, 0.02, 0.03, 1.171e-4)] { c[0] = c0; let v = super::lean(&super::points(a), [-u, m[1], m[2]], w, &c).0 / (960. * super::PI * super::PI); assert!((v / e - 1.).abs() < 0.012, "{a} {u} {w}: {v:.4e} {e:.4e}"); }
        c[0] = 0.01; assert!(super::lean(&super::points(2.), m, 0., &c).0.abs() < 1e-6);
        let p = super::points(2.); let f = |w: f64| super::lean(&p, [0.018, m[1], m[2]], w, &c); let (s, al) = f(0.02); assert!(s.is_finite() && al[0].is_finite() && al[1..].iter().take(3).all(|x| x.is_finite())); }
    /// The root satisfies its equation; as B -> 0 it is the former slope; beyond |B| = 7.25 (s = 0) there is no root.
    #[test]
    fn tail_power() {
        let c = 0.5; for b in [-0.1, -2., -5., -7.2] { let l = 2. / 9.; let a = super::power(b, -0.5 * b * l, c); let r = -b * (l + (13. * c - 5.) / 36. * a + (a * a + a) / 24.) - 2. * a; assert!(r.abs() < 1e-12, "{b} {a} {r}"); }
        assert!((super::power(-1e-6, 1e-7, c) / 1e-7 - 1.).abs() < 1e-5); assert!(super::power(-7.3, 7.3 / 9., c).is_nan()); assert!(super::fits(-2., 25.) && !super::fits(-3., 25.) && super::fits(-3., 50.) && !super::fits(-4., 99.) && !super::fits(0.1, 50.));
    }
}
