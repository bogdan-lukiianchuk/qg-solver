//! Matter loops in <hh> at g = (1 + s h)^(1/s) (s = 0 - e^h, s = 1 - 1 + h): the matter regulator is from the background, proportional to its Z, there is no form factor at the vertices. They are linear in the field eta, so the part without eta and the factors at the three eta are stored.
#[cfg(test)]
use crate::geom::modes;
use crate::hh::{reg, Reg};
use gamma2::{geo::{mm, M4}, kernel::par, num::gl};
use std::f64::consts::PI;
type V4 = [f64; 4];
fn dot(a: &V4, b: &V4) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
fn on(m: &M4, v: &V4) -> V4 { std::array::from_fn(|i| (0..4).map(|j| m[4 * i + j] * v[j]).sum()) }
/// Content: scalars, Weyls, vectors.
pub const MIX: [f64; 3] = [4., 48., 12.];
/// (h^2 vertex on leg q at s = 0 and its derivative in s, square of the h vertex between q and p) for traceless h. At h^2 stand: sqrt g = 1 - s tr h^2 / 4, inverse metric (1 + s) h^2 / 2, inverse frame (1 + 2 s) h^2 / 8.
pub fn verts(f: usize, h: &M4, q: &V4, p: &V4) -> ([f64; 2], f64) {
    let h2 = mm(h, h); let hq = on(h, q); let vol = -0.25 * (h2[0] + h2[5] + h2[10] + h2[15]) * dot(q, q);
    match f {
        0 => ([0.5 * dot(&hq, &hq), 0.5 * dot(&hq, &hq) + vol], dot(p, &hq).powi(2)),
        1 => { let k: V4 = std::array::from_fn(|i| 0.5 * (q[i] + p[i])); let v = on(h, &k).map(|x| -0.5 * x); ([0.125 * dot(&hq, &hq), 0.25 * dot(&hq, &hq) + vol], 2. * dot(q, &v) * dot(p, &v) - dot(q, p) * dot(&v, &v)) }
        // sum over polarizations A_i -> A_j: sqrt g g^-1 g^-1 F F / 4; exchange - sum of squares of the matrix (p h q) 1 - p x hq - hp x q + (p q) h
        _ => { let t2 = h2[0] + h2[5] + h2[10] + h2[15]; let hp = on(h, p); let b = dot(q, p); let n = dot(&hq, &hq); ([-2. * vol, n + vol], dot(p, p) * n + dot(q, q) * dot(&hp, &hp) + b * b * t2 + 2. * dot(p, &hp) * dot(q, &hq) - 4. * b * dot(&hp, &hq)) }
    }
}
/// The same as verts, by a formula: [average over the five spin 2 modes, scalar] with the h momentum along axis 3. q and p differ only in the component along it: x - the common square of the transverse part, (a, b) - the components of q and p. For spin 2 the average of h_ij h_kl is the traceless projector in three dimensions, the scalar is diag(1, 1, 1, -3) / sqrt(12).
fn means(f: usize, x: f64, a: f64, b: f64) -> [([f64; 2], f64); 2] {
    let (q2, p2, qp) = (x + a * a, x + b * b, x + a * b); let n = |a: f64, b: f64| (x + 9. * a * b) / 12.; let s = |a: f64, b: f64| x - 3. * a * b; let (x3, xx) = (x / 3., 2. / 15. * x * x); let vol = -0.25 * q2;
    match f {
        0 => [([0.5 * x3, 0.5 * x3 + vol], xx), ([0.5 * n(a, a), 0.5 * n(a, a) + vol], s(a, b).powi(2) / 12.)],
        1 => { let k = 0.5 * (a + b); [([0.125 * x3, 0.25 * x3 + vol], 0.5 * xx - 0.25 * qp * x3), ([0.125 * n(a, a), 0.25 * n(a, a) + vol], s(a, k) * s(b, k) / 24. - 0.25 * qp * n(k, k))] }
        _ => [([-2. * vol, x3 + vol], (p2 + q2 - 4. * qp) * x3 + qp * qp + 2. * xx), ([-2. * vol, n(a, a) + vol], p2 * n(a, a) + q2 * n(b, b) + qp * qp + s(a, a) * s(b, b) / 6. - 4. * qp * n(a, b))],
    }
}
/// Segments in |q| with a boundary at the external momentum l; far - regulator shapes with an e^(-z) tail.
fn edges(l: f64, far: bool) -> Vec<f64> { let mut e = vec![0., 0.3, 0.8, 1.3, 1.8, 2.6]; if far { e.extend([3.4, 4.3, higgs::reg::FAR]); } if l < e[e.len() - 1] { e.push(l); e.sort_by(f64::total_cmp); } e }
/// L (spin 2, scalar) from one field at z: [without eta, at eta]. n - nodes in |q| per segment and in angle.
#[cfg(test)]
pub fn pair(a: impl Into<Reg>, z: f64, f: usize, n: (usize, usize)) -> [[f64; 2]; 2] { pair_at(a, 0., z, f, n) }
#[cfg(test)]
pub fn pair_at(a: impl Into<Reg>, l: f64, z: f64, f: usize, n: (usize, usize)) -> [[f64; 2]; 2] { let s0 = l;
    let a = a.into(); let mut o = [[0.; 2]; 2]; let ext = modes([0., 1.]); let ang = gl(n.1, 0., PI); let l = z.sqrt(); let e = edges(l, a.far());
    for w in e.windows(2) { if w[1] - w[0] < 1e-9 { continue; } for (r, wr) in gl(n.0, w[0], w[1]) { let y = r * r; let [p0, _, rd] = reg(a, y);
        for (t, wt) in &ang { let (c, s) = (t.cos(), t.sin()); let q = [0., 0., r * s, r * c]; let p = [0., 0., q[2], q[3] + l]; let y1 = dot(&p, &p); let p1 = reg(a, y1)[0]; let k = 2. * r.powi(3) * wr * wt * 2. / PI * s * s;
            // rate of the propagator: without eta and at eta; g1 - the second propagator; c - trace and statistics
            let (g, g1, c) = if f == 1 { ([0.5 * rd / (p0 * (y * p0).sqrt()), -((p0 / y).sqrt() - 1.) / p0], 1. / (y1 * p1).sqrt(), -8.) } else { ([rd / (p0 * p0), -(p0 - y) / (p0 * p0)], 1. / p1, 2.) };
            for (i, h) in ext.iter().enumerate() {
                let (u, v) = verts(f, h, &q, &p); let x = c * k * (u[0] + s0 * u[1] - g1 * v) * if i < 5 { 0.2 } else { 1. }; for e in 0..2 { o[e][(i == 5) as usize] -= x * g[e] / (16. * PI * PI); } } } } }
    o
}
/// The same as pair, but the angles and vertices are computed once for all a: [z][field] of points (q^2, p^2, weight, [T, S] with one, with two propagations and the derivative of the first in s).
pub struct Table { t: Vec<Vec<(f64, Vec<(f64, [f64; 6])>)>> }
impl Table {
    #[cfg(test)]
    pub fn new(z: &[f64], mix: &[f64; 3], nt: usize) -> Table { Table::to(z, mix, false, nt) }
    pub fn to(z: &[f64], mix: &[f64; 3], far: bool, nt: usize) -> Table { let ang: Vec<(f64, f64, f64)> = gl(64, 0., PI).into_iter().map(|(t, w)| (t.cos(), t.sin(), w)).collect();
        Table { t: par(3 * z.len(), nt, |j| { let (l, f) = (z[j / 3].sqrt(), j % 3); let e = edges(l, far); let mut o = vec![]; for w in e.windows(2) { if w[1] - w[0] < 1e-9 { continue; } for (r, wr) in gl(14, w[0], w[1]) { o.push((r * r, ang.iter().map(|(c, s, wt)| { let (x, a) = ((r * s).powi(2), r * c); let b = a + l; let k = 2. * r.powi(3) * wr * wt * 2. / PI * s * s * if f == 1 { -8. } else { 2. } * mix[f] / (16. * PI * PI);
            let [(u, v), (w, y)] = means(f, x, a, b); (x + b * b, [-k * u[0], -k * w[0], k * v, k * y, -k * u[1], -k * w[1]]) }).collect())); } } o }) } }
    /// [z][without eta, eta of scalar, Weyl, vector][spin 2, scalar].
    #[cfg(test)]
    pub fn at(&self, a: impl Into<Reg>) -> Vec<[[f64; 2]; 4]> { self.mix(a, 0.) }
    /// The same for the metric form s.
    pub fn mix(&self, a: impl Into<Reg>, l: f64) -> Vec<[[f64; 2]; 4]> { self.mix_by(a, l, |_, _, _| 1., |_, _| 1.) }
    /// The same with functions of the field momentum at the vertices: one(field, q^2, p^2) - the factor of the h - field(q) - field(p) vertex relative to the vertex from e^h, two(field, q^2) - the h h vertices. Fields: 0 - scalar, 1 - Weyl, 2 - vector. Propagations and regulator are unchanged.
    pub fn mix_by(&self, a: impl Into<Reg>, l: f64, one: impl Fn(usize, f64, f64) -> f64, two: impl Fn(usize, f64) -> f64) -> Vec<[[f64; 2]; 4]> { let a = a.into(); self.t.chunks(3).map(|t| { let mut o = [[0.; 2]; 4]; for (f, t) in t.iter().enumerate() { for (y, t) in t { let [p0, _, rd] = reg(a, *y); let g = if f == 1 { [0.5 * rd / (p0 * (y * p0).sqrt()), -((p0 / y).sqrt() - 1.) / p0] } else { [rd / (p0 * p0), -(p0 - y) / (p0 * p0)] };
        let (mut x, w) = ([0.; 2], two(f, *y)); for (y1, v) in t { let p1 = reg(a, *y1)[0]; let g1 = if f == 1 { 1. / (y1 * p1).sqrt() } else { 1. / p1 }; let e = g1 * one(f, *y, *y1).powi(2); for s in 0..2 { x[s] += w * (v[s] + l * v[4 + s]) + e * v[2 + s]; } } for s in 0..2 { o[0][s] += g[0] * x[s]; o[1 + f][s] += g[1] * x[s]; } } } o }).collect() }
    /// Shift of the graviton denominator by a matter loop closed at scale k, in a graviton loop at scale s k: int_q [s^2 G(s q) - G(q)] T(q, l), G without field eta; s = inf - G without a regulator. [z][shift, its rate from the line inside T][spin 2, scalar].
    pub fn dress(&self, a: impl Into<Reg>, s: f64) -> Vec<[[f64; 2]; 2]> { let a = a.into(); let prop = |f: usize, y: f64| -> [f64; 2] { let [p, _, rd] = reg(a, y); if f == 1 { let g = 1. / (y * p).sqrt(); [g, -0.5 * rd / p * g] } else { [1. / p, -rd / (p * p)] } };
        self.t.chunks(3).map(|t| { let mut o = [[0.; 2]; 2]; for (f, t) in t.iter().enumerate() { for (y, t) in t { let far = if s.is_finite() { s * s * prop(f, s * s * y)[0] } else { 1. / y }; let b = far - prop(f, *y)[0];
            for (y1, v) in t { let g = prop(f, *y1); for m in 0..2 { o[0][m] -= b * (v[m] + g[0] * v[2 + m]); o[1][m] -= b * g[1] * v[2 + m]; } } } } o }).collect() }
}
/// Matter L at all z by direct calculation - the reference for Table.
#[cfg(test)]
pub fn table(a: impl Into<Reg>, z: &[f64], mix: &[f64; 3], nt: usize) -> Vec<[[f64; 2]; 4]> { let a = a.into(); par(z.len(), nt, |i| { let mut o = [[0.; 2]; 4]; for f in 0..3 { let v = pair(a, z[i], f, (14, 64)); for s in 0..2 { o[0][s] += mix[f] * v[0][s]; o[1 + f][s] = mix[f] * v[1][s]; } } o }) }
#[cfg(test)]
#[path = "exact/matter.rs"]
mod exact;
#[cfg(test)]
mod tests { use super::*;
    /// Known from a separately written code: mass of h from matter 0.0365 (a = 2) and 0.0259 (a = 1); F from spin 2 and scalar 56.1; 63.1 and 51.8; 40.1; logarithms S_C = 4, S_D = 292. In it the vertices are 1 + h, the e^h correction is only a mass.
    #[test]
    fn known() { for (a, m, ft, fs) in [(2., 0.0365, 56.1, 63.1), (1., 0.0259, 51.8, 40.1)] { let z: Vec<f64> = (0..7).map(|i| 0.1 * (1. - (PI * (i as f64 + 0.5) / 7.).cos())).collect(); let t = table(a, &z, &MIX, 4); let c = |s: usize| crate::sys::taylor(&z, &t.iter().map(|x| x[0][s]).collect::<Vec<_>>()); let (t, s) = (c(0), c(1)); let q = PI * PI;
        println!("{a}: {t:?} {s:?}"); assert!((t[0] - s[0]).abs() < 1e-6 && (t[0] / 4. - m).abs() < 1e-4, "{} {}", t[0] / 4., m); assert!((-96. * q * t[1] - ft).abs() < 0.1 && (192. * q * s[1] - fs).abs() < 0.1, "{} {}", -96. * q * t[1], 192. * q * s[1]);
        assert!((960. * q * t[2] - 292.).abs() < 0.5 && (384. * q * s[2] - 4.).abs() < 0.3, "{} {}", 960. * q * t[2], 384. * q * s[2]); } }
    /// The logarithms S_D = 292, S_C = 4 and the equality of the two masses do not depend on the regulator shape; the Table grid against one twice as dense.
    #[test]
    fn shapes() { let z: Vec<f64> = (0..7).map(|i| 0.04 * (1. - (PI * (i as f64 + 0.5) / 7.).cos())).chain([1.7, 9., 40.]).collect(); let q = PI * PI; let v = Table::to(&z, &MIX, true, 4); for g in [Reg::new(0.65, higgs::reg::EXP), Reg::new(1.8, higgs::reg::EXP), Reg::new(1.2, higgs::reg::BOSE), Reg::new(3.2, higgs::reg::BOSE)] { let t = v.at(g); let c = |s: usize| crate::sys::taylor(&z[..7], &t[..7].iter().map(|x| x[0][s]).collect::<Vec<_>>()); let (t2, s2) = (c(0), c(1)); println!("{g:?}: mass {:.5} {:.5}, S_D {:.3}, S_C {:.3}", t2[0] / 4., s2[0] / 4., 960. * q * t2[2], 384. * q * s2[2]); assert!((t2[0] - s2[0]).abs() < 1e-6 && (960. * q * t2[2] - 292.).abs() < 0.5 && (384. * q * s2[2] - 4.).abs() < 0.3);
        for (i, z) in z.iter().enumerate().skip(6) { for f in 0..3 { let d = pair(g, *z, f, (28, 128)); for s in 0..2 { assert!((t[i][1 + f][s] - MIX[f] * d[1][s]).abs() < 1e-7 * (1. + t[i][1 + f][s].abs()), "{z} {f} {s}: {} {}", t[i][1 + f][s], MIX[f] * d[1][s]); } } } } }
    /// The eta part for bosons: the response of the loop to dR = -r, and a d/da - to dR = +r, therefore 4 L_eta - 2 z L_eta' = -a dL_0/da at every z.
    #[test]
    fn charged() { let n = (16, 64); for f in [0, 2] { for mix in [higgs::reg::GAUSS, higgs::reg::EXP, higgs::reg::BOSE] { for z in [0.3, 1.7, 9.] { let (a, h, d) = (2., 1e-3, 1e-3 * z); let g = |a: f64| Reg::new(a, mix); let (u, v) = (pair(g(a + h), z, f, n)[0], pair(g(a - h), z, f, n)[0]); let (e, p, m) = (pair(g(a), z, f, n)[1], pair(g(a), z + d, f, n)[1], pair(g(a), z - d, f, n)[1]);
        for s in 0..2 { let (x, y) = (4. * e[s] - z * (p[s] - m[s]) / d, -a * (u[s] - v[s]) / (2. * h)); println!("{f} {z} {s}: {x:.6e} {y:.6e}"); assert!((x - y).abs() < 1e-4 * y.abs() + 1e-7); } } } } }
    /// Coefficients at z^2 from the field eta: for the background -2, -144, -78 (S_D) and -2, 0, -6 (S_C), here they are different - printed for the report.
    #[test]
    fn logs() { for a in [1., 2.] { let z: Vec<f64> = (0..6).map(|i| 0.1 * (1. - (PI * (i as f64 + 0.5) / 6.).cos())).collect(); let t = table(a, &z, &MIX, 4); for f in 0..4 { let g = |s: usize| crate::sys::taylor(&z, &t.iter().map(|x| x[f][s]).collect::<Vec<_>>()); let (t, s) = (g(0), g(1)); let q = PI * PI; println!("a = {a}, {}: mass {:.5}, w from T {:.5}, from S {:.5}, S_D(0) {:.2}, S_C(0) {:.2}", ["without eta", "eta_phi", "eta_psi", "eta_A"][f], t[0] / 4., t[1] / 2., -s[1], 960. * q * t[2], 384. * q * s[2]); } } }
    /// Vertices averaged by a formula against the sum over modes.
    #[test]
    fn mean() { let m = modes([0., 1.]); for (q, l) in [([0., 0., 0.7, -0.4], 0.9), ([0., 0., 1.3, 2.1], 0.2), ([0., 0., 0.05, 0.], 3.)] { let p = [0., 0., q[2], q[3] + l]; for f in 0..3 { let all: Vec<_> = m.iter().map(|h| verts(f, h, &q, &p)).collect(); for (k, (u, v)) in means(f, q[2] * q[2], q[3], p[3]).into_iter().enumerate() { let of = |g: &dyn Fn(&([f64; 2], f64)) -> f64| if k == 0 { all[..5].iter().map(g).sum::<f64>() / 5. } else { g(&all[5]) }; for (x, y) in [(u[0], of(&|x| x.0[0])), (u[1], of(&|x| x.0[1])), (v, of(&|x| x.1))] { assert!((x - y).abs() < 1e-13 * (1. + dot(&q, &q) + dot(&p, &p)).powi(2), "{f} {k}: {x} {y}"); } } } } }
    /// Vertices computed once against the direct calculation.
    #[test]
    fn once() { let z = [0., 0.01, 1.7, 40.]; let t = Table::new(&z, &MIX, 4); for a in [1., 2.5] { for (x, y) in t.at(a).iter().zip(table(a, &z, &MIX, 4)) { for f in 0..4 { for s in 0..2 { assert!((x[f][s] - y[f][s]).abs() < 1e-13 * (1. + y[f][s].abs()), "{} {}", x[f][s], y[f][s]); } } } } }
    /// Mass of h from 48 Weyls by vertices: h h 0.0646, exchange 0.0371 (independent calculation); the vertex factors enter linearly and squared.
    #[test]
    fn vertices() { let t = Table::new(&[1e-4], &[4., 48., 12.], 2); let at = |c: [f64; 2]| { let f = |f: usize, i: usize| if f == 1 { c[i] } else { 0. }; t.mix_by(1., 0., |k, _, _| f(k, 0), |k, _| f(k, 1))[0][0][0] }; let (e, d) = (at([1., 0.]), at([0., 1.])); println!("{d:.4} {e:.4}"); assert!((d - 0.0646).abs() < 2e-4 && (e - 0.0371).abs() < 2e-4); assert!((at([1.2, 3.]) - 1.44 * e - 3. * d).abs() < 1e-12); }
}
