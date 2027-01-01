//! Exponents of a point under exact transfer: (l + 2 z d/dz) f = S is solved by an integral from zero, f(z) = f(0) + ½ int_0^z (z' / z)^(l / 2) (S(z') - S(0)) dz' / z'.
//! The difference transfer leaves false ones at points with many modes; here there are none, and the only error is in reconstructing S between nodes (cubically). The number of exponents with Re > 0 - a contour walk with the argument of the determinant.
use descent::tables::C;
struct Cell { step: f64, /** ln(z' / z of node), weight, nodes */ q: Vec<(f64, f64, Vec<(usize, f64)>)> }
/// Function on the z nodes (the first is zero): start of its block in the matrix and the exponent shift own (the rate contains -own f, on the diagonal this is already accounted for). still - no rate, 0 instead of l f.
pub struct Block { at: usize, n: usize, own: f64, still: bool, cells: Vec<Cell> }
impl Block {
    /// x - the variable in which S is a polynomial between nodes.
    pub fn new(at: usize, z: &[f64], x: &dyn Fn(f64) -> f64, own: f64, still: bool) -> Block { const ORD: usize = 3; let g = loops::sum::gauss(12); let n = z.len(); let xs: Vec<f64> = z.iter().map(|z| x(*z)).collect();
        let cells = (1..n).map(|j| { let i0 = j.saturating_sub(2).min(n - ORD - 1); let lag = |v: f64| -> Vec<(usize, f64)> { let t = x(v); (i0..=i0 + ORD).map(|a| (a, (i0..=i0 + ORD).filter(|b| *b != a).map(|b| (t - xs[b]) / (xs[a] - xs[b])).product())).collect() };
            if j == 1 { return Cell { step: f64::NEG_INFINITY, q: g.iter().map(|(y, w)| { let t = (y + 1.) / 2.; (2. * t.ln(), w / 2. / t, lag(z[1] * t * t)) }).collect() }; }
            let h = (z[j] / z[j - 1]).ln(); Cell { step: -h, q: g.iter().map(|(y, w)| { let s = -h * (1. - y) / 2.; (s, w * h / 4., lag(z[j] * s.exp())) }).collect() } }).collect(); Block { at, n, own, still, cells } }
    /// f_j - f_0 = sum of W_jk S_k at exponent l.
    fn weights(&self, l: C) -> Vec<Vec<C>> { let e = |s: f64| { let r = (0.5 * l.0 * s).exp(); C(r * (0.5 * l.1 * s).cos(), r * (0.5 * l.1 * s).sin()) }; let n = self.n; let mut o = vec![vec![C(0., 0.); n]; n]; for (j, c) in self.cells.iter().enumerate() { let j = j + 1; if j > 1 { let k = e(c.step); let prev = o[j - 1].clone(); for (o, p) in o[j].iter_mut().zip(prev) { *o = k * p; } } for (s, w, v) in &c.q { let k = e(*s); for (i, a) in v { o[j][*i] = o[j][*i] + k.k(w * a); } } }
        for r in o.iter_mut() { let t = r.iter().fold(C(0., 0.), |m, x| m + *x); r[0] = r[0] - t; } o }
}
/// Argument and ln of the modulus of the determinant.
fn det(mut a: Vec<Vec<C>>) -> (f64, f64) { let n = a.len(); let (mut arg, mut ln) = (0f64, 0f64); let big = |c: C| c.0.hypot(c.1); for k in 0..n { let p = (k..n).max_by(|&i, &j| big(a[i][k]).total_cmp(&big(a[j][k]))).unwrap(); if p != k { a.swap(p, k); arg += std::f64::consts::PI; } let d = a[k][k]; arg += d.1.atan2(d.0); ln += big(d).ln(); let inv = d.inv(); let (u, w) = a.split_at_mut(k + 1); let u = &u[k]; for r in w { let f = r[k] * inv; if f.0 == 0. && f.1 == 0. { continue; } for j in k + 1..n { r[j] = r[j] - f * u[j]; } } } (arg, ln) }
/// j - rates without transfer, row - equation; rows outside blocks - numbers without transfer.
pub struct Exact<'a> { pub j: &'a [Vec<f64>], pub blocks: Vec<Block> }
impl Exact<'_> {
    fn det(&self, l: C) -> (f64, f64) { let size = self.j.len(); let mut a = vec![vec![C(0., 0.); size]; size]; for i in 0..size { if !self.blocks.iter().any(|b| (b.at..b.at + b.n).contains(&i)) { for k in 0..size { a[i][k].0 = -self.j[i][k]; } a[i][i] = a[i][i] + l; } }
        for b in &self.blocks { let l = C(b.own + if b.still { 0. } else { l.0 }, if b.still { 0. } else { l.1 }); let w = b.weights(l); let s = |i: usize, k: usize| self.j[b.at + i][k] + if b.at + i == k { b.own } else { 0. }; for k in 0..size { a[b.at][k].0 = -s(0, k); } a[b.at][b.at] = a[b.at][b.at] + l;
            for i in 1..b.n { let r = &mut a[b.at + i]; for (q, w) in w[i].iter().enumerate() { if w.0 == 0. && w.1 == 0. { continue; } for (k, r) in r.iter_mut().enumerate() { let s = s(q, k); if s != 0. { *r = *r - w.k(s); } } } r[b.at + i].0 += 1.; r[b.at].0 -= 1.; } } det(a) }
    /// How many exponents with Re > low and |l - low| < rad: walk of the line and the semicircle, the upper half is enough. The step is subdivided while the argument changes by less than 0.6.
    pub fn count(&self, low: f64, rad: f64) -> f64 { let pi = std::f64::consts::PI; let wrap = |x: f64| x - 2. * pi * (x / (2. * pi)).round(); let turn = |path: &dyn Fn(f64) -> C| -> f64 { let (mut s, mut h, mut a, mut sum) = (0f64, 0.01, self.det(path(0.)).0, 0.); while s < 1. { let g = f64::min(s + h, 1.); let m = self.det(path(0.5 * (s + g))).0; let b = self.det(path(g)).0; let (d, e) = (wrap(m - a), wrap(b - m)); let big = d.abs().max(e.abs()); if big > 0.6 && h > 1e-7 { h *= 0.4; continue; } sum += d + e; a = b; s = g; if big < 0.25 { h *= 1.6; } } sum };
        let half = 0.5 * pi; let up = turn(&|s| C(low, rad * s * s)); let arc = turn(&|s| C(low + rad * (half * s).cos(), rad * (half * s).sin())); (arc - up) / pi }
    /// Exponents from starts from (secants), identical ones removed.
    pub fn roots(&self, from: &[(f64, f64)]) -> Vec<(f64, f64)> { let mut o: Vec<(f64, f64)> = vec![]; for s in from { let base = self.det(C(s.0, s.1)).1; let val = |l: C| { let (a, m) = self.det(l); let r = (m - base).exp(); C(r * a.cos(), r * a.sin()) }; let mut a = C(s.0, s.1); let mut b = C(s.0 + 0.02, s.1 + if s.1 == 0. { 0. } else { 0.02 }); let mut fa = val(a); for _ in 0..30 { let fb = val(b); let d = fb * (b - a) * (fb - fa).inv(); a = b; fa = fb; b = b - d; let step = d.0.hypot(d.1); if !step.is_finite() || step > 20. { break; } if step < 1e-7 { let r = (b.0, b.1.abs()); // secants also stop where the determinant is not zero
                if self.det(b).1 > self.det(C(b.0 + 0.01, b.1)).1 - 5. { break; } if !o.iter().any(|q| (q.0 - r.0).hypot(q.1 - r.1) < 1e-4) { o.push(r); } break; } } } o.sort_by(|a, b| b.0.total_cmp(&a.0)); o }
}
#[cfg(test)]
mod tests {
    use super::*;
    /// l f = -2 z f' - own f + z^m a f(z0) + ...: f = z^m, l = a z0^m - 2 m - own. Two blocks with m = 1 and a foreign own, coupling to a number - a pair of complex exponents.
    #[test]
    fn known() {
        let z: Vec<f64> = (0..40).map(|i| 0.01 * ((0.16 * i as f64).exp() - 1.)).collect(); let n = z.len(); let size = 1 + n; let at = 25; let x = |z: f64| (z + 0.01).ln();
        // w' = 0.5 w + 3 f(z0), f' = -2 z f' - 2 f - 3 w z / z0 + 4 f(z0) z / z0; on f = c z / z0: [0.5 3; -3 0]
        let mut j = vec![vec![0.; size]; size]; j[0][0] = 0.5; j[0][1 + at] = 3.; for i in 0..n { let q = z[i] / z[at]; j[1 + i][0] = -3. * q; j[1 + i][1 + at] += 4. * q; j[1 + i][1 + i] -= 2.; } let e = Exact { j: &j, blocks: vec![Block::new(1, &z, &x, 2., false)] };
        let r = e.roots(&[(0.4, 2.5)]); let want = (0.25, (9f64 - 0.0625).sqrt()); println!("{r:?} {want:?}"); assert!((r[0].0 - want.0).hypot(r[0].1 - want.1) < 1e-3, "{r:?} {want:?}"); let c = e.count(0., 9.); assert!((c - 2.).abs() < 1e-3, "{c}"); assert!(e.count(0.4, 9.).abs() < 1e-3);
    }
}
