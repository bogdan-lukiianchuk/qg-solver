//! Estimate with momentum dependence: the couplings are functions of the average p^2 of their four legs, the source - from amp at the symmetric point.
//! 0 = (4 + 2 eta(z)) f + 2 z f' + A(z) + B[f] + C[f, f]; the external momentum in the propagators of B and C is not taken into account.
use super::*;
/// Chebyshev nodes in u = z/(1 + z) from 0 to p = pmax and the matrix z d/dz; basis - values of the Lagrange polynomials.
pub struct Mesh { pub z: Vec<f64>, u: Vec<f64>, um: f64 }
impl Mesh {
    pub fn new(k: usize, pmax: f64) -> Mesh { let um = pmax * pmax / (1. + pmax * pmax); let u: Vec<f64> = (0..k).map(|i| um * 0.5 * (1. - (PI * i as f64 / (k.max(2) - 1) as f64).cos())).collect(); Mesh { z: u.iter().map(|u| u / (1. - u)).collect(), u, um } }
    pub fn basis(&self, z: f64) -> Vec<f64> { let u = (z / (1. + z)).min(self.um); (0..self.u.len()).map(|i| (0..self.u.len()).filter(|j| *j != i).map(|j| (u - self.u[j]) / (self.u[i] - self.u[j])).product()).collect() }
    fn slope(&self, z: f64) -> Vec<f64> { let u = z / (1. + z); let n = self.u.len(); (0..n).map(|i| u * (1. - u) * (0..n).filter(|m| *m != i).map(|m| (0..n).filter(|j| *j != i && *j != m).map(|j| (u - self.u[j]) / (self.u[i] - self.u[j])).product::<f64>() / (self.u[i] - self.u[m])).sum::<f64>()).collect() }
}
/// Form of eta(p)/eta(0) for the vector (point a = 2), linear in p.
pub fn shape(z: f64) -> f64 { let t = [(0., 2.74), (0.5, 2.74), (1., 2.65), (2., 2.07), (4., 0.43), (1e9, 0.43)]; let p = z.sqrt(); let i = t.iter().position(|x| x.0 > p).unwrap(); let (a, b) = (t[i - 1], t[i]); (a.1 + (b.1 - a.1) * (p - a.0) / (b.0 - a.0)) / 2.74 }
/// System on the couplings ix of one field (leg - 0 scalar, 2 vector): unknowns f_i(z_e), index i*K + e. src[e][i] - source; eta(z) = eta0 * sh(z).
pub fn system(p: &Point, terms: &[Term], ix: &[usize], leg: usize, m: &Mesh, src: &[Vec<f64>], sh: &dyn Fn(f64) -> f64, n: [f64; 3]) -> roots::Quad {
    let k = m.z.len(); let nd = nodes(|z| p.legs(z), 6); let mut q = roots::Quad::new(ix.len() * k); let pos = |j: usize| ix.iter().position(|x| *x == j); let tot = |r: Rate| r[1] + (0..3).map(|i| r[i + 2] * p.eta[i]).sum::<f64>();
    let ts: Vec<(&Term, f64)> = terms.iter().filter(|t| (pos(t.out).is_some() || t.out == N + leg) && !t.g.is_empty() && t.g.iter().all(|j| pos(*j).is_some())).map(|t| (t, t.c[0] + t.c[1] * n[0] + t.c[2] * n[1] + t.c[3] * n[2])).collect();
    for e in 0..k { let z = m.z[e]; let (b0, sl) = (m.basis(z), m.slope(z)); for i in 0..ix.len() { let r = i * k + e; q.a[r] = src[e][i]; for j in 0..k { q.b[r][i * k + j] += 2. * sl[j]; } q.b[r][r] += 4. + 2. * p.eta[leg] * sh(z); }
        for (zq, w, l) in &nd { let (b1, b2) = (m.basis(0.25 * (3. * z + zq)), m.basis(0.5 * (z + zq)));
            for (t, c) in &ts { let v = w * c * tot(t.kinds.chars().fold([1., 0., 0., 0., 0.], |r, x| mul(r, l.kind(x)))); if v == 0. { continue; } let mat = t.kinds.chars().filter(|c| "PA".contains(*c)).count(); let b = if t.out >= N { &b2 } else { match mat { 0 => &b0, 1 => &b1, _ => &b2 } }; let j = pos(t.g[0]).unwrap() * k;
                if t.out >= N { for i in 0..ix.len() { let r = i * k + e; for x in 0..k { q.add(r, r, j + x, -2. * v * b[x]); } } continue; } // eta from the couplings themselves
                let r = pos(t.out).unwrap() * k + e; if t.g.len() == 1 { for x in 0..k { q.b[r][j + x] += v * b[x]; } } else { let h = pos(t.g[1]).unwrap() * k; for x in 0..k { for y in 0..k { q.add(r, j + x, h + y, v * b[x] * b[y]); } } } } } }
    q
}
/// Shift of eta of field leg at p = 0 from functions x (order as in system): tadpole with legs 0, 0, q, q.
pub fn shift(p: &Point, terms: &[Term], ix: &[usize], leg: usize, m: &Mesh, x: &[f64], n: [f64; 3]) -> f64 {
    let k = m.z.len(); -terms.iter().filter(|t| t.out == N + leg && t.g.len() == 1).filter_map(|t| ix.iter().position(|j| *j == t.g[0]).map(|j| (t, j))).map(|(t, j)| { let c = t.c[0] + t.c[1] * n[0] + t.c[2] * n[1] + t.c[3] * n[2]; nodes(|z| p.legs(z), 6).iter().map(|(z, w, l)| { let r = l.kind(t.kinds.chars().next().unwrap()); let v = r[1] + (0..3).map(|i| r[i + 2] * p.eta[i]).sum::<f64>(); let b = m.basis(0.5 * z); w * c * v * (0..k).map(|e| b[e] * x[j * k + e]).sum::<f64>() }).sum::<f64>() }).sum::<f64>()
}
/// Newton from random starts: distinct real solutions (not a full enumeration). size - span of the initial values.
pub fn search(q: &roots::Quad, starts: usize, size: f64, th: usize) -> Vec<Vec<f64>> {
    let run = |s0: u64| -> Option<Vec<f64>> { let mut s = s0.wrapping_mul(0x9E3779B97F4A7C15) | 1; let mut r = || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s >> 11) as f64 / (1u64 << 53) as f64 * 2. - 1. }; let amp = size * 10f64.powf(-1.5 * r().abs()); let nk = q.n; let mut x: Vec<f64> = (0..nk).map(|_| amp * r()).collect();
        for _ in 0..60 { let (f, m) = q.at(&x, 1.); let d = roots::solve(m, &f)?; let (a, b) = (d.iter().map(|x| x * x).sum::<f64>().sqrt(), x.iter().map(|x| x * x).sum::<f64>().sqrt()); let h = (2. * (1. + b) / a).min(1.); for (x, d) in x.iter_mut().zip(&d) { *x -= h * d; } if a < 1e-10 * (1. + b) { return Some(x); } } None };
    let v: Vec<Vec<f64>> = std::thread::scope(|sc| { let h: Vec<_> = (0..th).map(|k| { let run = &run; sc.spawn(move || (0..starts).skip(k).step_by(th).filter_map(|i| run(i as u64 + 1)).collect::<Vec<_>>()) }).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() });
    let mut o: Vec<Vec<f64>> = vec![]; for x in v { let n = 1. + x.iter().map(|x| x * x).sum::<f64>().sqrt(); if !o.iter().any(|y| y.iter().zip(&x).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt() < 1e-5 * n) { o.push(x); } } o
}
