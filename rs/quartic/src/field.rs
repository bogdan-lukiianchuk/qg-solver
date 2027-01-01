//! Function l(Y), Y = F^a F^a/4, instead of the single term F^4: L = l(Y) = Y + l_2 Y^2 + l_3 Y^3 + .. (l_2 = 2 f1), the other invariants are dropped.
//! Background F = a e12 + b e34 for one vector; kap = b/a (0 - purely magnetic, F F~ = 0). Flow: 0 = -4 l + (4 + eta_A) Y l' + v(Y) - v(0).
use super::*;
use roots::{ca, cd, cm, cs, C};
/// Quadrature node in 9 modes (5 of spin 2, scalar, 3 transverse photons) at F with Y = 1: h h, h A, gradients of Y; A A = z; g, gt - propagators and rates, ge - part of the photon rate at eta_A.
pub(crate) struct Node { pub w: f64, pub z: f64, pub hh: [[f64; 6]; 6], pub ha: [[f64; 3]; 6], pub gh: [f64; 6], pub ga: [f64; 3], pub g: [f64; 3], pub gt: [f64; 3], pub ge: f64 }
pub struct Field { pub(crate) nodes: Vec<Node>, pub(crate) spect: f64 }
pub(crate) type M4 = [[f64; 4]; 4];
fn outer(a: &[f64; 4], b: &[f64; 4]) -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| 0.5 * (a[i] * b[j] + a[j] * b[i]))) }
/// Modes h at momentum direction n4 and transverse t: 5 of spin 2 and scalar, tr b_i b_j = delta_ij.
pub(crate) fn basis(n4: &[f64; 4], t: &[[f64; 4]; 3]) -> [M4; 6] {
    let r2 = 0.5f64.sqrt(); let dg = |i: usize| outer(&t[i], &t[i]); let add = |a: &M4, x: f64, b: &M4, y: f64| -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| x * a[i][j] + y * b[i][j])) }; let sc = |a: M4, x: f64| a.map(|r| r.map(|v| v * x)); let id: M4 = std::array::from_fn(|i| std::array::from_fn(|j| (i == j) as i32 as f64));
    [sc(outer(&t[0], &t[1]), 2. * r2), sc(outer(&t[0], &t[2]), 2. * r2), sc(outer(&t[1], &t[2]), 2. * r2), add(&dg(0), r2, &dg(1), -r2), add(&add(&dg(0), 1., &dg(1), 1.), 6f64.sqrt().recip(), &dg(2), -2. / 6f64.sqrt()), sc(add(&outer(n4, n4), 1., &id, -0.25), (4f64 / 3.).sqrt())]
}
/// Second variation of Y = F^2/4 on the background f at momentum q n4 and transverse t: h h, h A, gradients in h and A. Modes h - 5 of spin 2 and scalar.
#[allow(clippy::type_complexity)]
pub(crate) fn vertex(f: &M4, n4: &[f64; 4], t: &[[f64; 4]; 3], q: f64) -> ([[f64; 6]; 6], [[f64; 3]; 6], [f64; 6], [f64; 3]) {
    let b = basis(n4, t);
    let ff: M4 = std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|k| f[i][k] * f[j][k]).sum())); let dot = |a: &M4, b: &M4| a.iter().flatten().zip(b.iter().flatten()).map(|(x, y)| x * y).sum::<f64>(); let mm = |a: &M4, b: &M4| -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|k| a[i][k] * b[k][j]).sum())) };
    // Y = F_mr F_ns g^mn g^rs / 4 at g^-1 = 1 - h + h^2/2
    let hh = std::array::from_fn(|i| std::array::from_fn(|j| { let s = mm(&b[i], &b[j]); let u = mm(&mm(&f, &b[j]), &f); 0.5 * dot(&s, &ff) - 0.5 * dot(&b[i], &u) })); // F^T = -F
    let ha = std::array::from_fn(|i| std::array::from_fn(|k| { let mut s = 0.; for m in 0..4 { for n in 0..4 { for r in 0..4 { s -= b[i][m][n] * q * (n4[m] * t[k][r] - n4[r] * t[k][m]) * f[n][r]; } } } s }));
    (hh, ha, std::array::from_fn(|i| -0.5 * dot(&b[i], &ff)), std::array::from_fn(|k| (0..4).map(|m| (0..4).map(|n| q * n4[m] * f[m][n] * t[k][n]).sum::<f64>()).sum()))
}
impl Field {
    /// n - segments in |q|, m - nodes in angle, nv - number of vectors.
    pub fn new(p: &Point, kap: f64, n: usize, m: usize, nv: f64) -> Field { Field::by(&|z| p.legs(z), p.eta, kap, n, m, nv) }
    /// The same with given lines.
    pub fn by(legs: &dyn Fn(f64) -> Legs, e: [f64; 3], kap: f64, n: usize, m: usize, nv: f64) -> Field {
        let s = (2. / (1. + kap * kap)).sqrt(); let mut f = [[0.; 4]; 4]; f[0][1] = s; f[1][0] = -s; f[2][3] = s * kap; f[3][2] = -s * kap; let mut nodes = vec![]; // Y = (a^2 + b^2)/2 = 1
        let gx: Vec<(f64, f64)> = { let g = grid(1); let k = g.len(); g.into_iter().map(|(z, w)| (z.sqrt() / 2.7, w * 16. * PI * PI / (2. * z.powf(1.5) * 2.7))).take(k).collect() }; assert!(m <= gx.len()); // 16 nodes in x = q12^2/q^2 on (0, 1)
        for (z, w) in grid(n) { let l = legs(z); let tot = |r: Rate| r[1] + r[2] * e[0] + r[3] * e[1] + r[4] * e[2];
            for &(x, wx) in &gx { let (c, d, q) = (x.sqrt(), (1. - x).sqrt(), z.sqrt()); let n4 = [c, 0., d, 0.]; let t: [[f64; 4]; 3] = [[0., 1., 0., 0.], [d, 0., -c, 0.], [0., 0., 0., 1.]];
                let (hh, ha, gh, ga) = vertex(&f, &n4, &t, q);
                nodes.push(Node { w: w * wx, z, hh, ha, gh, ga, g: [l.t[0], l.s[0], l.a[0] / z], gt: [l.t[1], l.s[1], tot(l.a) / z], ge: l.a[4] / z }); } }
        Field { nodes, spect: 3. * (nv - 1.) }
    }
    /// Coefficients v_1..v_n of Y^k; l = [l_2, l_3, ..], src - share of the source (v at l = Y) in orders k >= 2.
    pub fn flow(&self, l: &[f64], n: usize, rho: f64) -> Vec<f64> {
        let m = 2 * n + 6; let mut o = vec![0.; n]; // points on the circle |Y| = rho; the upper half is enough
        for k in 0..=m / 2 { let th = 2. * PI * k as f64 / m as f64; let y: C = (rho * th.cos(), rho * th.sin()); let r = { let a = 0.5 * th; (rho.sqrt() * a.cos(), rho.sqrt() * a.sin()) };
            let (mut l1, mut l2, mut pw): (C, C, C) = ((0., 0.), (0., 0.), (1., 0.)); for (i, c) in l.iter().enumerate() { let e = (i + 2) as f64; l2 = ca(l2, (e * (e - 1.) * c * pw.0, e * (e - 1.) * c * pw.1)); pw = cm(pw, y); l1 = ca(l1, (e * c * pw.0, e * c * pw.1)); } // l' - 1, l''
            let lp = ca(l1, (1., 0.)); let (py, l2y) = (y, cm(l2, y)); let mut v: C = (0., 0.);
            for x in &self.nodes { // d ln det (1 + D H) = tr (1 + D H)^-1 dD H
                let mut a = [(0., 0.); 81]; let mut h = [(0., 0.); 81]; let g = |i: usize| if i < 5 { x.g[0] } else if i < 6 { x.g[1] } else { x.g[2] }; let gt = |i: usize| if i < 5 { x.gt[0] } else if i < 6 { x.gt[1] } else { x.gt[2] };
                for i in 0..9 { for j in 0..9 { let e: C = match (i < 6, j < 6) { (true, true) => { let c = ca(cm(lp, py), (0., 0.)); let d = cm(l2y, y); (c.0 * x.hh[i][j] + d.0 * x.gh[i] * x.gh[j], c.1 * x.hh[i][j] + d.1 * x.gh[i] * x.gh[j]) } (false, false) => { let d = x.ga[i - 6] * x.ga[j - 6]; let k = if i == j { x.z } else { 0. }; (l1.0 * k + l2y.0 * d, l1.1 * k + l2y.1 * d) } _ => { let (s, t) = if i < 6 { (i, j - 6) } else { (j, i - 6) }; let c = ca((lp.0 * x.ha[s][t], lp.1 * x.ha[s][t]), (l2y.0 * x.gh[s] * x.ga[t], l2y.1 * x.gh[s] * x.ga[t])); cm(r, c) } };
                    h[i * 9 + j] = e; a[i * 9 + j] = (g(i) * e.0 + (i == j) as i32 as f64, g(i) * e.1); } }
                let mut b = h; for i in 0..9 { for j in 0..9 { b[i * 9 + j].0 *= gt(i); b[i * 9 + j].1 *= gt(i); } } let t = trsolve(&mut a, &mut b); let u = cd((x.gt[2] * x.z * l1.0, x.gt[2] * x.z * l1.1), (1. + x.g[2] * x.z * l1.0, x.g[2] * x.z * l1.1)); v = ca(v, (0.5 * x.w * (t.0 + self.spect * u.0), 0.5 * x.w * (t.1 + self.spect * u.1))); }
            let mult = if k == 0 || 2 * k == m { 1. } else { 2. }; for (j, o) in o.iter_mut().enumerate() { let e = (j + 1) as f64; *o += mult / m as f64 * (v.0 * (e * th).cos() + v.1 * (e * th).sin()) / rho.powi(j as i32 + 1); } }
        o
    }
    /// Tadpole: factor of l_{k+1} in v_k, k = 2..=n (does not depend on the other couplings), and v_k at l = Y.
    pub fn base(&self, n: usize, rho: f64) -> (Vec<f64>, Vec<f64>) { let free = self.flow(&[], n, rho); let c = (2..=n).map(|k| { let mut u = vec![0.; k]; u[k - 1] = 1.; self.flow(&u, k, rho)[k - 1] - free[k - 1] }).collect(); (c, free) }
    /// From a given l_2 - l_3..l_{n+1} from the equations of orders 2..n; solution when truncated at order N - zero of l_{N+1}. src - share of the source (v at l = Y) in orders k >= 2.
    pub fn chain(&self, l2: f64, n: usize, rho: f64, src: f64, base: &(Vec<f64>, Vec<f64>)) -> (Vec<f64>, f64) {
        let mut l = vec![l2]; let mut eta = 0.;
        for k in 2..=n { let v = self.flow(&l, k, rho); if k == 2 { eta = -v[0]; } l.push(-((-4. + k as f64 * (4. + eta)) * l[k - 2] + v[k - 1] - (1. - src) * base.1[k - 1]) / base.0[k - 2]); }
        (l, eta)
    }
}
/// Trace of a^-1 b for 9x9.
pub(crate) fn trsolve(a: &mut [C; 81], b: &mut [C; 81]) -> C {
    let n = 9; let n2 = |a: C| a.0 * a.0 + a.1 * a.1;
    for k in 0..n { let p = (k..n).max_by(|&i, &j| n2(a[i * n + k]).total_cmp(&n2(a[j * n + k]))).unwrap(); if p != k { for j in 0..n { a.swap(p * n + j, k * n + j); b.swap(p * n + j, k * n + j); } } for i in k + 1..n { let f = cd(a[i * n + k], a[k * n + k]); for j in k + 1..n { a[i * n + j] = cs(a[i * n + j], cm(f, a[k * n + j])); } for j in 0..n { b[i * n + j] = cs(b[i * n + j], cm(f, b[k * n + j])); } } }
    let mut t = (0., 0.); for c in 0..n { let mut x = [(0., 0.); 9]; for i in (c..n).rev() { let mut s = b[i * n + c]; for j in i + 1..n { s = cs(s, cm(a[i * n + j], x[j])); } x[i] = cd(s, a[i * n + i]); } t = ca(t, x[c]); } t
}
