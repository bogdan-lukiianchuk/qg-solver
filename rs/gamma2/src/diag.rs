//! Matter loop with external legs: all cyclic orders of vertices, numerators, integral over the loop momentum in dimensional regularization.
//! W = c Tr ln K, K = q^2 + V; contribution of the order with n vertices: c (-1)^{n+1} int d^dq/(2 pi)^d tr(V_n ... V_1) / prod (q + r_i)^2.
//! After Feynman/Schwinger parameters: 1/(16 pi^2) int d alpha sum_M c_M(R) F_{n - 2 - M}(Delta), R = sum alpha_i r_i, Delta = sum alpha_i r_i^2 - R^2.
//! The pole 1/ε (with -γ + ln 4π) is discarded: it is local and generally covariant. The factor 1/(16 pi^2) is taken out.
use crate::{heat::Fk, num::*, poly::*};
pub type R2 = [f64; 2];
/// Matrix polynomial dim x dim by rows; dim = 2 - quaternion (4 components).
#[derive(Clone)]
pub struct Mp { pub dim: usize, pub e: Vec<Poly> }
impl Mp {
    pub fn one(p: Poly) -> Mp { Mp { dim: 1, e: vec![p] } }
    fn nz(p: &Poly) -> bool { p.c.iter().any(|v| *v != 0.) }
    /// Terms of the product: (where, left, right, sign).
    fn mul(&self, b: &Mp) -> Mp { let n = self.dim; let mut e = vec![Poly::zero(0); self.e.len()]; let mut t = |o: usize, i: usize, j: usize, s: f64| { let (x, y) = (&self.e[i], &b.e[j]); if Mp::nz(x) && Mp::nz(y) { x.mul_to(y, s, &mut e[o]); } };
        if n == 2 { for i in 0..4 { t(0, i, i, if i == 0 { 1. } else { -1. }); if i > 0 { let (j, k) = (i % 3 + 1, (i + 1) % 3 + 1); t(i, 0, i, 1.); t(i, i, 0, 1.); t(i, j, k, 1.); t(i, k, j, -1.); } } } else { for i in 0..n { for j in 0..n { for k in 0..n { t(n * i + j, n * i + k, n * k + j, 1.); } } } }
        Mp { dim: n, e } }
    fn tr_mul(&self, b: &Mp) -> Poly { let n = self.dim; let mut s = Poly::zero(0); let mut t = |i: usize, j: usize, c: f64| { let (x, y) = (&self.e[i], &b.e[j]); if Mp::nz(x) && Mp::nz(y) { x.mul_to(y, c, &mut s); } };
        if n == 2 { for i in 0..4 { t(i, i, if i == 0 { 2. } else { -2. }); } } else { for i in 0..n { for k in 0..n { t(n * i + k, n * k + i, 1.); } } } s }
    fn trace(&self) -> Poly { let mut s = Poly::zero(0); if self.dim == 2 { s.add(2., &self.e[0]); } else { for i in 0..self.dim { s.add(1., &self.e[(self.dim + 1) * i]); } } s }
}
/// Cyclic orders: lists of leg subsets, the first contains leg 0.
pub fn orders(nl: usize) -> Vec<Vec<usize>> { orders_from(nl, 2) }
/// The same, but from min vertices: 1 - together with the loop where all legs are in one vertex (needed with a regulator).
pub fn orders_from(nl: usize, min: usize) -> Vec<Vec<usize>> {
    fn go(rest: usize, min: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) { if rest == 0 { if cur.len() >= min { out.push(cur.clone()); } return; } let mut s = rest; while s > 0 { cur.push(s); go(rest ^ s, min, cur, out); cur.pop(); s = (s - 1) & rest; } }
    let full = (1 << nl) - 1; let mut out = vec![]; let rest = full ^ 1; let mut s = rest;
    loop { let mut cur = vec![s | 1]; go(rest ^ s, min, &mut cur, &mut out); if s == 0 { break; } s = (s - 1) & rest; }
    out
}
/// Orders up to reversal and their weights.
pub fn half_orders(nl: usize, min: usize) -> Vec<(Vec<usize>, f64)> { orders_from(nl, min).into_iter().filter_map(|o| { let n = o.len(); if n <= 2 { Some((o, 1.)) } else if o[1] > o[n - 1] { None } else { Some((o, 2.)) } }).collect() }
/// Momenta of the lines of an order: r_0 = 0, r_1, .., r_n = 0.
pub fn lines(k: &[R2], o: &[usize]) -> Vec<R2> { let mut r = vec![[0.; 2]]; let mut acc = 0; for s in o { acc |= s; r.push(std::array::from_fn(|c| (0..k.len()).filter(|i| acc >> i & 1 == 1).map(|i| k[i][c]).sum())); } *r.last_mut().unwrap() = [0.; 2]; r }
pub struct Topo { pub n: usize, pub r: Vec<R2>, pub num: Vec<Poly>, w: Vec<Wick>, f: Vec<(Vec<f64>, Vec<f64>)>, sign: f64 }
/// Vertex of one combination of polarizations: (subset of legs, momentum before, momentum after) without q.
pub type Vfun<'a> = Box<dyn Fn(usize, R2, R2) -> Option<Mp> + 'a>;
/// A channel is a weighted sum of polarization combinations. Returns the topologies with numerators by channel.
/// half - of two orders that turn into each other under reversal, count one with weight 2 (K is symmetric: V^T(q) = V(-q)).
pub fn topologies(k: &[R2], coef: f64, channels: &[Vec<(f64, Vfun)>], half: bool) -> Vec<Topo> {
    let nl = k.len(); let sum = |s: usize| -> R2 { let mut o = [0.; 2]; for i in 0..nl { if s >> i & 1 == 1 { o[0] += k[i][0]; o[1] += k[i][1]; } } o };
    let mut out = vec![];
    for o in orders(nl) {
        let n = o.len(); let mut mult = 1.; if half && n > 2 { if o[1] > o[n - 1] { continue; } mult = 2.; }
        let mut acc = 0; let mut r = vec![[0.; 2]]; for s in &o { acc |= s; r.push(sum(acc)); } r[n] = [0.; 2];
        // a scaleless bubble (both lines with one momentum) is zero at m = 0, see fast
        let num: Vec<Poly> = channels.iter().map(|ch| { let mut t = Poly::zero(0); for (w, f) in ch {
            let v: Option<Vec<Mp>> = (0..n).map(|i| f(o[i], r[i], r[i + 1])).collect(); let Some(v) = v else { continue };
            let half = |a: &[Mp]| -> Mp { let mut m = a[0].clone(); for b in &a[1..] { m = b.mul(&m); } m };   // operator order: the last vertex on the left
            let h = n.div_ceil(2); let p = if n == 1 { v[0].trace() } else { half(&v[h..]).tr_mul(&half(&v[..h])) }; t.add(*w, &p);
        } t }).collect();
        r.pop(); let w: Vec<Wick> = num.iter().map(wick).collect(); let f = w.iter().map(|w| flat(w, 2 * n)).collect();
        out.push(Topo { n, r, num, w, f, sign: mult * coef * if n % 2 == 1 { 1. } else { -1. } });
    }
    out
}
const H: [f64; 6] = [0., 1., 1.5, 11. / 6., 25. / 12., 137. / 60.];
const F: [f64; 6] = [1., 1., 2., 6., 24., 120.];
/// F_j(Delta) and the pole part (factor at 1/ε), j = n - 2 - M.
#[inline] fn fj(j: i32, d: f64, l: f64) -> (f64, f64) { match j { 2 => (1. / (d * d), 0.), 1 => (1. / d, 0.), _ => { let m = (-j) as usize; let q = d.powi(m as i32) / F[m] * if m % 2 == 1 { -1. } else { 1. }; (q * (H[m] - l), q) } } }
/// int_{c0}^{c1} F_j(a + k c) dc and the same for the pole part, j = 2, 1, 0, -1, -2.
fn band(d0: f64, d1: f64, dc: f64, rule: &[(f64, f64)]) -> [(f64, f64); 5] {
    let mut o = [(0., 0.); 5]; if dc <= 0. { return o; }
    if d1 / d0 < 1.6 && d0 / d1 < 1.6 { for (t, w) in rule { let d = d0 + (d1 - d0) * t; let l = d.ln(); for (i, o) in o.iter_mut().enumerate() { let (x, y) = fj(2 - i as i32, d, l); o.0 += w * dc * x; o.1 += w * dc * y; } } return o; }
    let k = dc / (d1 - d0); let (l0, l1) = (d0.ln(), d1.ln());
    o[0].0 = dc / (d0 * d1); o[1].0 = k * (l1 - l0);
    for m in 0..3 { let s = k / F[m] * if m == 1 { -1. } else { 1. }; let g = |d: f64, l: f64| d.powi(m as i32 + 1) / (m + 1) as f64 * (H[m] + 1. / (m + 1) as f64 - l); o[2 + m] = (s * (g(d1, l1) - g(d0, l0)), s * (d1.powi(m as i32 + 1) - d0.powi(m as i32 + 1)) / (m + 1) as f64); }
    o
}
fn dotr(a: R2, b: R2) -> f64 { a[0] * b[0] + a[1] * b[1] }
fn near(a: R2, b: R2) -> bool { (a[0] - b[0]).hypot(a[1] - b[1]) < 1e-12 }
const NB: usize = 64;
type Arr = [f64; NB];
/// Logarithm of a pack: ln d = e ln 2 + 2 atanh((m - 1)/(m + 1)), m in [0.7, 1.42). Only for positive normal numbers.
#[inline(always)] fn lnv(d: &Arr) -> Arr {
    const OFF: u64 = 0x3fe6_a09e_667f_3bcd; const L: f64 = std::f64::consts::LN_2; let mut o = [0.; NB];
    for i in 0..NB { let b = d[i].to_bits().wrapping_sub(OFF); let e = (b as i64) >> 52; let m = f64::from_bits((b & 0x000f_ffff_ffff_ffff).wrapping_add(OFF)); let f = (m - 1.) / (m + 1.); let z = f * f;
        let mut s = 1. / 23.; for k in [21., 19., 17., 15., 13., 11., 9., 7., 5., 3.] { s = z.mul_add(s, 1. / k); }
        // integer in f64 without a slow conversion
        let x = f64::from_bits((e + 0x4338_0000_0000_0000) as u64) - 6755399441055744.; o[i] = x.mul_add(L, 2. * f * z.mul_add(s, 1.)); }
    o
}
/// F_j and pole parts at j = 2, 1, 0, -1, -2 for a pack, with weight w.
#[inline(always)] fn f5v(d: &Arr, w: &Arr, f: &mut [Arr; 5], p: &mut [Arr; 5]) { let l = lnv(d); for e in 0..NB { let (d, l, w) = (d[e], l[e], w[e]); let i = w / d; let g = w * d; let h = 0.5 * g * d; f[0][e] += i / d; f[1][e] += i; f[2][e] -= w * l; f[3][e] += g * (l - 1.); f[4][e] += h * (1.5 - l); p[2][e] += w; p[3][e] -= g; p[4][e] += h; } }
/// Moments of the integral int d alpha R0^i R1^j F_{n-2-M} and the same for the pole, one and the same for all channels and fields; nodes are added in packs of NB.
/// For a parallelogram a node is a segment in c: Delta is linear from d to d1, length dc, the integral over it as in band.
struct Mom<'a> { fk: Option<&'a Fk>, n: usize, k: usize, x: Arr, y: Arr, w: Arr, d: Arr, d1: Arr, dc: Arr, rule: &'a [(f64, f64)], m: (Vec<f64>, Vec<f64>) }
impl Mom<'_> {
    fn new<'a>(n: usize, len: usize, rule: &'a [(f64, f64)], fk: Option<&'a Fk>) -> Mom<'a> { let z = [0.; NB]; Mom { fk, n, k: 0, x: z, y: z, w: z, d: [1.; NB], d1: [1.; NB], dc: z, rule, m: (vec![0.; len], vec![0.; len]) } }
    #[inline(always)] fn push(&mut self, r: R2, d: f64, w: f64) { let k = self.k; self.x[k] = r[0]; self.y[k] = r[1]; self.d[k] = d; self.w[k] = w; self.k += 1; if self.k == NB { self.flush(false); } }
    #[inline(always)] fn seg(&mut self, r: R2, d0: f64, d1: f64, dc: f64, w: f64) { let k = self.k; self.x[k] = r[0]; self.y[k] = r[1]; self.d[k] = d0; self.d1[k] = d1; self.dc[k] = dc; self.w[k] = w; self.k += 1; if self.k == NB { self.flush(true); } }
    fn flush(&mut self, seg: bool) {
        for i in self.k..NB { self.w[i] = 0.; self.d[i] = 1.; self.d1[i] = 1.; self.dc[i] = 0.; } if self.k == 0 { return; }
        let (mut f, mut p) = ([[0.; NB]; 5], [[0.; NB]; 5]);
        if let Some(t) = self.fk { for e in 0..self.k { let (a, b, w) = (self.d[e], self.d1[e], self.w[e]);
            if !seg { let g = t.at(a); let q = w * t.pole; for j in 0..5 { f[j][e] = w * g[j]; } p[2][e] = q; p[3][e] = -q * a; p[4][e] = 0.5 * q * a * a; continue; }
            let w = w * self.dc[e]; let q = w * t.pole; p[2][e] = q; p[3][e] = -0.5 * q * (a + b); p[4][e] = q * (a * a + a * b + b * b) / 6.;
            if (b - a).abs() < 0.4 * (a.min(b) + 0.5) { for (x, v) in self.rule { let g = t.at(a + (b - a) * x); for j in 0..5 { f[j][e] += w * v * g[j]; } } } else { let (g, h) = (t.at(a), t.at(b)); let k = w / (b - a); for j in 0..5 { f[j][e] = k * (g[j + 1] - h[j + 1]); } } }
        } else if !seg { f5v(&self.d, &self.w, &mut f, &mut p); } else {
            let (d0, d1) = (&self.d, &self.d1); let mut far = [false; NB]; let mut any = false; for e in 0..NB { far[e] = d1[e] >= 1.6 * d0[e] || d0[e] >= 1.6 * d1[e]; any |= far[e]; }
            for (t, v) in self.rule { let (mut d, mut w) = ([0.; NB], [0.; NB]); for e in 0..NB { d[e] = d0[e] + (d1[e] - d0[e]) * t; w[e] = v * self.dc[e] * self.w[e]; } f5v(&d, &w, &mut f, &mut p); }
            if any { let (l0, l1) = (lnv(d0), lnv(d1)); for e in 0..NB { if far[e] { let (a, b, l, h) = (d0[e], d1[e], l0[e], l1[e]); let dc = self.dc[e] * self.w[e]; let k = dc / (b - a); let (a2, b2) = (a * a, b * b);
                f[0][e] = dc / (a * b); f[1][e] = k * (h - l); f[2][e] = k * (b * (1. - h) - a * (1. - l)); f[3][e] = -0.5 * k * (b2 * (1.5 - h) + a2 * (l - 1.5)); f[4][e] = k / 6. * (b2 * b * (11. / 6. - h) - a2 * a * (11. / 6. - l)); p[2][e] = dc; p[3][e] = -0.5 * dc * (a + b); p[4][e] = dc * (a2 + a * b + b2) / 6.; } } }
        }
        let (x, y) = (&self.x, &self.y); let sum = |g: &Arr, top: usize, o: &mut [f64]| { let mut g = *g; let mut a = 0; for i in 0..=top { let mut u = g; for j in 0..=top - i { let mut s = [0.; 8]; for c in 0..NB / 8 { for e in 0..8 { s[e] += u[8 * c + e]; } } o[a] += s.iter().sum::<f64>(); a += 1; if j < top - i { for e in 0..NB { u[e] *= y[e]; } } } for e in 0..NB { g[e] *= x[e]; } } a };
        let mut a = 0; for m in 0..=self.n { let (top, i) = (2 * (self.n - m), 4 - self.n + m); if m > 0 && m + 2 >= self.n { sum(&p[i], top, &mut self.m.1[a..]); } a += sum(&f[i], top, &mut self.m.0[a..]); }
        self.k = 0;
    }
}
impl Topo {
    /// Topology with ready coefficients at the moments (quick).
    pub fn ready(k: &[R2], o: &[usize], mult: f64, f: Vec<(Vec<f64>, Vec<f64>)>) -> Topo { let mut r = lines(k, o); r.pop(); let n = o.len(); Topo { n, r, num: vec![], w: vec![], f, sign: if n % 2 == 1 { mult } else { -mult } } }
    #[inline] fn eval(&self, r: R2, f: &dyn Fn(i32) -> (f64, f64), w: f64, o: &mut [f64]) {
        let mut ff = [(0., 0.); 5]; for m in 0..=self.n { ff[m] = f(self.n as i32 - 2 - m as i32); }
        for (o, q) in o.iter_mut().zip(&self.w) { let mut s = 0.; for m in 0..=self.n { let g = &q.reg[m]; if !g.is_zero() { s += g.at(r[0], r[1]) * ff[m].0; } let e = &q.eva[m]; if ff[m].1 != 0. && !e.is_zero() { s -= e.at(r[0], r[1]) * ff[m].1; } } *o += w * self.sign * s; }
    }
    /// Subtraction of the infrared logarithm: numerator at the point r (momentum of the double line zero) with weight w, only M = 0.
    #[inline] fn mom0(&self, r: R2, w: f64, m: &mut (Vec<f64>, Vec<f64>)) { let deg = 2 * self.n; let mut a = 0; let mut x = w; for i in 0..=deg { let mut y = x; for _ in 0..=deg - i { m.0[a] += y; y *= r[1]; a += 1; } x *= r[0]; } }
    /// Direct calculation: n - 1 Feynman parameters on a simplex, m nodes per parameter. The first version, now the reference.
    pub fn slow(&self, m: usize, o: &mut [f64]) {
        if self.n == 2 && near(self.r[0], self.r[1]) { return; }
        let q = ends(m); let mut r = self.r.clone();                          // lines with the same momentum come first
        'o: for i in 0..self.n { for j in 0..i { if near(r[i], r[j]) { let (a, b) = (r[i], r[j]); r.remove(i); r.remove(j); r.insert(0, a); r.insert(0, b); break 'o; } } }
        let mut one = |al: &[f64], w: f64| { let mut rr = [0.; 2]; let mut d = 0.; for (i, a) in al.iter().enumerate() { rr[0] += a * r[i][0]; rr[1] += a * r[i][1]; for j in 0..i { let e = [r[i][0] - r[j][0], r[i][1] - r[j][1]]; d += a * al[j] * dotr(e, e); } }
            let l = d.ln(); self.eval(rr, &|j| fj(j, d, l), w, o); };
        match self.n {
            2 => for (x, y, w) in &q { one(&[*x, *y], *w); },
            3 => for (x, y, w) in &q { for (u, v, z) in &q { one(&[*x, y * u, y * v], w * z * y); } },
            _ => for (x, y, w) in &q { for (u, v, z) in &q { for (s, t, h) in &q { one(&[*x, y * u, y * v * s, y * v * t], w * z * h * y * y * v); } } },
        }
    }
    /// m2 - squared mass in the loop; 0 for the metric, in the cross-check with the photon small and common to all diagrams: it removes the IR logarithms of individual diagrams.
    /// At m2 = 0 in diagrams with a double line the term ~ ln(mass) is subtracted under the integral and added analytically with ln m2 = 0: in the sum of diagrams the coefficient at it is zero (a soft particle does not scatter on the background).
    /// Fast calculation: the numerator depends on the parameters only through R, so one integration is taken analytically; no more than two remain.
    pub fn fast(&self, q: &[(f64, f64, f64)], rule: &[(f64, f64)], m2: f64, o: &mut [f64]) { self.run(q, rule, m2, None, o) }
    /// The same for c Tr f(K) with a function f from fk instead of the logarithm. At D = 0 everything is finite, no IR subtractions are needed, scaleless diagrams are included.
    pub fn reg(&self, q: &[(f64, f64, f64)], rule: &[(f64, f64)], fk: &Fk, o: &mut [f64]) { self.run(q, rule, 0., Some(fk), o) }
    fn run(&self, q: &[(f64, f64, f64)], rule: &[(f64, f64)], m2: f64, fk: Option<&Fk>, o: &mut [f64]) {
        let len = self.f[0].0.len(); let mut bf = Mom::new(self.n, len, rule, fk); let free = fk.is_none();
        let mut pts: Vec<(R2, usize)> = vec![]; for r in &self.r { if let Some(p) = pts.iter_mut().find(|p| near(p.0, *r)) { p.1 += 1; } else { pts.push((*r, 1)); } }
        let del = |a: R2, b: R2| { let e = [a[0] - b[0], a[1] - b[1]]; dotr(e, e) };
        match pts.len() {
            1 => if m2 > 0. || !free { bf.push(pts[0].0, m2, 1.); }
            2 => { let (a, b) = (pts[0], pts[1]); let d2 = del(a.0, b.0); let (a, b) = if b.1 > a.1 { (b, a) } else { (a, b) }; let ir = free && m2 == 0. && a.1 == 2; if ir { self.mom0(a.0, d2.ln() / d2, &mut bf.m); }
                if ir { self.mom0(a.0, -q.iter().map(|(_, y, w)| w / y).sum::<f64>() / d2, &mut bf.m); }
                for (x, y, w) in q { let r = [x * a.0[0] + y * b.0[0], x * a.0[1] + y * b.0[1]]; let d = x * y * d2 + m2; let g = x.powi(a.1 as i32 - 1) * y.powi(b.1 as i32 - 1); bf.push(r, d, w * g); } }
            3 => { pts.sort_by_key(|p| std::cmp::Reverse(p.1)); let (a, b, c) = (pts[0], pts[1], pts[2]); let (ab, ac, bc) = (del(a.0, b.0), del(a.0, c.0), del(b.0, c.0));
                // six triangles (corner, side midpoint, center): at each corner D = rho (G + rho ..), in v everything is smooth
                let ir = free && m2 == 0. && a.1 == 2; let ps = [a.0, b.0, c.0]; let inv: f64 = q.iter().map(|(h, _, w)| w / h).sum();
                for [i, j, k] in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] { for (v, v1, z) in q {
                    let (e, f) = (0.5 * v1 + v / 3., v / 3.); let dd = |i: usize, j: usize| match i + j { 1 => ab, 2 => ac, _ => bc }; let lin = e * dd(i, j) + f * dd(i, k); let ir = ir && i == 0; let k2 = z / 6. / (lin * lin);
                    if ir { self.mom0(a.0, k2 * (lin.ln() - 1. - inv), &mut bf.m); }
                    for (h, _, w) in q { let (y, g) = (h * e, h * f); let x = 1. - y - g; let mut t = [0.; 3]; t[i] = x; t[j] = y; t[k] = g; let r = [t[0] * ps[0][0] + t[1] * ps[1][0] + t[2] * ps[2][0], t[0] * ps[0][1] + t[1] * ps[1][1] + t[2] * ps[2][1]];
                        let d = t[0] * t[1] * ab + t[0] * t[2] * ac + t[1] * t[2] * bc + m2; let g = if a.1 == 2 { t[0] } else { 1. };
                        bf.push(r, d, w * z * h / 6. * g); }
                } } }
            _ => { // parallelogram 0, A, A + B, B: R = a A + b B (from r_0); eight triangles (corner, side midpoint, center)
                let (p, a, b) = (self.r[0], [self.r[1][0] - self.r[0][0], self.r[1][1] - self.r[0][1]], [self.r[3][0] - self.r[0][0], self.r[3][1] - self.r[0][1]]);
                let (a2, b2, k) = (dotr(a, a), dotr(b, b), 2. * dotr(a, b));
                for (u, _, w) in q { for (s, _, z) in q { for side in 0..8 {
                    // distances to the sides of the square: x = a, x1 = 1 - a, y = b, y1 = 1 - b
                    let (n, t) = (0.5 * u, 0.5 * u * s); let (n, t) = if side & 1 == 0 { (n, t) } else { (t, n) }; let (x, x1) = if side & 2 == 0 { (n, 1. - n) } else { (1. - n, n) }; let (y, y1) = if side & 4 == 0 { (t, 1. - t) } else { (1. - t, t) };
                    // alpha_2 = c from max(0, a + b - 1) to min(a, b); alpha_1 = a - c, alpha_3 = b - c, alpha_0 = 1 - a - b + c
                    let g = |c: f64| { let (a1, a3, a0) = (x - c, y - c, 1. - x - y + c); a0 * a1 * a2 + a0 * a3 * b2 + a0 * c * (a2 + b2 + k) + a1 * c * b2 + c * a3 * a2 + a1 * a3 * (a2 + b2 - k) + m2 };
                    let (c0, c1) = ((y - x1).max(0.), x.min(y)); let dc = x.min(y).min(x1).min(y1);
                    let r = [p[0] + x * a[0] + y * b[0], p[1] + x * a[1] + y * b[1]];
                    bf.seg(r, g(c0), g(c1), dc, w * z * 0.25 * u);
                } } }
            }
        }
        bf.flush(pts.len() > 3); let mm = bf.m;
        for (o, (a, b)) in o.iter_mut().zip(&self.f) { *o += self.sign * (a.iter().zip(&mm.0).map(|(x, y)| x * y).sum::<f64>() - b.iter().zip(&mm.1).map(|(x, y)| x * y).sum::<f64>()); }
    }
}
#[cfg(test)]
mod tests { use super::*;
    #[test]
    fn counts() { let o = orders(4); let n = |k| o.iter().filter(|x| x.len() == k).count(); assert_eq!([n(2), n(3), n(4)], [7, 12, 6]); }
    #[test]
    fn logs() { for i in 0..4000 { let x = 10f64.powf(-12. + 0.006 * i as f64) * (1. + 1e-3 * (i % 7) as f64); let y = lnv(&[x; NB])[5]; assert!((y - x.ln()).abs() <= 4e-16 * x.ln().abs().max(1.), "{x} {y} {}", x.ln()); } }
    /// int_{c0}^{c1} F_j: analytically and by quadrature.
    #[test]
    fn band_vs_quadrature() { let r = gl(10, 0., 1.); let q = gl(60, 0., 1.); for (a, b) in [(0.3, 0.31), (0.3, 2.), (1.7, 0.2)] { let v = band(a, b, 0.4, &r); for i in 0..5 { let s = q.iter().fold((0., 0.), |s, (t, w)| { let d: f64 = a + (b - a) * t; let f = fj(2 - i as i32, d, d.ln()); (s.0 + 0.4 * w * f.0, s.1 + 0.4 * w * f.1) }); assert!((v[i].0 - s.0).abs() < 1e-11 * (1. + s.0.abs()) && (v[i].1 - s.1).abs() < 1e-12, "{a} {b} {i} {v:?} {s:?}"); } } }
}
