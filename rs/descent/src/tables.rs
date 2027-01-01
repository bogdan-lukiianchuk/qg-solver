//! Preparation of the engine tables from raw kernels: projectors, divided differences, regulator.
//! Basis: in flat order Delta on the TT and S blocks has only the levels 0 and q_j^2, and the eigenprojectors are TT and S themselves, so no diagonalization is needed.
//! A function of the operator is linear in 20 numbers (f, f[,], f[,,] on the levels), the matrices at them are common to all functions and are computed once per point.
use crate::engine::*;
use std::ops::{Add, Mul, Sub};

// ---------- complex numbers and functions
#[derive(Clone, Copy, Debug)]
pub struct C(pub f64, pub f64);
impl Add for C { type Output = C; fn add(self, o: C) -> C { C(self.0 + o.0, self.1 + o.1) } }
impl Sub for C { type Output = C; fn sub(self, o: C) -> C { C(self.0 - o.0, self.1 - o.1) } }
impl Mul for C { type Output = C; fn mul(self, o: C) -> C { C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0) } }
impl C {
    fn r(x: f64) -> C { C(x, 0.) }
    pub fn k(self, a: f64) -> C { C(self.0 * a, self.1 * a) }
    pub fn inv(self) -> C { let n = self.0 * self.0 + self.1 * self.1; C(self.0 / n, -self.1 / n) }
    pub fn exp(self) -> C { let e = self.0.exp(); if self.1 == 0. { C(e, 0.) } else { let (s, c) = self.1.sin_cos(); C(e * c, e * s) } }
    fn pow(self, n: i32) -> C { (0..n).fold(C(1., 0.), |a, _| a * self) }
}
const PO: [f64; 4] = [3., 9., 27., 80.];
const GA: [(f64, f64); 8] = [(0., 2.5), (0., 4.5), (0., 7.), (0., 10.), (4., 1.8), (6., 2.2), (8.5, 3.), (12., 4.)];   // center, width; the last four only in set 13
const OLD: usize = if cfg!(feature = "nodal") { 9 } else { NB };
#[cfg(not(test))]
pub fn nodes() -> &'static Nodal { NODAL.get().expect("nodes are not set") }
#[cfg(test)]
pub fn nodes() -> &'static Nodal { NODAL.get_or_init(|| { let v = sample(NB); Nodal::new(&v) }) }
/// Nodes for tests at any number of functions: the working grids, truncated from above.
#[cfg(test)]
pub fn sample(n: usize) -> Vec<f64> {
    let long = [0.2, 0.3, 0.4, 0.5, 0.65, 0.8, 0.9, 1., 1.12, 1.25, 1.42, 1.6, 1.8, 2., 2.25, 2.5, 2.8, 3., 3.2, 3.4, 3.6, 3.9, 4.2, 4.45, 4.7, 5.1, 5.5, 6.2, 6.8, 7.5, 8.5, 10., 12., 14., 17., 20., 24.].map(|p: f64| p * p);
    let mut v = match n { 0..=13 => vec![0., 0.25, 0.4225, 0.64, 1., 1.5625, 2.56, 4., 6.25, 10.24, 17.64, 30.25, 56.25], 14..=20 => vec![0., 0.25, 0.4225, 0.64, 1., 1.5625, 2.56, 3.24, 4., 6.25, 7.84, 9., 10.24, 11.56, 12.96, 15.21, 17.64, 22.09, 30.25, 56.25], 21..=24 => vec![0., 0.25, 0.4225, 0.64, 1., 1.5625, 2.56, 3.24, 4., 6.25, 7.84, 9., 10.24, 11.56, 12.96, 15.21, 17.64, 22.09, 26.01, 30.25, 38.44, 46.24, 56.25, 100.], _ => std::iter::once(0.).chain(long).collect() }; if n > v.len() { v.extend([0.73, 1.06, 1.18, 1.33, 1.5, 1.7, 1.9, 2.1, 2.4, 2.65, 4.05, 4.9, 5.85, 9.2, 11., 13.].map(|p: f64| p * p)[..n - v.len()].iter()); v.sort_by(f64::total_cmp); } assert!(n <= v.len()); v.truncate(n); v
}
/// phi_i(z) and phi_i'(z).
#[inline]
fn bas(z: C, f: &mut [C; NB], d: &mut [C; NB]) {
    if cfg!(feature = "nodal") { return nodes().bas(z, f, d); }
    let (mut a, mut b) = ([C(0., 0.); OLD], [C(0., 0.); OLD]); old(z, &mut a, &mut b); f[..OLD].copy_from_slice(&a); d[..OLD].copy_from_slice(&b);
}
/// Last set function and continuation beyond the edge. Last - the function of the last node stands at the node itself: in the sparse tail the set then oscillates between nodes, the second derivative there is wrong severalfold.
/// Line - instead of it a linear t (default; the former edge - QG_EDGE=last): the tail error is 10-10^4 times smaller, near zero the same; beyond the edge the function goes almost straight in t. Fall(p) - falloff z^-p (QG_FALL=p; QG_HOLD=1 - p = 0).
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Edge { Last, Line, Fall(f64) }
/// Nodal set: phi_0 = 1 (at QG_FALL falls off beyond the edge), phi_i = phi_0 + l_i, where l_i equals 1 at node z_i and 0 at the others. Then phi_i(0) = 1, coefficient i is C(z_i) - C(0), and the equation is required at each node.
/// l_i are assembled from the functions (1 + ((t - t_j)/h)^2)^{1/2}, t = z/(z + L), and a constant.
/// Local set (low > 0): t = ln((1 + z/low) / (1 + z/L)), each node has its own width, h mean steps to the neighbors. With a common width the nodes near zero are hundreds of times closer than h, and the functions there are not local: a change of C at node 0.1 changed 2 z dC/dz at p = 1-4 by 1-3 without decay, and for solutions with C steep near zero the left-hand side went in teeth at all nodes (300 in S_C). In the local set the response there is 1e-5, and the largest weight is 3e3 instead of 5e6. Poles replace the functions of the first nodes here too: four (down to 0.025) hardly spoil the response, 1e-3.
pub struct Nodal { pub t: Vec<f64>, /** the nodes themselves */ pub zn: Vec<f64>, pub w: Vec<Vec<f64>>, pub l: f64, pub h: f64, /** 0 - common width h in t = z/(z + l) */ pub low: f64, /** function widths */ pub hs: Vec<f64>, pub edge: Edge, pub pole: Vec<f64>, exact: crate::dw::Basis }
thread_local! { /// The set is computed in double precision; turned on in the threads preparing the spheres. QG_DD=0 - the former calculation, for comparison.
    static EXACT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) }; }
pub fn is_exact() -> bool { EXACT.with(|e| e.get()) }
pub fn exact(on: bool) { EXACT.with(|e| e.set(on)); }
pub static NODAL: std::sync::OnceLock<Nodal> = std::sync::OnceLock::new();
/// L, h and low; changed by the environment variable QG_NODAL="L,h" or, for the local set, "L,h,low" (working values 8,2,0.002; with a width of one step, h = 1, the engine gives false solutions, probably because of the q grid: a miss at p = 0.15 of up to 430).
fn shape() -> (f64, f64, f64) { std::env::var("QG_NODAL").map_or((8., if NB > 20 { 0.05 } else { 0.1 }, 0.), |v| { let v: Vec<f64> = v.split(',').map(|x| x.trim().parse().expect("QG_NODAL: L,h or L,h,low")).collect(); assert!(v.len() == 2 || v.len() == 3 && v[2] > 0. && v[2] < v[0], "QG_NODAL: L,h or L,h,low"); (v[0], v[1], v.get(2).copied().unwrap_or(0.)) }) }
/// Widths of the functions at nodes t: common h or h mean steps to the neighbors.
pub(crate) fn widths(t: &[f64], h: f64, low: f64) -> Vec<f64> { let n = t.len(); (0..n).map(|j| if low > 0. { let (a, b) = (j.saturating_sub(1), (j + 1).min(n - 1)); h * (t[b] - t[a]) / (b - a) as f64 } else { h }).collect() }
/// Poles a: instead of the roots of the first nodes, 1/(1 + z/a) stand in the set. D of solutions falls near zero as b/(1 + z/0.3), and roots of width h ~ 0.4 in z convey it poorly: on 42 nodes the second derivatives of D at widths 0.05 and 0.07 differed by 12-28 %, with poles by 0.2-3 %. The number of functions and the nodes are the same. Do not put a pole closer than 0.3: the circle of differences (small) will shrink, and the spheres will lose accuracy. QG_POLES="0.3,0.6", empty - roots only.
pub fn poles() -> Vec<f64> { std::env::var("QG_POLES").map_or(if NB > 20 && shape().2 == 0. { vec![0.3, 0.6] } else { vec![] }, |v| v.split(',').filter(|x| !x.trim().is_empty()).map(|x| { let a: f64 = x.trim().parse().expect("QG_POLES - comma-separated numbers"); assert!(a > 0., "a pole must lie at z < 0"); a }).collect()) }
/// Support points beyond the last node z; the last one is "infinity" (z / (z + L) = 1 - 1e-8). It alone is not enough: between the edge and it the function sags.
pub fn beyond(z: f64) -> [f64; 3] { [1.4 * z, 2.5 * z, 1e9] }
pub(crate) fn sat() -> f64 { static S: std::sync::OnceLock<f64> = std::sync::OnceLock::new(); *S.get_or_init(|| std::env::var("QG_SAT").map_or(0., |v| v.parse().unwrap())) }
/// x = ln((1 + z/low) / (1 + z/l)) and dx/dz; ln - without loss of digits near z = 0.
fn axis(z: C, l: f64, low: f64) -> (C, C) {
    let ln = |a: f64| { let (x, y) = (z.0 / a, z.1 / a); C(0.5 * (2. * x + x * x + y * y).ln_1p(), y.atan2(1. + x)) }; ((ln(low) - ln(l)), ((z + C::r(low)) * (z + C::r(l))).inv().k(l - low))
}
impl Nodal {
    /// zn - nodes, the first equals zero. QG_HOLD=1: beyond the last node the functions go smoothly to the value at it; QG_FALL=p: they fall as z^-p; without this they continue with the slope at the edge and may change sign.
    pub fn new(zn: &[f64]) -> Nodal { Nodal::build(zn, shape(), { let is = |n: &str, x: &str| std::env::var(n).is_ok_and(|v| v == x); let fall = std::env::var("QG_FALL").ok().map(|v| v.parse().unwrap()).or(is("QG_HOLD", "1").then_some(0.)); assert!(fall.is_none() || !is("QG_EDGE", "line"), "QG_EDGE and QG_FALL together"); if let Some(p) = fall { Edge::Fall(p) } else if is("QG_EDGE", "last") { Edge::Last } else { Edge::Line } }, &poles()) }
    /// Set of roots only.
    pub fn with(zn: &[f64], lh: (f64, f64), edge: Edge) -> Nodal { Nodal::build(zn, (lh.0, lh.1, 0.), edge, &[]) }
    pub fn build(zn: &[f64], (l, h, low): (f64, f64, f64), edge: Edge, pole: &[f64]) -> Nodal {
        let basis = crate::dw::Basis::with(zn, (l, h, low), edge, pole); let mut zn = zn.to_vec(); if let Edge::Fall(_) = edge { zn.extend(beyond(zn[zn.len() - 1])); }
        let n = zn.len(); assert!(zn[0] == 0.); let t: Vec<f64> = zn.iter().map(|z| if low > 0. { axis(C::r(*z), l, low).0 .0 } else { z / (z + l) }).collect(); let hs = widths(&t, h, low);
        let a: Vec<Vec<f64>> = (0..n).map(|j| t.iter().zip(&zn).map(|(x, z)| if j == 0 { 1. } else if j <= pole.len() { 1. / (1. + z / pole[j - 1]) } else if edge == Edge::Line && j == n - 1 { x / hs[j] } else { (1. + ((x - t[j]) / hs[j]).powi(2)).sqrt() }).collect()).collect();   // row j - function j at the nodes
        let mut w: Vec<Vec<f64>> = (0..n).map(|i| { let mut m: Vec<Vec<f64>> = (0..n).map(|k| (0..n).map(|j| a[j][k]).collect()).collect(); let mut e: Vec<f64> = (0..n).map(|k| if k == i { 1. } else { 0. }).collect(); crate::num::solve(&mut m, &mut e); e }).collect(); if edge != Edge::Last { w = basis.weights(); } let big = w.iter().flatten().fold(0f64, |a, x| a.max(x.abs())); if big > 1e7 { eprintln!("nodal set: weights up to {big:.0e}, in ordinary precision {:.0e} is lost; width h = {h} is too large for these nodes (QG_NODAL)", big * 1.1e-16); } Nodal { t, zn, w, l, h, low, hs, edge, pole: pole.to_vec(), exact: basis }
    }
    /// Function values at real z: for transferring the state to other nodes.
    pub fn at(&self, z: f64) -> Vec<f64> { let n = self.w.len(); let (mut f, mut d) = (vec![C(0., 0.); n], vec![C(0., 0.); n]); self.bas(C(z, 0.), &mut f, &mut d); f.iter().map(|x| x.0).collect() }
    /// Argument saturation beyond the edge: (z_N, e), if it is on and z is beyond z_N.
    pub fn cap(&self, z: f64) -> Option<(f64, f64)> { let e = sat(); let zn = self.zn[self.w.len() - 1]; (e > 0. && z > zn).then_some((zn, e)) }
    fn bend(&self, z: C) -> (C, f64) { let e = sat(); let zn = self.zn[self.w.len() - 1]; if e > 0. && z.1 == 0. && z.0 > zn { let q = (zn / z.0).powf(1. / e); (C(zn * (1. + e * (1. - q)), 0.), q * zn / z.0) } else { (z, 1.) } }
    /// Beyond the last node z_N the argument saturates: z -> z_N (1 + e (1 - (z_N/z)^(1/e))), e = QG_SAT. At the nodes and between them the set is the former one.
    fn bas(&self, z: C, f: &mut [C], d: &mut [C]) {
        let (z, k) = self.bend(z);
        if EXACT.with(|e| e.get()) { self.exact.at(z, f, d) } else { self.plain(z, f, d) } if k != 1. { for d in d.iter_mut() { *d = d.k(k); } }
    }
    /// Four sums over j (value and derivative, real and imaginary parts) go in lanes of four sets.
    pub(crate) fn plain(&self, z: C, f: &mut [C], d: &mut [C]) {
        const M: usize = crate::dw::MOST; let n = self.t.len(); assert!(n <= M); let (t, dt) = if self.low > 0. { axis(z, self.l, self.low) } else { let q = (z + C::r(self.l)).inv(); (z * q, (q * q).k(self.l)) };
        let (mut a, mut b, mut c, mut e) = ([0f64; M], [0f64; M], [0f64; M], [0f64; M]);
        let (mut tj, mut ih) = ([0f64; M], [1f64; M]); tj[..n].copy_from_slice(&self.t); for (i, h) in ih.iter_mut().zip(&self.hs) { *i = 1. / h; }
        for i in 0..M { let (x, y) = ((t.0 - tj[i]) * ih[i], t.1 * ih[i]); let (u, v) = (1. + x * x - y * y, 2. * x * y); let re = (0.5 * ((u * u + v * v).sqrt() + u)).sqrt(); let im = 0.5 * v / re; let m = 1. / (re * re + im * im); let (g, h) = ((x * re + y * im) * m, (y * re - x * im) * m); a[i] = re; b[i] = im; c[i] = (g * dt.0 - h * dt.1) * ih[i]; e[i] = (g * dt.1 + h * dt.0) * ih[i]; }
        for (i, p) in self.pole.iter().enumerate() { let q = (C(1., 0.) + z.k(1. / p)).inv(); let v = (q * q).k(-1. / p); a[i + 1] = q.0; b[i + 1] = q.1; c[i + 1] = v.0; e[i + 1] = v.1; }
        if self.edge == Edge::Line { let h = ih[n - 1]; a[n - 1] = t.0 * h; b[n - 1] = t.1 * h; c[n - 1] = dt.0 * h; e[n - 1] = dt.1 * h; }
        a[0] = 1.; b[0] = 0.; c[0] = 0.; e[0] = 0.; f[0] = C(1., 0.); d[0] = C(0., 0.);
        for i in (!matches!(self.edge, Edge::Fall(_)) as usize)..self.w.len() {
            let w = &self.w[i][..n]; let mut o = [[0f64; 4]; 4]; let k = n / 4 * 4;
            for j in (0..k).step_by(4) { let wj: &[f64; 4] = w[j..j + 4].try_into().unwrap(); for (o, g) in o.iter_mut().zip([&a, &b, &c, &e]) { let g: &[f64; 4] = g[j..j + 4].try_into().unwrap(); for l in 0..4 { o[l] = wj[l].mul_add(g[l], o[l]); } } }
            let s: [f64; 4] = std::array::from_fn(|v| { let g = [&a, &b, &c, &e][v]; o[v].iter().sum::<f64>() + (k..n).map(|j| w[j] * g[j]).sum::<f64>() });
            f[i] = C(1. + s[0], s[1]); d[i] = C(s[2], s[3]);
        }
    }
    /// Smallest distance from the axis to the singular points of the functions in fractions of z + low. Points: z = (e - 1) / (1/low - e/l), e = exp(t_j +- i h_j).
    fn room(&self) -> f64 {
        let n = self.w.len(); let far: Vec<C> = (1 + self.pole.len()..n - (self.edge == Edge::Line) as usize).map(|j| { let e = C(self.t[j], self.hs[j]).exp(); (e - C::r(1.)) * (C::r(1. / self.low) - e.k(1. / self.l)).inv() }).chain(self.pole.iter().map(|a| C(-a, 0.))).collect(); let top = 2. * self.zn[self.zn.len() - 1];
        (0..=2000).map(|i| { let z = self.low * ((top / self.low).ln_1p() * i as f64 / 2000.).exp_m1(); far.iter().map(|s| (s.0 - z).hypot(s.1)).fold(f64::INFINITY, f64::min) / (z + self.low) }).fold(f64::INFINITY, f64::min)
    }
    /// Coefficients by the values at the nodes.
    pub fn coef(v: &[f64]) -> Vec<f64> { let mut o: Vec<f64> = v.iter().map(|x| x - v[0]).collect(); o[0] = v[0] - o[1..].iter().sum::<f64>(); o }
}
/// The former set at real z.
pub fn phi_old(z: f64) -> [f64; OLD] { let mut f = [C(0., 0.); OLD]; let mut d = f; old(C(z, 0.), &mut f, &mut d); f.map(|x| x.0) }
fn old(z: C, f: &mut [C; OLD], d: &mut [C; OLD]) {
    f[0] = C(1., 0.); d[0] = C(0., 0.);
    for (i, m) in PO.iter().enumerate() { let q = (C(1., 0.) + z.k(1. / m)).inv(); f[1 + i] = q; d[1 + i] = (q * q).k(-1. / m); }
    for i in 0..OLD - 5 { let (c, a) = GA[i]; let y = (z - C::r(c)).k(1. / a); let e = (y * y).k(-1.).exp(); f[5 + i] = e; d[5 + i] = (e * y).k(-2. / a); }
}
impl Set {
    /// Coefficients at w z and C z^2 for the scalar in this gauge (at -1 for u).
    pub fn scalar(&self) -> [f64; 2] { let m = crate::asym::scalar_mode(self.b); [m[1], m[2]] }
    /// Regulator at real z: P and P'.
    pub fn reg(&self, z: f64) -> [f64; 2] { let (p, d) = self.reg.p(C::r(z)); [p.0, d.0] }
}
/// phi_i and phi_i' at real z.
fn re(z: f64) -> ([f64; NB], [f64; NB]) { let mut f = [C(0., 0.); NB]; let mut d = f; bas(C(z, 0.), &mut f, &mut d); (f.map(|x| x.0), d.map(|x| x.0)) }
pub fn phi(z: f64) -> [f64; NB] { re(z).0 }
pub fn dphi(z: f64) -> [f64; NB] { re(z).1 }
/// Regulator P(z) = z + a [(1 - l) e^{-z^n} + l e^{-z^3}].
#[derive(Clone, Copy, PartialEq)]
struct Reg { a: f64, n: i32, l: f64 }
impl Reg {
    fn e(&self, z: C) -> (C, C) { let f = |n| z.pow(n).k(-1.).exp(); (f(self.n), if self.l != 0. { f(3) } else { C(0., 0.) }) }
    fn p(&self, z: C) -> (C, C) {                                // P and P'
        let (e, g) = self.e(z); let (l, n) = (self.l, self.n);
        (z + (e.k(1. - l) + g.k(l)).k(self.a), C(1., 0.) - ((z.pow(n - 1) * e).k((1. - l) * n as f64) + (z * z * g).k(3. * l)).k(self.a))
    }
    fn w(&self, z: C) -> C {                                     // (2 r - 2 z r')/P
        let (e, g) = self.e(z); let l = self.l; let o = C(1., 0.);
        let d = ((e * (o + z.pow(self.n).k(self.n as f64))).k(1. - l) + (g * (o + z.pow(3).k(3.))).k(l)).k(2. * self.a);
        d * self.p(z).0.inv()
    }
}
pub const NF: usize = 2 * (NB + 1);
/// For K = k1 z (w) and K_i = k2 phi_i z^2: first 4 rho - 2 z rho', then rho, rho = K(P(z)) - K(z).
fn rho(r: &Reg, k1: f64, k2: f64, z: C, o: &mut [C; NF]) {
    let (p, pp) = r.p(z);
    let zero = [C(0., 0.); NB];
    let (mut fz, mut dz, mut fp, mut dp) = (zero, zero, zero, zero);
    bas(z, &mut fz, &mut dz); bas(p, &mut fp, &mut dp);
    let x = (p - z).k(k1);
    o[NB + 1] = x; o[0] = x.k(4.) - (z * (pp - C(1., 0.))).k(2. * k1);
    for i in 0..NB {
        let kp = |f: C, d: C, z: C| (f * z).k(2.) + d * z * z;
        let x = (fp[i] * p * p - fz[i] * z * z).k(k2);
        o[NB + 2 + i] = x; o[1 + i] = x.k(4.) - (z * (kp(fp[i], dp[i], p) * pp - kp(fz[i], dz[i], z))).k(2. * k2);
    }
}
// ---------- divided differences: at close arguments - Cauchy integral over a circle of radius 0.4 (48 points, by symmetry 24 suffice)
const RAD: f64 = 0.4;
/// Argument closeness threshold.
const NEAR: f64 = 0.15;
/// The singular points of the nodal set lie L h from the axis near z = 0, the poles at a. The circle must not capture them: its factor is at most GROWTH (z + a) for the nearest pole (radius 0.6 of the distance to it) and the limit cap. One factor for the whole axis at a < 0.3 left close arguments outside the circle: with a pole of 0.005 the differences lost digits, and the trace at p = 0.02 erred by 1e-9.
fn bounds() -> (f64, f64) { static S: std::sync::OnceLock<(f64, f64)> = std::sync::OnceLock::new(); *S.get_or_init(|| if cfg!(feature = "nodal") { let n = nodes(); if n.low > 0. { return (n.low, 1.); } (n.pole.iter().fold(f64::INFINITY, |m, a| m.min(*a)), (n.pole.iter().fold(n.l * n.h, |m, a| m.min(a.max(FAR))) / 0.8).min(1.)) } else { (f64::INFINITY, 1.) }) }
/// Poles farther than FAR do not change the radius along the axis.
const FAR: f64 = 0.3;
const GROWTH: f64 = 1.5;
/// In the local set the singular points lie away from the whole axis: t_j +- i h_j, that is, at a distance r (z + low), r >= 0.1. Their circle also takes no farther than 0.6 of the distance.
fn growth() -> f64 { static S: std::sync::OnceLock<f64> = std::sync::OnceLock::new(); *S.get_or_init(|| if cfg!(feature = "nodal") && nodes().low > 0. { GROWTH * nodes().room() } else { GROWTH }) }
fn reach(z: f64) -> f64 { let (a, cap) = bounds(); if graded() { (growth() * (z + a)).min(cap) } else { cap } }
/// Closeness threshold in fractions of the circle factor: at variable radius twice as wide, because subtraction loses digits as 1/threshold^2.
fn close() -> f64 { if graded() { 2. * NEAR } else { NEAR } }
/// Whether there is a pole closer than FAR: then the circle radii differ.
pub(crate) fn graded() -> bool { bounds().0 < FAR }
/// Points of the unit semicircle.
fn ring(n: usize) -> Vec<(f64, f64)> { (0..n).map(|k| { let (s, c) = (std::f64::consts::PI * (k as f64 + 0.5) / n as f64).sin_cos(); (c, s) }).collect() }
fn on(t: &(f64, f64), k: f64) -> C { C(k * RAD * t.0, k * RAD * t.1) }
/// Points on the semicircle: own and common. phi(P(z)) sometimes has a singularity at 1.45 radii, and 24 points there suffice only for 1e-8.
const OWN: usize = 24;
const ALL: usize = 48;
/// Values at points, on circles and first-order differences are memorized: one table row has only five arguments, and tens of combinations.
struct Dd<const N: usize, F: Fn(C, &mut [C; N])> { f: F, th: Vec<(f64, f64)>, /** circle factor: one for the whole axis or reach */ k: Option<f64>, near: f64, /** common circles instead of own */ all: Option<std::sync::Arc<Rings<N>>>, v0: Seen<u64, [f64; N]>, v1: Seen<[u64; 2], [f64; N]>, rg: Seen<u64, Vec<[C; N]>> }
/// Circles with common centers: the same for all points, momenta and threads. The center is shifted from the middle of the arguments by no more than 0.06 k, they remain within 0.15 k of it (0.26 k where the closeness threshold is twice as wide) at radius 0.4 k. Where k grows (up to m0, n0 steps), the centers are a (e^(i d) - 1), further a grid with step step.
struct Rings<const N: usize> { step: f64, a: f64, m0: f64, n0: usize, v: Vec<std::sync::OnceLock<Vec<[C; N]>>> }
impl<const N: usize> Rings<N> {
    /// Step of the center grid in ln(z + a), one twelfth of the circle factor.
    fn d() -> f64 { growth() / 12. }
    fn make() -> std::sync::Arc<Self> { let (a, cap) = bounds(); let n0 = if graded() { ((cap / (growth() * a)).ln() / Self::d()).ceil().max(0.) as usize } else { 0 }; let m0 = if n0 > 0 { a * (n0 as f64 * Self::d()).exp_m1() } else { 0. }; std::sync::Arc::new(Rings { step: 0.1 * cap, a, m0, n0, v: (0..16384).map(|_| Default::default()).collect() }) }
    fn center(&self, i: usize) -> f64 { if i < self.n0 { self.a * (i as f64 * Self::d()).exp_m1() } else { self.m0 + (i - self.n0) as f64 * self.step } }
    /// Number of the nearest circle.
    fn at(&self, m: f64) -> Option<usize> { debug_assert!(m >= 0., "middle of the arguments {m:e}"); if m < 0. { return ((m / self.step).round() >= 0.).then_some(0); } let i = if m < self.m0 { ((m / self.a).ln_1p() / Self::d()).round() } else { self.n0 as f64 + ((m - self.m0) / self.step).round() }; ((i as usize) < self.v.len()).then_some(i as usize) }
}
/// Circles of the function set, always with double precision. There is one nodal set per program, therefore one set of circles too.
fn rings_phi() -> std::sync::Arc<Rings<NB>> { static S: std::sync::OnceLock<std::sync::Arc<Rings<NB>>> = std::sync::OnceLock::new(); S.get_or_init(Rings::make).clone() }
/// Circles of the regulator rho(r, 1, 1). The last four regulators are remembered: in a walk in a the former ones are no longer needed.
fn rings_rho(r: &Reg) -> std::sync::Arc<Rings<NF>> { type Kept = Vec<(Reg, std::sync::Arc<Rings<NF>>)>; static S: std::sync::Mutex<Kept> = std::sync::Mutex::new(vec![]); let mut s = S.lock().unwrap(); if let Some(e) = s.iter().find(|e| e.0 == *r) { return e.1.clone(); } let n = Rings::make(); if s.len() > 3 { s.remove(0); } s.push((*r, n.clone())); n }
type Seen<K, V> = std::cell::RefCell<Vec<(K, V)>>;
fn memo<K: PartialEq + Copy, V, R>(m: &Seen<K, V>, k: K, new: impl FnOnce() -> V, get: impl FnOnce(&V) -> R) -> R {
    if let Some(e) = m.borrow().iter().find(|e| e.0 == k) { return get(&e.1); }
    let v = new(); let r = get(&v); let mut m = m.borrow_mut(); if m.len() < 64 { m.push((k, v)); } r   // the spheres have thousands of arguments, they have their own memory there
}
impl<const N: usize, F: Fn(C, &mut [C; N])> Dd<N, F> {
    fn new(f: F) -> Self { Dd { k: None, near: close(), th: ring(if graded() { ALL } else { OWN }), ..Dd::sized(f, 1.) } }
    fn sized(f: F, k: f64) -> Self { Dd { f, th: ring(OWN), k: Some(k), near: NEAR, all: None, v0: Default::default(), v1: Default::default(), rg: Default::default() } }
    /// The same with common circles: f must be the function for which they were set up.
    fn shared(f: F, all: std::sync::Arc<Rings<N>>) -> Self { Dd { all: Some(all), th: ring(ALL), ..Dd::new(f) } }
    fn size(&self, m: f64) -> f64 { self.k.unwrap_or_else(|| reach(m)) }
    fn d0(&self, x: f64) -> [f64; N] { memo(&self.v0, x.to_bits(), || { let mut o = [C(0., 0.); N]; (self.f)(C::r(x), &mut o); o.map(|v| v.0) }, |v| *v) }
    fn sum(&self, m: f64, x: &[f64], v: &[[C; N]]) -> [f64; N] { let k = self.size(m);
        let mut s = [0f64; N]; for (t, o) in self.th.iter().zip(v) { let t = &on(t, k); let g = *t * x.iter().fold(C(1., 0.), |a, x| a * (C::r(m - x) + *t)).inv(); for (s, o) in s.iter_mut().zip(o) { *s += o.0 * g.0 - o.1 * g.1; } } s.map(|v| v / self.th.len() as f64)
    }
    fn cauchy(&self, m: f64, x: &[f64]) -> [f64; N] {
        if let Some((all, i)) = self.all.as_ref().and_then(|a| Some((a, a.at(m)?))) {
            let c = all.center(i); let k = self.size(c); let v = all.v[i].get_or_init(|| { let e = is_exact(); exact(true); let mut b = vec![[C(0., 0.); N]; self.th.len()]; for (t, o) in self.th.iter().zip(b.iter_mut()) { (self.f)(C::r(c) + on(t, k), o); } exact(e); b }); return self.sum(c, x, &v[..]);
        }
        memo(&self.rg, m.to_bits(), || { let e = is_exact(); exact(e || self.all.is_some()); let k = self.size(m); let v = self.th.iter().map(|t| { let mut o = [C(0., 0.); N]; (self.f)(C::r(m) + on(t, k), &mut o); o }).collect(); exact(e); v }, |v| self.sum(m, x, v))   // beyond the center grid the accuracy is the same
    }
    fn d1(&self, x: f64, y: f64) -> [f64; N] {
        memo(&self.v1, [x.to_bits(), y.to_bits()], || {
            if (x - y).abs() < self.near * self.size((x + y) / 2.) { return self.cauchy((x + y) / 2., &[x, y]); }
            let (a, b) = (self.d0(x), self.d0(y)); std::array::from_fn(|i| (a[i] - b[i]) / (x - y))
        }, |v| *v)
    }
    fn d2(&self, x: f64, y: f64, z: f64) -> [f64; N] {
        let mut s = [x, y, z]; s.sort_by(f64::total_cmp); let [a, b, c] = s;
        if c - a < self.near * self.size((a + b + c) / 3.) { return self.cauchy((a + b + c) / 3., &s); }
        let (p, q) = (self.d1(a, b), self.d1(b, c)); std::array::from_fn(|i| (p[i] - q[i]) / (a - c))
    }
    fn d(&self, v: &[f64]) -> [f64; N] { match v { [x] => self.d0(*x), [x, y] => self.d1(*x, *y), [x, y, z] => self.d2(*x, *y, *z), _ => unreachable!() } }
}
// ---------- matrices at three momenta up to second order in the wave amplitude
type M<const R: usize, const K: usize> = [[f64; K]; R];
#[inline]
fn mac<const R: usize, const K: usize, const Q: usize>(o: &mut M<R, Q>, a: &M<R, K>, b: &M<K, Q>) { for i in 0..R { for k in 0..K { let x = a[i][k]; for j in 0..Q { o[i][j] += x * b[k][j]; } } } }
/// Order 0: d[j]; order 1: o = (0,1), (1,0), (1,2), (2,1); order 2: c - only the center (1,1).
#[derive(Clone)]
struct S<const R: usize, const K: usize> { d: [M<R, K>; 3], o: [M<R, K>; 4], c: M<R, K> }
const PAIR: [(usize, usize); 4] = [(0, 1), (1, 0), (1, 2), (2, 1)];
impl<const R: usize, const K: usize> S<R, K> {
    fn zero() -> Self { let z = [[0.; K]; R]; S { d: [z; 3], o: [z; 4], c: z } }
    fn read(x: &[f64]) -> Self {
        let g = |n: usize| -> M<R, K> { std::array::from_fn(|i| std::array::from_fn(|j| x[(n * R + i) * K + j])) };
        S { d: std::array::from_fn(g), o: std::array::from_fn(|n| g(3 + n)), c: g(7) }
    }
    fn each(&self) -> impl Iterator<Item = &M<R, K>> { self.d.iter().chain(&self.o).chain(std::iter::once(&self.c)) }
    fn add(mut self, k: f64, b: &Self) -> Self { for (x, y) in self.d.iter_mut().chain(&mut self.o).chain(std::iter::once(&mut self.c)).zip(b.each()) { for (x, y) in x.iter_mut().flatten().zip(y.iter().flatten()) { *x += k * y; } } self }
    fn mul<const Q: usize>(&self, b: &S<K, Q>) -> S<R, Q> {
        let mut r = S::zero();
        for j in 0..3 { mac(&mut r.d[j], &self.d[j], &b.d[j]); }
        for (n, (i, j)) in PAIR.iter().enumerate() { mac(&mut r.o[n], &self.d[*i], &b.o[n]); mac(&mut r.o[n], &self.o[n], &b.d[*j]); }
        mac(&mut r.c, &self.d[1], &b.c); mac(&mut r.c, &self.c, &b.d[1]); mac(&mut r.c, &self.o[1], &b.o[0]); mac(&mut r.c, &self.o[2], &b.o[3]);
        r
    }
    fn t(&self) -> S<K, R> { let f = |m: &M<R, K>| -> M<K, R> { std::array::from_fn(|i| std::array::from_fn(|j| m[j][i])) }; S { d: std::array::from_fn(|j| f(&self.d[j])), o: std::array::from_fn(|n| f(&self.o[n ^ 1])), c: f(&self.c) } }
}
impl<const R: usize> S<R, R> {
    /// Which blocks are nonzero: d0..d2, o0..o3, c.
    fn mask(&self) -> [bool; 8] { let mut m = [false; 8]; for (m, b) in m.iter_mut().zip(self.each()) { *m = b.iter().flatten().any(|x| *x != 0.); } m }
    /// The same as mul, but zero blocks are not multiplied.
    fn mul_nz(&self, a: [bool; 8], y: &Self, b: [bool; 8]) -> (Self, [bool; 8]) {
        let mut r = S::zero(); let mut m = [false; 8];
        for j in 0..3 { if a[j] && b[j] { mac(&mut r.d[j], &self.d[j], &y.d[j]); m[j] = true; } }
        for (n, (i, j)) in PAIR.iter().enumerate() { if a[*i] && b[3 + n] { mac(&mut r.o[n], &self.d[*i], &y.o[n]); m[3 + n] = true; } if a[3 + n] && b[*j] { mac(&mut r.o[n], &self.o[n], &y.d[*j]); m[3 + n] = true; } }
        for (on, u, v) in [(a[1] && b[7], &self.d[1], &y.c), (a[7] && b[1], &self.c, &y.d[1]), (a[4] && b[3], &self.o[1], &y.o[0]), (a[5] && b[6], &self.o[2], &y.o[3])] { if on { mac(&mut r.c, u, v); m[7] = true; } }
        (r, m)
    }
    fn eye() -> Self { let mut s = Self::zero(); for m in &mut s.d { for i in 0..R { m[i][i] = 1.; } } s }
    fn inv(&self) -> Self {
        let mut r = Self::zero(); for j in 0..3 { r.d[j] = inv(&self.d[j]); }
        let z = [[0.; R]; R];
        for (n, (i, j)) in PAIR.iter().enumerate() { let mut t = z; mac(&mut t, &r.d[*i], &self.o[n]); let mut u = z; mac(&mut u, &t, &r.d[*j]); r.o[n] = u.map(|x| x.map(|v| -v)); }
        let mut t = z; mac(&mut t, &r.d[1], &self.c); mac(&mut t, &r.o[1], &self.o[0]); mac(&mut t, &r.o[2], &self.o[3]);
        let mut u = z; mac(&mut u, &t, &r.d[1]); r.c = u.map(|x| x.map(|v| -v)); r
    }
    fn sym(&self) -> Self { let mut a = self.clone(); let t = self.t(); for (x, y) in a.d.iter_mut().chain(&mut a.o).chain(std::iter::once(&mut a.c)).zip(t.each()) { for (x, y) in x.iter_mut().flatten().zip(y.iter().flatten()) { *x = 0.5 * (*x + y); } } a }
}
fn inv<const R: usize>(a: &M<R, R>) -> M<R, R> {                 // Gauss - Jordan with row selection
    let mut a = *a; let mut b = [[0.; R]; R]; for i in 0..R { b[i][i] = 1.; }
    for k in 0..R {
        let p = (k..R).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs())).unwrap(); a.swap(k, p); b.swap(k, p);
        let f = 1. / a[k][k]; for j in 0..R { a[k][j] *= f; b[k][j] *= f; }
        for i in 0..R { if i != k { let g = a[i][k]; for j in 0..R { a[i][j] -= g * a[k][j]; b[i][j] -= g * b[k][j]; } } }
    }
    b
}
fn proj<const R: usize, const K: usize>(c: &S<R, K>) -> S<K, K> { let t = c.t(); t.mul(&c.mul(&t).inv()).mul(c) }   // c^T (c c^T)^-1 c
fn sand(p: &S<10, 10>, r: &S<10, 10>) -> S<10, 10> { let pm = p.mask(); let (a, am) = p.mul_nz(pm, r, r.mask()); a.mul_nz(am, p, pm).0 }
/// Blocks for the engine: upper triangles (m m)0, (- -)0, (+ +)0, full (m -)1, (m +)1, triangle (m m)2.
type Pk = [f64; LA];
fn pack(s: &S<10, 10>) -> Pk {
    let mut o = [0.; LA]; let mut n = 0;
    let tri = |o: &mut Pk, n: &mut usize, m: &M<10, 10>| for i in 0..10 { for j in i..10 { o[*n] = 0.5 * (m[i][j] + m[j][i]); *n += 1; } };
    tri(&mut o, &mut n, &s.d[1]); tri(&mut o, &mut n, &s.d[0]); tri(&mut o, &mut n, &s.d[2]);
    for m in [&s.o[1], &s.o[2]] { for x in m.iter().flatten() { o[n] = *x; n += 1; } }
    tri(&mut o, &mut n, &s.c); o
}
// ---------- waves
/// Insertion of the parametrization into the vertices at one p: addition to the matrices A at w, C_j, D_j in the field basis before projection; o - first order of the wave, c - second.
#[derive(Clone)]
pub struct Ins { pub o: Vec<[f64; 100]>, pub c: Vec<[f64; 100]> }
pub struct Set { reg: Reg, rs: Reg, b: f64, f1: f64, f2: f64, /** (p, insertions for waves A and B) */ pub ins: Vec<(f64, [Ins; 2])> }
impl Set {
    /// Everything on which the table rows depend at this p, for the fingerprint.
    pub fn mark(&self, p: f64, v: &mut Vec<u64>) {
        for r in [&self.reg, &self.rs] { v.extend([r.a.to_bits(), r.n as u64, r.l.to_bits()]); } v.extend([self.b, self.f1, self.f2].map(f64::to_bits));
        if cfg!(feature = "nodal") { let n = nodes(); v.extend([n.l.to_bits(), n.h.to_bits(), n.low.to_bits(), sat().to_bits(), match n.edge { Edge::Last => -1f64, Edge::Line => -2., Edge::Fall(p) => p }.to_bits()]); v.extend(n.t.iter().chain(&n.pole).map(|x| x.to_bits())); }
        if let Some((_, w)) = self.ins.iter().find(|i| i.0 == p) { for i in w { v.extend(i.o.iter().chain(&i.c).flatten().map(|x| x.to_bits())); } }
    }
    /// Ordinary regulator e^(-z^2) in both sectors: negligible points are seen from it in advance.
    pub fn gauss(&self) -> bool { [&self.reg, &self.rs].iter().all(|r| r.n == 2 && r.l == 0.) }
    /// Regulator z + a e^(-z^2) and gauge - for asym::shift.
    pub fn soft(&self) -> (f64, f64) { assert!(self.reg.n == 2 && self.reg.l == 0., "QG_ZERO=reg: regulator z + a e^(-z^2)"); (self.reg.a, self.b) }
    pub fn new(b: f64, r: &[f64]) -> Set {
        let c = (1. + b) * 3f64.sqrt() / (3. - b); let nn = 1. + c * c;
        let reg = Reg { a: r[0], n: r[1] as i32, l: r.get(2).copied().unwrap_or(0.) };
        Set { reg, rs: Reg { a: r.get(3).copied().unwrap_or(r[0]), ..reg }, b, f1: -1. / nn, f2: -3. / nn, ins: vec![] }
    }
}
const KEY1: [&str; 6] = ["p", "ip", "op", "i", "io", "o"];
const KEY2: [&str; 21] = ["p", "0p", "0pq", "+p", "+pp", "+pq", "pq", "-p", "-pq", "-pp", "pp", "0", "0q", "q", "+q", "+qq", "-q", "-qq", "qq", "+", "-"];
const NK: usize = 33;
pub const GL: usize = 4 + 2 * NK * 100 + 600 + 3 * 800 + 320 + 320 + 80 + 320 + 32;
/// f(B) for 20 numbers: 0..4 - f(0), f(q-), f(q), f(q+); 4..11 - f[0,0], f[0,-], f[0,+], f[0,q], f[q,-], f[q,+], f[q,q]; then f[a,l,b] with (a b) = 00, 0q, qq and l = 0, -, +.
const NG: usize = 20;
fn pieces(b: &S<10, 10>, p: &S<10, 10>) -> Vec<Pk> {
    let mut g: Vec<S<10, 10>> = (0..NG).map(|_| S::zero()).collect();
    let z = [[0.; 10]; 10];
    let e: [[M<10, 10>; 2]; 3] = std::array::from_fn(|j| { let h = p.d[j]; let mut l = h.map(|r| r.map(|v| -v)); for i in 0..10 { l[i][i] += 1.; } [l, h] });   // projectors onto the levels 0 and q_j^2
    let plus = |o: &mut M<10, 10>, a: &M<10, 10>| for (x, y) in o.iter_mut().flatten().zip(a.iter().flatten()) { *x += y; };
    let tr = |a: &M<10, 10>| -> M<10, 10> { std::array::from_fn(|i| std::array::from_fn(|j| a[j][i])) };
    for j in 0..3 { plus(&mut g[0].d[j], &e[j][0]); g[1 + j].d[j] = e[j][1]; }
    for (s, (n, j)) in [(1usize, 0usize), (2, 2)].into_iter().enumerate() {     // s = 0: neighbor q-, s = 1: neighbor q+
        for a in 0..2 { let mut l = z; mac(&mut l, &e[1][a], &b.o[n]); for q in 0..2 {
            let mut x = z; mac(&mut x, &l, &e[j][q]);            // E_a B1 E_q
            let id = match (a, q) { (0, 0) => 4, (0, 1) => 5 + s, (1, 0) => 7, _ => 8 + s };
            plus(&mut g[id].o[n], &x); plus(&mut g[id].o[n ^ 1], &tr(&x));
            let mut y = z; mac(&mut y, &x, &b.o[n ^ 1]);         // E_a B1 E_q B1
            for a2 in 0..2 { let mut w = z; mac(&mut w, &y, &e[1][a2]); plus(&mut g[11 + 3 * (a + a2) + if q == 0 { 0 } else { 1 + s }].c, &w); }
        } }
    }
    for a in 0..2 { let mut l = z; mac(&mut l, &e[1][a], &b.c); for a2 in 0..2 { let mut x = z; mac(&mut x, &l, &e[1][a2]); plus(&mut g[[4, 7, 10][a + a2]].c, &x); } }
    g.iter().map(|r| pack(&sand(p, r))).collect()
}
fn coefs<F: Fn(C, &mut [C; NF])>(d: &Dd<NF, F>, q: [f64; 3]) -> [[f64; NF]; NG] {
    let [m, c, p] = q; let mut o = [[0.; NF]; NG];
    for (i, x) in [0., m, c, p].into_iter().enumerate() { o[i] = d.d0(x); }
    for (i, (x, y)) in [(0., 0.), (0., m), (0., p), (0., c), (c, m), (c, p), (c, c)].into_iter().enumerate() { o[4 + i] = d.d1(x, y); }
    for (i, (x, y)) in [(0., 0.), (0., c), (c, c)].into_iter().enumerate() { for (l, z) in [0., m, p].into_iter().enumerate() { o[11 + 3 * i + l] = d.d2(x, z, y); } }
    o
}
/// Blocks of a set of Pk numbers where not all are zeros.
fn live(g: &Pk) -> Vec<std::ops::Range<usize>> { [0, 55, 110, 165, 265, 365, 420].windows(2).map(|w| w[0]..w[1]).filter(|r| g[r.clone()].iter().any(|x| *x != 0.)).collect() }
/// Rows f = 0..n: sum over i of c[i n + f] g[i].
fn comb(g: &[Pk], c: &[f64], n: usize) -> Vec<f64> {
    let nz: Vec<_> = g.iter().map(live).collect(); let mut o = vec![0.; n * LA];
    for (f, o) in o.chunks_exact_mut(LA).enumerate() { for ((g, c), nz) in g.iter().zip(c.chunks_exact(n)).zip(&nz) { let k = c[f]; for r in nz { for (x, y) in o[r.clone()].iter_mut().zip(&g[r.clone()]) { *x += k * y; } } } } o
}
/// Insertion at one p: matrices at w and a few common ones through which the others are expressed: for function i (first C, then D) it is the sum c[r 2 NB + i] m[r].
pub struct Low { w: [[f64; 100]; 2], m: Vec<[[f64; 100]; 2]>, c: Vec<f64> }
impl Low {
    pub fn new(v: &Ins) -> Low {
        let mut t: Vec<f64> = v.o[1..].iter().zip(&v.c[1..]).flat_map(|(a, b)| a.iter().chain(b).copied()).collect(); let (q, c) = crate::engine::span(&mut t, 200, 1e-14);
        Low { w: [v.o[0], v.c[0]], m: q.chunks_exact(200).map(|q| [0, 100].map(|a| q[a..a + 100].try_into().unwrap())).collect(), c }
    }
}
/// Differences of the set functions and the regulator at the point with momenta q; they do not depend on the direction of q_perp or on the wave. Columns n: the functions themselves (g empty) or n of their common orthonormal rows g.
pub struct Feat { pub n: usize, pub g: Vec<f64>, /** largest length of column g */ gm: f64, /** regulator: sector (TT, other), kind (4 rho - 2 z rho', rho), factors at w */ w: [[[f64; NG]; 2]; 2], /** the same for the functions, NG x n */ f: [[Vec<f64>; 2]; 2], /** phi differences: three values and vertex keys */ phi: Vec<f64>, /** factors Low::m for each insertion: at C, then at D */ ins: Vec<Vec<f64>> }
impl Feat {
    pub fn new(s: &Set, q: [f64; 3], p2: f64, low: &[Low]) -> Feat {
        // regulator: both sectors are linear in k1 and k2, their function differences are common
        let cf = |r: &Reg| coefs(&Dd::shared(|z, o: &mut [C; NF]| rho(r, 1., 1., z, o), rings_rho(r)), q); let gt = cf(&s.reg); let gs = if s.rs == s.reg { gt } else { cf(&s.rs) }; let sec = [(&gt, 0.5, 0.5), (&gs, s.f1, s.f2)];
        let w = sec.map(|(g, k, _)| [0, NB + 1].map(|a| g.map(|v| v[a] * k))); let f = sec.map(|(g, _, k)| [1, NB + 2].map(|a| g.iter().flat_map(|v| v[a..a + NB].iter().map(|x| x * k)).collect()));
        let d = Dd::shared(|z, o: &mut [C; NB]| { let mut d = [C(0., 0.); NB]; bas(z, o, &mut d); }, rings_phi()); let mut phi: Vec<f64> = q.iter().flat_map(|q| d.d0(*q)).collect();
        for g in 0..3 { for key in if g < 2 { &KEY1[..] } else { &KEY2[..] } {
            let mut a = [0.; 3]; for (a, ch) in a.iter_mut().zip(key.bytes()) { *a = match ch { b'p' => p2, b'i' => q[g], b'o' => q[g + 1], b'q' => q[1], b'0' => 0., b'+' => q[2], b'-' => q[0], _ => unreachable!() }; }
            phi.extend(d.d(&a[..key.len()]));
        } }
        Feat { n: NB, g: vec![], gm: 1., w, f, phi, ins: low.iter().map(|l| [0, NB].iter().flat_map(|a| l.c.chunks_exact(2 * NB).flat_map(move |c| c[*a..*a + NB].iter().copied())).collect()).collect() }
    }
    /// Transition to common rows: there are fewer independent differences than functions. If there are as many rows, everything stays at the functions.
    pub fn span(self) -> Feat {
        let all = || self.f.iter().flatten().chain(std::iter::once(&self.phi)).chain(&self.ins); let dot = |a: &[f64], b: &[f64]| crate::engine::dot8(a, b);
        let mut t: Vec<f64> = all().flat_map(|v| v.chunks_exact(NB)).flat_map(|r| { let k = dot(r, r).sqrt(); let k = if k > 0. { 1. / k } else { 0. }; r.iter().map(move |x| x * k) }).collect();
        let (g, _) = crate::engine::span(&mut t, NB, if is_exact() { 1e-14 } else { 1e-12 }); let n = g.len() / NB; if n >= NB { return self; }
        let to = |v: &Vec<f64>| -> Vec<f64> { v.chunks_exact(NB).flat_map(|r| g.chunks_exact(NB).map(|g| dot(r, g))).collect() }; let gm = (0..NB).map(|j| g[j..].iter().step_by(NB).map(|x| x * x).sum::<f64>().sqrt()).fold(0., f64::max);
        Feat { n, gm, w: self.w, f: self.f.each_ref().map(|f| f.each_ref().map(to)), phi: to(&self.phi), ins: self.ins.iter().map(to).collect(), g }
    }
}
/// Rows of one point in the Feat columns: A (1, u, w, C, D), Y of orders 0 and 2 (w, C, D) and insertion (w, C, D; empty if there is none).
#[derive(Default)]
pub struct Rows { pub n: usize, pub a: Vec<f64>, pub y: Vec<f64>, pub v: Vec<f64> }
impl Rows {
    /// Largest |Y| over the set functions; with common rows - an upper estimate.
    pub fn top(&self, f: &Feat) -> f64 {
        let max = |v: &[f64]| v.iter().fold(0f64, |a, x| a.max(x.abs())); if f.g.is_empty() { return max(&self.y); }
        self.y.chunks_exact((1 + 2 * self.n) * LY).map(|y| [&y[LY..(1 + self.n) * LY], &y[(1 + self.n) * LY..]].iter().map(|y| { let mut s = [0f64; LY]; for r in y.chunks_exact(LY) { for (s, x) in s.iter_mut().zip(r) { *s += x * x; } } max(&s).sqrt() * f.gm }).fold(max(&y[..LY]), f64::max)).fold(0., f64::max)
    }
}
/// Table row of one point (weight, A, Y - as in wave_<p>.bin) and the ghost contribution of order 0 and 2, already with weight.
pub fn row(s: &Set, x: &[f64], p2: f64, o: &mut [f64]) -> [f64; 2] { row_ins(s, x, p2, None, o, None) }
/// The same with insertion. sep - where to write its contribution (rows w, C, D of table A); None - add to A. For a negligible point (Wave::light) only the weight and Y are written: rows A and sep remain former.
pub fn row_ins(s: &Set, x: &[f64], p2: f64, ins: Option<&Ins>, o: &mut [f64], sep: Option<&mut [f64]>) -> [f64; 2] {
    let low: Vec<Low> = ins.map(Low::new).into_iter().collect(); let f = Feat::new(s, [x[1], x[2], x[3]], p2, &low); let mut r = Rows::default(); let gh = rows(s, x, &f, low.first().map(|l| (l, 0)), &mut r, &|y| crate::engine::Wave::light(x[0], y, p2.sqrt()));
    o[0] = x[0]; o[1 + NC * LA..].copy_from_slice(&r.y); if r.a.is_empty() { return gh; } o[1..1 + NC * LA].copy_from_slice(&r.a);
    match sep { Some(v) if !r.v.is_empty() => v.copy_from_slice(&r.v), None => for (o, v) in o[1 + 2 * LA..].iter_mut().zip(&r.v) { *o += v; }, _ => {} } gh
}
/// Rows of point x (a number from the kernel file geom_<p>.bin) in columns f; low - the insertion and its number in f. If skip(largest |Y|), A and the insertion remain empty. Returns the ghost contribution of order 0 and 2 with weight.
pub fn rows(s: &Set, x: &[f64], f: &Feat, low: Option<(&Low, usize)>, r: &mut Rows, skip: &dyn Fn(f64) -> bool) -> [f64; 2] {
    let ww = x[0]; let q = [x[1], x[2], x[3]]; let n = f.n; r.n = n; r.a.clear(); r.v.clear();
    let mut at = 4; let mut take = |n: usize| { at += n; &x[at - n..at] };
    let (kt, ks, hr, h2) = (take(NK * 100), take(NK * 100), take(300), take(300));
    let (u, ric, lap): (S<10, 10>, S<10, 10>, S<10, 10>) = (S::read(take(800)), S::read(take(800)), S::read(take(800)));
    let (div, dtr, tr): (S<4, 10>, S<4, 10>, S<1, 10>) = (S::read(take(320)), S::read(take(320)), S::read(take(80)));
    let (l, gr): (S<10, 4>, S<4, 1>) = (S::read(take(320)), S::read(take(32)));
    // projectors; the imaginary unit in div, dtr, L, grad is factored out
    let ff = div.clone().add(-(1. + s.b) / 4., &dtr);
    let (gm, gf) = (ff.mul(&l), S::<4, 4>::zero().add(2., &ff.mul(&ff.t())));
    // the projector depends only on the row space: the longitudinal part is divided by g in advance, and the large factor (1 + b)/4 appears nowhere (dtr lies in the image of grad exactly)
    let pg = proj(&gr.t()); let g = (1f64).max((1. + s.b).abs() / 4.);
    let ff = div.clone().add(1. / g - 1., &pg.mul(&div)).add(-(1. + s.b) / (4. * g), &dtr);
    let c = { let j = |a: &M<4, 10>, b: &M<1, 10>| -> M<5, 10> { [a[0], a[1], a[2], a[3], b[0]] }; S::<5, 10> { d: std::array::from_fn(|i| j(&div.d[i], &tr.d[i])), o: std::array::from_fn(|i| j(&div.o[i], &tr.o[i])), c: j(&div.c, &tr.c) } };
    let pt = S::<10, 10>::eye().add(-1., &proj(&c)); let qf = proj(&ff); let pf = S::<10, 10>::eye().add(-1., &qf); let ps = pf.clone().add(-1., &pt);
    // regulator: [kind][at w, at functions] in each sector
    let side = |p: &S<10, 10>, k: usize| { let g = pieces(&sand(p, &lap).sym(), p); [0, 1].map(|v| (comb(&g, &f.w[k][v], 1), comb(&g, &f.f[k][v], n))) }; let (t, sc) = (side(&pt, 0), side(&ps, 1));
    r.y.resize(2 * (1 + 2 * n) * LY, 0.); let cut = |v: &[f64], o: &mut [f64]| { o[..55].copy_from_slice(&v[..55]); o[55..LY].copy_from_slice(&v[165..LA]); };
    for (k, y) in r.y.chunks_exact_mut((1 + 2 * n) * LY).enumerate() { let mut w = [0.; LA]; for (w, (a, b)) in w.iter_mut().zip(t[k].0.iter().zip(&sc[k].0)) { *w = a + b; } let v = std::iter::once(&w[..]).chain(sc[k].1.chunks_exact(LA)).chain(t[k].1.chunks_exact(LA)); for (o, v) in y.chunks_exact_mut(LY).zip(v) { cut(v, o); } }
    // ghosts: the levels of vector operators are exactly q_j^2
    let w = Dd::sized(|z, o: &mut [C; 1]| o[0] = s.reg.w(z), bounds().1);   // there are no set poles here
    let cm = (3. - s.b) / 2.; let cf = 2. * (1. - (1. + s.b) / 2. + (1. + s.b) * (1. + s.b) / 4.);
    let lv = |v: &S<4, 4>, c: f64| -> [f64; 2] {
        let y = S::<4, 4>::eye().add(1. / c.sqrt() - 1., &pg); let v = y.mul(v).mul(&y).sym();
        let tr = |a: &M<4, 4>, b: &M<4, 4>| -> f64 { (0..4).map(|i| (0..4).map(|j| a[i][j] * b[j][i]).sum::<f64>()).sum() };
        let i4 = { let mut m = [[0.; 4]; 4]; for i in 0..4 { m[i][i] = 1.; } m };
        [4. * w.d0(q[1])[0], w.d1(q[1], q[1])[0] * tr(&v.c, &i4) + w.d2(q[1], q[0], q[1])[0] * tr(&v.o[1], &v.o[0]) + w.d2(q[1], q[2], q[1])[0] * tr(&v.o[2], &v.o[3])]
    };
    let (a, b) = (lv(&gm, cm), lv(&gf, cf));
    let gh = [ww * (0.5 * b[0] - a[0]), ww * (0.5 * b[1] - a[1])]; if skip(r.top(f)) { return gh; }   // the point will not enter the table: vertices are not needed
    // vertices: kernels are projected once, then contracted with the differences of the set functions
    let get = |x: &[f64]| -> M<10, 10> { std::array::from_fn(|i| std::array::from_fn(|j| x[10 * i + j])) }; let tr = |m: &M<10, 10>| -> M<10, 10> { std::array::from_fn(|i| std::array::from_fn(|j| m[j][i])) };
    let (mut gt, mut gs) = (vec![], vec![]);
    for j in 0..3 { for (o, x) in [(&mut gt, hr), (&mut gs, h2)] { let mut a = S::<10, 10>::zero(); a.d[j] = get(&x[100 * j..]); o.push(pack(&sand(&pf, &a))); } }
    let mut m0 = 0;
    for g in 0..3 { for _ in if g < 2 { &KEY1[..] } else { &KEY2[..] } {
        for (o, x) in [(&mut gt, kt), (&mut gs, ks)] {
            let m = get(&x[100 * m0..]); let mut a = S::<10, 10>::zero(); match g { 0 => { a.o[0] = tr(&m); a.o[1] = m; } 1 => { a.o[2] = tr(&m); a.o[3] = m; } _ => { let t = tr(&m); a.c = std::array::from_fn(|i| std::array::from_fn(|j| 0.5 * (m[i][j] + t[i][j]))); } }
            o.push(pack(&sand(&pf, &a)));
        }
        m0 += 1;
    } }
    let (ht, hs) = (comb(&gt, &f.phi, n), comb(&gs, &f.phi, n));
    let rp = pack(&sand(&pf, &ric.sym())); r.a.extend(pack(&qf)); r.a.extend(pack(&sand(&pf, &u.sym()))); r.a.extend(t[1].0.iter().zip(&sc[1].0).zip(&rp).map(|((a, b), r)| a + b - r));
    r.a.extend(sc[1].1.iter().zip(&hs).map(|(a, h)| a - 0.5 * h)); r.a.extend(t[1].1.iter().zip(&ht).zip(&hs).map(|((a, t), s)| a + t - s / 3.));
    if let Some((v, i)) = low {
        let one = |[a1, a2]: &[[f64; 100]; 2]| { let mut t = S::<10, 10>::zero(); t.o = [get(a1); 4]; t.c = get(a2); pack(&sand(&pf, &t)) }; r.v.extend(one(&v.w)); let g: Vec<Pk> = v.m.iter().map(one).collect(); let (a, b) = f.ins[i].split_at(v.m.len() * n); r.v.extend(comb(&g, a, n)); r.v.extend(comb(&g, b, n));
    }
    gh
}
// ---------- spheres
/// From sph_<b>.bin - sphere tables: (k, i, number of groups), ghost contribution, for LR common rows, groups (m, n, blocks of sst(m) numbers). Without LR - the same as sphere.bin.
pub fn spheres(s: &Set, d: &[f64], threads: usize) -> Vec<f64> {
    let int = |x: f64| x.to_bits() as usize;
    let (mut cut, mut at) = (vec![], 0);                         // raw sphere kernels
    while at < d.len() { let a = at; let (ng, nv) = (int(d[at + 2]), int(d[at + 3])); at += 4 + 3 * nv; for _ in 0..ng { let (m, n) = (int(d[at]), int(d[at + 1])); at += 2 + n * (13 + m + 16 * m * m); } cut.push((cut.len(), &d[a..at])); }
    let mut turn = cut.clone(); turn.sort_by_key(|x| x.1.len()); let nt = threads.clamp(1, turn.len().max(1)); let turn = std::sync::Mutex::new(turn);   // large spheres first, no more threads than threads
    let mut o: Vec<(usize, Vec<f64>)> = std::thread::scope(|sc| { let h: Vec<_> = (0..nt).map(|_| sc.spawn(|| { let _keep = crate::pool::Keep::new(); let mut o = vec![]; loop { let Some((i, c)) = turn.lock().unwrap().pop() else { return o }; o.push((i, sphere(s, c))); } })).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() });
    o.sort_by_key(|x| x.0); let mut v = Vec::with_capacity(o.iter().map(|x| x.1.len()).sum()); for (_, x) in o { v.extend_from_slice(&x); } v
}
type Memo = std::collections::HashMap<u64, [f64; NB]>;
fn sphere(s: &Set, d: &[f64]) -> Vec<f64> {
    EXACT.with(|e| e.set(std::env::var("QG_DD").map_or(true, |v| v != "0")));
    let int = |x: f64| x.to_bits() as usize; let bit = |x: usize| f64::from_bits(x as u64);
    let phi = Dd::shared(|z, o: &mut [C; NB]| { let mut d = [C(0., 0.); NB]; bas(z, o, &mut d); }, rings_phi());
    let (mut p0, mut d0) = ([C(0., 0.); NB], [C(0., 0.); NB]); bas(C(0., 0.), &mut p0, &mut d0);
    let d00 = phi.d1(0., 0.);
    let far = |e: f64| -> [f64; NB] { if e < 0.15 { phi.d2(0., 0., e) } else { let y = phi.d1(0., e); std::array::from_fn(|i| (y[i] - d00[i]) / e) } };
    // arguments repeat: equal j and q have the same levels
    let (mut mh, mut mf, mut mr) = (Memo::new(), Memo::new(), std::collections::HashMap::<(u64, bool), [C; NF]>::new());
    let (mut o, mut at) = (vec![], 0);
    // LR: a block stores 16 initial matrices and the numbers of common rows, not the matrices of all functions - 5-6 times less
    let (mut head, mut fun, mut reg) = (vec![], [p0.map(|x| x.0), d0.map(|x| x.0)].concat(), vec![]); let (mut nh, mut nl, mut nr) = (std::collections::HashMap::<u64, usize>::new(), std::collections::HashMap::<u64, usize>::new(), std::collections::HashMap::<(u64, bool), usize>::new());
    while at < d.len() {
        let (k, i, ng, nv) = (d[at], d[at + 1], int(d[at + 2]), int(d[at + 3])); at += 4;
        let v: f64 = d[at..at + 3 * nv].chunks_exact(3).map(|x| x[0] * (0.5 * s.reg.w(C::r(x[2])).0 - s.reg.w(C::r(x[1])).0)).sum(); at += 3 * nv;
        if crate::engine::LR { assert!(head.is_empty(), "one sphere at a time"); head.extend([k, i, bit(ng), v]); } else { o.extend([k, i, bit(ng), v]); }
        for _ in 0..ng {
            let (m, n) = (int(d[at]), int(d[at + 1])); at += 2; let mm = m * m; let len = 1 + m + 1 + 11 + 16 * mm;
            o.extend([bit(m), bit(n)]);
            for x in d[at..at + n * len].chunks_exact(len) {
                let (lam, nt, ev, l0, h) = (&x[1..1 + m], x[1 + m] as usize, &x[2 + m..12 + m], x[12 + m], &x[13 + m..]);
                if crate::engine::LR {
                    o.push(x[0]); o.extend(&h[..16 * mm]); let mut row = |v: [f64; NB]| { fun.extend(v); fun.len() / NB - 1 };
                    for e in ev { o.push(bit(*nh.entry(e.to_bits()).or_insert_with(|| row(far(*e))))); } o.push(bit(*nl.entry(l0.to_bits()).or_insert_with(|| { let y = phi.d0(l0); row(std::array::from_fn(|j| y[j] - p0[j].0)) })));
                    for (a, l) in lam.iter().enumerate() { let tt = a < nt; o.push(bit(2 * *nr.entry((l.to_bits(), tt)).or_insert_with(|| { let mut f = [C(0., 0.); NF]; if tt { rho(&s.reg, 0.5, 0.5, C::r(*l), &mut f); } else { rho(&s.rs, s.f1, s.f2, C::r(*l), &mut f); } reg.extend(f[..2 * (NB + 1)].iter().map(|x| x.0)); reg.len() / crate::engine::YL - 1 }) + tt as usize)); }
                    continue;
                }
                let h = |i: usize| &h[i * mm..(i + 1) * mm];
                let hat: Vec<[f64; NB]> = ev.iter().map(|e| *mh.entry(e.to_bits()).or_insert_with(|| far(*e))).collect(); let fl = *mf.entry(l0.to_bits()).or_insert_with(|| phi.d0(l0));
                let b = o.len(); o.resize(b + 1 + (2 + 2 * NB) * mm + m * 2 * NY, 0.); let r = &mut o[b..];
                r[0] = x[0];
                r[1..1 + mm].copy_from_slice(h(0)); r[1 + mm..1 + 2 * mm].copy_from_slice(h(1));
                for j in 0..NB {
                    let (f0, f1, dl) = (p0[j].0, d0[j].0, fl[j] - p0[j].0);
                    for e in 0..mm { r[1 + (2 + j) * mm + e] = f0 * h(2)[e] - dl * h(5)[e]; r[1 + (2 + NB + j) * mm + e] = f0 * h(3)[e] + 2. * (f1 * h(4)[e] + (0..10).map(|q| hat[q][j] * h(6 + q)[e]).sum::<f64>()) - 2. / 3. * dl * h(5)[e]; }
                }
                for a in 0..m {
                    let tt = a < nt;
                    let f = *mr.entry((lam[a].to_bits(), tt)).or_insert_with(|| { let mut f = [C(0., 0.); NF]; if tt { rho(&s.reg, 0.5, 0.5, C::r(lam[a]), &mut f); } else { rho(&s.rs, s.f1, s.f2, C::r(lam[a]), &mut f); } f });
                    let y = 1 + (2 + 2 * NB) * mm + a * 2 * NY; let sh = if tt { NB } else { 0 };
                    for k in 0..2 { let f = &f[k * (NB + 1)..]; r[y + k * NY] = f[0].0; for j in 0..NB { r[y + k * NY + 1 + sh + j] = f[1 + j].0; } }
                    for j in 0..NY { let v = r[y + NY + j]; r[1 + (1 + j) * mm + a] += v; }
                }
            }
            at += n * len;
        }
    }
    if crate::engine::LR { head.extend([bit(fun.len() / NB), bit(reg.len() / crate::engine::YL)]); head.extend(fun); head.extend(reg); head.extend(o); return head; } o
}
#[cfg(all(test, feature = "nodal"))]
mod nodal {
    use super::*;
    fn init() -> Vec<f64> { let q = nodes(); q.zn[..NB].to_vec() }
    /// Divided differences at a narrow set: a circle of the former radius captures singular points, a reduced one does not.
    #[test]
    fn small_ring() {
        let zn: Vec<f64> = (0..NB).map(|i| 0.09 * (i * i) as f64).collect(); let q = Nodal::with(&zn, (8., 0.03), Edge::Last);
        let worst = |k: f64| { let g = Dd::sized(|z: C, o: &mut [C; NB]| { let p = z + (z * z).k(-1.).exp(); let mut d = [C(0., 0.); NB]; q.exact.at(p, o, &mut d); }, k);
            let mut m = 0f64; for x in [0., 0.05, 0.2, 0.5, 1.2, 3., 9., 25.] { for e in [0.02, 0.04, 0.1, 0.14] { let (y, w) = (x + e, x + 0.5 * e); let (a, b, c) = (g.d0(x), g.d0(w), g.d0(y)); let (f, h) = (g.d1(x, y), g.d2(x, w, y)); for i in 0..NB { let u = (a[i] - c[i]) / (x - y); let v = ((a[i] - b[i]) / (x - w) - (b[i] - c[i]) / (w - y)) / (x - y); m = m.max((f[i] - u).abs() / (1. + u.abs())).max((h[i] - v).abs() / (1. + v.abs())); } } } m };
        let (a, b) = (worst(0.3), worst(1.)); println!("difference error: small circle {a:.1e}, former {b:.1e}"); assert!(a < 1e-6 && b > 1e-3);
    }
    /// Edge at h = 0.03 (at 0.1 it shakes the function inside the grid): the nodal values are the same, far beyond the grid the function equals the last nodal value; the falling tail does not change sign, while without the edge it does.
    #[test]
    fn held_edge() {
        let zn = [0., 0.25, 0.64, 1., 1.6, 2.6, 4., 6.25, 9., 13., 18., 26., 39., 56., 100., 196., 289.]; let v: Vec<f64> = zn.iter().map(|z| 0.01 / (1. + z / 5.) + if *z > 150. { 1.5e-3 - 5.6e-6 * z } else { 6e-4 }).collect(); let c = Nodal::coef(&v);
        let f = |q: &Nodal, z: f64| -> f64 { q.at(z).iter().zip(&c).map(|(a, b)| a * b).sum() }; let (a, b) = (Nodal::with(&zn, (8., 0.03), Edge::Fall(0.)), Nodal::with(&zn, (8., 0.03), Edge::Last)); assert_eq!(a.at(1.).len(), zn.len());
        let off = |q: &Nodal| zn.iter().zip(&v).map(|(z, v)| (f(q, *z) - v).abs()).fold(0., f64::max); println!("error at nodes: with edge {:.1e}, without it {:.1e}", off(&a), off(&b)); assert!(off(&a) < 1e-7 * v[0]); let last = v[v.len() - 1]; for z in beyond(289.) { assert!((f(&a, z) - last).abs() < 1e-7 * v[0]); } let low = (0..200).map(|i| f(&a, 289. * 1.08f64.powi(i))).fold(f64::MAX, f64::min); assert!(low > 0., "{low}");
        println!("smallest beyond the edge: with edge {:.2e}, without it {:.2e}; value {last:.2e}", low, f(&b, 1e8)); assert!(f(&b, 1e8) < 0.); println!("shift inside the grid: {:?}", [0.3, 5., 30., 80., 150., 240.].map(|z| format!("{:.1e}", f(&a, z) - f(&b, z)))); for z in [0.3, 5., 30.] { assert!((f(&a, z) - f(&b, z)).abs() < 2e-3 * v[0], "{z}"); }
        let (mut p, mut d, mut q, mut e) = (vec![C(0., 0.); 17], vec![C(0., 0.); 17], vec![C(0., 0.); 17], vec![C(0., 0.); 17]); for z in [C(0.4, 0.2), C(20., 3.), C(500., 40.)] { a.plain(z, &mut p, &mut d); a.exact.at(z, &mut q, &mut e); for i in 0..17 { assert!((p[i].0 - q[i].0).hypot(p[i].1 - q[i].1) < 1e-8 && (d[i].0 - e[i].0).hypot(d[i].1 - e[i].1) < 1e-8); } }
    }
    /// With a linear function instead of the last one the second derivative in the sparse tail is correct to 10 %, with the old set it errs several times more; near zero the accuracy is the same.
    #[test]
    fn line_edge() {
        let zn = [0., 0.04, 0.16, 0.4225, 0.64, 1., 1.5625, 2.0164, 2.56, 3.24, 4., 5.0625, 6.25, 7.84, 9., 10.24, 11.56, 12.96, 15.21, 17.64, 22.09, 26.01, 30.25, 38.44, 46.24, 56.25, 100., 144., 196., 289.]; let g = |z: f64| 0.012 * (1. + z / 60.).powf(-0.6) + 0.03 / (1. + z).powi(2); let c = Nodal::coef(&zn.map(g));
        let q = [Edge::Last, Edge::Line].map(|e| Nodal::with(&zn, (8., 0.05), e)); let f = |q: &Nodal, z: f64| -> f64 { q.at(z).iter().zip(&c).map(|(a, b)| a * b).sum() }; let two = |f: &dyn Fn(f64) -> f64, z: f64| { let h = 0.01 * z; (f(z + h) + f(z - h) - 2. * f(z)) * 1e4 / g(z) };
        let e = |q: &Nodal, zs: &[f64]| zs.iter().map(|z| (two(&|x| f(q, x), *z) - two(&g, *z)).abs()).fold(0., f64::max); let tail = [50., 75., 120., 170., 240., 300.]; let (a, b) = (e(&q[0], &tail), e(&q[1], &tail)); println!("error of the second derivative in the tail: {a:.2} and {b:.3}"); assert!(b < 0.1 && b < 0.2 * a); let near = [0.3, 0.7, 1.4, 2.8, 5.]; let (a, b) = (e(&q[0], &near), e(&q[1], &near)); println!("near zero: {a:.3} and {b:.3}"); assert!(b < 1.2 * a + 1e-3);
        for q in &q { for z in zn { assert!((f(q, z) - g(z)).abs() < 1e-9); } } let n = zn.len(); let z4 = || vec![C(0., 0.); n]; let (mut p, mut d, mut r, mut t) = (z4(), z4(), z4(), z4()); for z in [C(0.4, 0.), C(0.4, 0.1), C(20., 3.), C(320., 0.), C(500., 40.)] { q[1].plain(z, &mut p, &mut d); q[1].exact.at(z, &mut r, &mut t); for i in 0..n { assert!((p[i].0 - r[i].0).hypot(p[i].1 - r[i].1) < 1e-8 && (d[i].0 - t[i].0).hypot(d[i].1 - t[i].1) < 1e-8, "{z:?} {i}"); } }
    }
    /// With poles the set conveys a function of the D form near zero exactly at any width, in both precisions and at complex z; without them the second derivative errs severalfold more than with poles in the wrong place.
    #[test]
    fn pole_functions() {
        let zn = [0., 0.04, 0.09, 0.16, 0.2704, 0.4225, 0.64, 1., 1.5625, 2.0164, 2.56, 3.24, 4., 5.0625, 6.25, 7.84, 9., 10.24, 12.96, 17.64, 26.01, 38.44, 56.25, 100., 144., 196., 289.]; let n = zn.len(); let z4 = || vec![C(0., 0.); n];
        let g = |z: C, a: f64| (C(1., 0.) + z.k(1. / a)).inv().k(6e-3) + C(1e-3, 0.); let sum = |f: &[C], c: &[f64]| f.iter().zip(c).fold(C(0., 0.), |s, (f, c)| s + f.k(*c)); let far = |a: C, b: C| (a.0 - b.0).hypot(a.1 - b.1);
        for h in [0.05, 0.07] { let q = Nodal::build(&zn, (8., h, 0.), Edge::Line, &[0.3, 0.6]); let old = Nodal::with(&zn, (8., h), Edge::Line);
            for a in [0.3, 0.6] { let c = Nodal::coef(&zn.map(|z| g(C(z, 0.), a).0)); for z in [C(0., 0.), C(0.01, 0.), C(0.3, 0.), C(0.05, 0.12), C(1.3, -0.2), C(30., 0.), C(400., 0.)] {
                let (mut f, mut d, mut p, mut e) = (z4(), z4(), z4(), z4()); q.exact.at(z, &mut f, &mut d); q.plain(z, &mut p, &mut e); let u = (C(1., 0.) + z.k(1. / a)).inv(); let s = (u * u).k(-6e-3 / a); assert!(far(sum(&f, &c), g(z, a)) < 1e-15 && far(sum(&d, &c), s) < 1e-14 * (1. + s.0.abs()), "{h} {a} {z:?}"); for i in 0..n { assert!(far(f[i], p[i]) < 1e-8 && far(d[i], e[i]) < 1e-7, "{h} {i} {z:?}: {:?} {:?}", d[i], e[i]); } } }
            let c = Nodal::coef(&zn.map(|z| g(C(z, 0.), 0.4).0)); let two = |q: &Nodal, z: f64| { let (mut f, mut a, mut b) = (z4(), z4(), z4()); let x = 1e-3 * z; q.exact.at(C(z + x, 0.), &mut f, &mut a); q.exact.at(C(z - x, 0.), &mut f, &mut b); (sum(&a, &c).0 - sum(&b, &c).0) / 2. / x }; let e = |q: &Nodal| [0.02, 0.06, 0.12, 0.2, 0.5, 0.9].iter().map(|z| (two(q, *z) - 6e-3 * 2. / 0.16 * (1. + z / 0.4).powi(-3)).abs() * z * z / 7e-3).fold(0., f64::max); let (a, b) = (e(&q), e(&old)); println!("h {h}: error of z^2 f'' with poles {a:.1e}, without them {b:.1e}"); assert!(a < 0.2 * b); }
    }
    /// Local set on the working nodes: values at nodes, derivatives, both precisions, a calm response far from the node and circles at 0.6 of the distance to singular points.
    #[test]
    fn local_set() {
        let p = [0., 0.02, 0.03, 0.05, 0.1, 0.2, 0.28, 0.36, 0.44, 0.54, 0.65, 0.73, 0.8, 0.9, 1., 1.06, 1.12, 1.25, 1.33, 1.42, 1.5, 1.6, 1.7, 1.8, 1.9, 2., 2.12, 2.25, 2.38, 2.5, 2.65, 2.8, 3., 3.2, 3.4, 3.6, 3.9, 4.2, 4.45, 4.7, 5.1];
        let zn: Vec<f64> = p.iter().map(|p| p * p).take(NB).collect(); let n = zn.len(); let q = Nodal::build(&zn, (8., 1., 0.002), Edge::Line, &[]); let z4 = || vec![C(0., 0.); n]; let far = |a: C, b: C| (a.0 - b.0).hypot(a.1 - b.1);
        for (k, z) in zn.iter().enumerate() { for (i, f) in q.at(*z).iter().enumerate() { let e = if i > 0 && i == k { 2. } else { 1. }; assert!((f - e).abs() < 1e-10, "{i} {k} {f}"); } } assert!(q.w.iter().flatten().all(|w| w.abs() < 1e5));
        for z in [C(1e-4, 0.), C(0.0021, 0.0004), C(0.05, 0.), C(1.3, -0.1), C(9., 0.5), C(300., 0.)] { let (mut f, mut d, mut g, mut e, mut a, mut b, mut o) = (z4(), z4(), z4(), z4(), z4(), z4(), z4()); q.exact.at(z, &mut f, &mut d); q.plain(z, &mut g, &mut e); let h = 1e-5 * (z.0 + 0.002);
            q.exact.at(C(z.0 + h, z.1), &mut a, &mut o); q.exact.at(C(z.0 - h, z.1), &mut b, &mut o); for i in 0..n { let s = z.0 + 0.002; assert!(far(f[i], g[i]) < 1e-10 && far(d[i], e[i]) * s < 1e-10, "{z:?} {i}: {:.1e} {:.1e}", far(f[i], g[i]), far(d[i], e[i]) * s); assert!(far((a[i] - b[i]).k(0.5 / h), d[i]) * s < 1e-7 * (1. + far(d[i], C(0., 0.)) * s), "derivative {z:?} {i}"); } }
        let old = Nodal::build(&zn, (8., 0.05, 0.), Edge::Line, &[0.0005, 0.002, 0.007, 0.025, 0.08, 0.3, 1.]); let slope = |q: &Nodal, z: f64| { let (mut f, mut d) = (z4(), z4()); q.exact.at(C(z, 0.), &mut f, &mut d); (2. * z * d[4].0).abs() }; let top = |q: &Nodal| zn[14.min(n - 1)..].iter().map(|z| slope(q, *z)).fold(0., f64::max); if n > 20 { println!("response of node 0.1 at p >= 1: {:.1e}, former set {:.1e}", top(&q), top(&old)); assert!(top(&q) < 1e-3 && top(&old) > 0.5); } assert!((0.05..0.5).contains(&q.room()), "{}", q.room());
    }
    /// Falloff beyond the edge: a function that itself decreases as z^-1.5 is continued with error up to a percent and does not change sign at any z.
    #[test]
    fn falling_edge() {
        let zn = [0., 0.25, 0.64, 1., 1.6, 2.6, 4., 6.25, 9., 13., 18., 26., 39., 56., 100., 144., 196., 289.]; let g = |z: f64| (1. + z / 20.).powf(-1.5); let c = Nodal::coef(&zn.map(g)); let last = g(289.);
        let n = zn.len(); let q = Nodal::with(&zn, (8., 0.03), Edge::Fall(1.5)); let z4 = || vec![C(0., 0.); n]; let (mut p, mut d, mut r, mut e, mut u, mut v) = (z4(), z4(), z4(), z4(), z4(), z4());
        for z in [C(0.4, 0.), C(20., 3.), C(289., 0.), C(320., 0.), C(500., 40.), C(700., 0.)] { q.plain(z, &mut p, &mut d); q.exact.at(z, &mut r, &mut e); let h = 1e-3 * z.0; q.exact.at(C(z.0 + h, z.1), &mut u, &mut v); let mut w = z4(); q.exact.at(C(z.0 - h, z.1), &mut w, &mut v);
            for i in 0..n { let g = |a: C, b: C| (a.0 - b.0).hypot(a.1 - b.1); assert!(g(p[i], r[i]) < 1e-9 && g(d[i], e[i]) < 1e-9, "{z:?} {i} {:?} {:?}", p[i], r[i]); let t = C((u[i].0 - w[i].0) / 2. / h, (u[i].1 - w[i].1) / 2. / h); assert!(g(t, e[i]) * z.0 < 1e-3, "derivative {z:?} {i} {t:?} {:?}", e[i]); } }
        for h in [0.03, 0.1] { let q = Nodal::with(&zn, (8., h), Edge::Fall(1.5)); let f = |z: f64| -> f64 { q.at(z).iter().zip(&c).map(|(a, b)| a * b).sum() }; let mut m = 0f64; for i in 0..120 { let z = 289. * 1.05f64.powi(i); let e = f(z) - last * (289. / z).powf(1.5); m = m.max(e.abs() / last); assert!(f(z) > -2e-3 * last, "{h} {z} {}", f(z) / last); } println!("h {h}: deviation beyond the edge {m:.1e} from the value at the node"); assert!(m < 0.03); let e = zn.iter().map(|z| (f(*z) - g(*z)).abs()).fold(0., f64::max); println!("error at nodes {e:.1e}, largest weight {:.1e}", q.w.iter().flatten().fold(0f64, |m, x| m.max(x.abs()))); assert!(e < 1e-5); }
    }
    #[test]
    fn unit_at_nodes() {
        let zn = init(); for (k, z) in zn.iter().enumerate() { for (i, f) in phi(*z).iter().enumerate() { let e = if i == 0 || (k > 0 && i == k) { [1., 2.][(i > 0) as usize] } else { 1. }; assert!((f - e).abs() < 1e-8, "{i} {k} {f}"); } }
        let v: Vec<f64> = zn.iter().map(|z| 0.02 / (1. + z / 5.)).collect(); let c = Nodal::coef(&v); for (z, v) in zn.iter().zip(&v) { let x: f64 = phi(*z).iter().zip(&c).map(|(a, b)| a * b).sum(); assert!((x - v).abs() < 1e-11); }
        let mut m = 0f64; for i in 0..560 { let z = 0.1 * i as f64; let x: f64 = phi(z).iter().zip(&c).map(|(a, b)| a * b).sum(); m = m.max((x * 50. - 1. / (1. + z / 5.)).abs()); } println!("between nodes {m:.1e}"); assert!(m < 0.015);
    }
    #[test]
    fn derivative_and_differences() {
        init(); exact(true); for z in [0.05, 0.9, 5., 12.3, 40.] { let h = 1e-5; let (a, b, d) = (phi(z + h), phi(z - h), dphi(z)); for i in 0..NB { assert!(((a[i] - b[i]) / (2. * h) - d[i]).abs() < 1e-6 * (1. + d[i].abs()), "{i} {z}: {} {}", (a[i] - b[i]) / (2. * h), d[i]); } }
        for a in [0f64, 1., 2.] { let g = Dd::new(move |z: C, o: &mut [C; NB]| { let p = z + (z * z).k(-1.).exp().k(a); let mut d = [C(0., 0.); NB]; bas(p, o, &mut d); });
            let mut m = 0f64; for x in [0., 0.05, 0.2, 0.5, 0.8, 1.2, 2., 3., 9., 25.] { let (y, w) = (x + 0.14 * reach(x), x + 0.07 * reach(x)); let (f, e, c) = (g.d1(x, y), g.d2(x, w, y), [g.d0(x), g.d0(w), g.d0(y)]); for i in 0..NB { let q = (c[0][i] - c[2][i]) / (x - y); let r = ((c[0][i] - c[1][i]) / (x - w) - (c[1][i] - c[2][i]) / (w - y)) / (x - y); m = m.max((f[i] - q).abs() / (1. + q.abs())).max((e[i] - r).abs() / (1. + r.abs())); } } println!("a = {a}: {m:.1e}"); assert!(m < 1e-6 && m > 0.); }
    }
    /// Tolerance for the local set: the circles near zero have radius 1e-4, and second differences there lose 1e-16 / 1e-8; a captured singularity would give 1e-3 and more. In S near p = 0.02 this is 3e-9 of its size.
    fn loss(tol: f64) -> f64 { if nodes().low > 0. { 1e-8 } else { tol } }
    #[test]
    fn rings_clear() {   // circle of working radius against a circle of 0.7 radius with four times more points: a captured singularity is visible
        init(); exact(true); println!("poles {:?} L h {} limit {:?} variable {}", nodes().pole, nodes().l * nodes().h, bounds(), graded()); let phi = |z: C, o: &mut [C; NB]| { let mut d = [C(0., 0.); NB]; bas(z, o, &mut d); };
        fn go<const N: usize>(name: &str, f: &dyn Fn(C, &mut [C; N]), all: std::sync::Arc<Rings<N>>) { let g = Dd::shared(f, all); let mut w: Vec<(f64, f64, f64)> = vec![];
            for i in 0..52 { let x = 0.0005 * ((i as f64) * 0.2).exp_m1(); for d in [0.02, 0.5, 0.97] { let k = reach(x); let d = d * close() * k; let b = Dd { th: ring(4 * ALL), near: 9., ..Dd::sized(f, 0.7 * k) };
                for v in [&[x, x + d][..], &[x, x + 0.02 * d, x + d], &[x, x + 0.98 * d, x + d]] { let (p, q) = (g.d(v), b.d(v)); let at = g.d0(x); let t = q.iter().chain(&at).fold(1f64, |t, x| t.max(x.abs())); w.push(((0..N).map(|i| (p[i] - q[i]).abs()).fold(0., f64::max) / t, x, d)); } } }
            w.sort_by(|a, b| b.0.total_cmp(&a.0)); println!("{name}: worst (error, x, spread) {}", w[..3].iter().map(|w| format!("({:.1e}, {:.2e}, {:.1e})", w.0, w.1, w.2)).collect::<Vec<_>>().join(" ")); assert!(w[0].0 < loss(1e-10), "{name}: the circle captured a singularity"); }
        for a in [1., 2.] { let r = Reg { a, n: 2, l: 0. }; go(&format!("rho a={a}"), &|z, o: &mut [C; NF]| rho(&r, 1., 1., z, o), rings_rho(&r)); } go("phi", &phi, rings_phi()); exact(false);
    }
    /// Common circles give the same differences as own ones with twice the number of points and double precision: regulator and set, in any thread mode.
    #[test]
    fn shared_rings() {
        init(); let r = Reg { a: 1., n: 2, l: 0. }; let r2 = Reg { a: 2., ..r }; let phi = |z: C, o: &mut [C; NB]| { let mut d = [C(0., 0.); NB]; bas(z, o, &mut d); };
        fn far<const N: usize>(f: &dyn Fn(C, &mut [C; N]), all: std::sync::Arc<Rings<N>>) -> f64 {
            let (a, b) = (Dd { th: ring(2 * ALL), ..Dd::new(f) }, Dd::shared(f, all)); let mut m = 0f64; let mut worst = (0., 0., 0.);
            for x in [0., 0.01, 0.13, 0.4, 0.9, 2.3, 5.7, 7.3, 40., 300., 2000.] { for d in [0.004, 0.03, 0.09, 0.14, 0.93 * close()] { let d = d * reach(x); for v in [&[x, x + d][..], &[x, x, x + d], &[x, x + 0.3 * d, x + d]] {
                let get = |g: &dyn Fn(&[f64]) -> [f64; N], on: bool| { exact(on); let o = g(v); exact(false); o }; let (p, q, w) = (get(&|v| a.d(v), true), get(&|v| b.d(v), false), get(&|v| b.d(v), true)); let at = { exact(true); let o = a.d0(x); exact(false); o }; let t = p.iter().chain(&at).fold(1f64, |t, x| t.max(x.abs())); for i in 0..N { let e = (p[i] - q[i]).abs().max((p[i] - w[i]).abs()) / t; if e > m { m = e; worst = (x, d, t); } } } } } println!("largest at x = {}, spread {:.1e}, size of functions {:.1e}", worst.0, worst.1, worst.2); m }
        let m = [far(&|z, o: &mut [C; NF]| rho(&r, 1., 1., z, o), rings_rho(&r)), far(&|z, o: &mut [C; NF]| rho(&r2, 1., 1., z, o), rings_rho(&r2)), far(&phi, rings_phi())]; println!("error of common circles: regulator a = 1 and 2, set: {:?}", m.map(|m| format!("{m:.1e}"))); assert!(m.iter().all(|m| *m < loss(3e-11)));   // round-off: on 50 functions near zero up to 1.3e-11
    }
}
#[cfg(test)]
mod low {
    use super::*;
    /// Common insertion matrices with factors give the original matrices of each function, small admixtures too.
    #[test]
    fn low_exact() {
        let mut u = 5u64; let mut r = move || { u = u.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (u >> 11) as f64 / (1u64 << 53) as f64 - 0.5 };
        for few in [true, false] { let base: Vec<[f64; 200]> = (0..3).map(|_| std::array::from_fn(|_| r())).collect(); let mut v = Ins { o: vec![[0.3; 100]], c: vec![[0.7; 100]] };
            for _ in 0..2 * NB { let k = [r(), r(), r()]; let x: [f64; 200] = std::array::from_fn(|i| (0..3).map(|n| k[n] * base[n][i]).sum::<f64>() + if few { 0. } else { 1e-6 * r() }); v.o.push(x[..100].try_into().unwrap()); v.c.push(x[100..].try_into().unwrap()); }
            let l = Low::new(&v); assert!(if few { l.m.len() == 3 } else { l.m.len() > 3 }, "{}", l.m.len()); assert_eq!(l.w, [v.o[0], v.c[0]]);
            for i in 0..2 * NB { for (h, x) in [&v.o, &v.c].into_iter().enumerate() { for e in 0..100 { let s: f64 = l.m.iter().enumerate().map(|(q, m)| l.c[q * 2 * NB + i] * m[h][e]).sum(); assert!((s - x[1 + i][e]).abs() < 1e-13, "{few} {i} {h} {e}: {s} {}", x[1 + i][e]); } } } }
    }
}
