//! Right-hand side of the equation for kappa(z) of the fluctuation from graviton and ghost loops: (4 - eta) kappa - 2 z kappa' = L. Regulator and gauge are from the flat background.
use crate::{fun::Pair, geom::*};
use loops::four::F4;
use gamma2::{func::{self, J}, kernel::par, num::gl};
pub use higgs::reg::Reg;
use std::{f64::consts::PI, sync::{Arc, OnceLock}};
/// Propagator: kappa (spin 2, scalar) at z and its first derivative.
pub type Kin<'a> = &'a (dyn Fn(f64) -> [[f64; 2]; 2] + Sync);
/// P, dP/dz, rate dP/dln k at constant momentum. a is the regulator or a single number: then the shape is a e^(-z^2).
pub fn reg(a: impl Into<Reg>, z: f64) -> [f64; 3] { a.into().at(z) }
/// Denominator K = kappa + R and regulator rate y = (4 - eta) R - 2 z R'; the old regulator R = kappa(P) - kappa(z), then K = kappa(P); another one is higgs::reg::Reg::own.
pub fn leg(k: Kin, a: impl Into<Reg>, eta: f64, z: f64) -> [[f64; 2]; 2] { let a = a.into(); let [p, dp, _] = reg(a, z); let (t, c) = a.add(z); let y = k(z); let x = if t == 1. { y } else { k(p) }; let o = [0, 1].map(|i| [x[i][0], (4. - eta) * (x[i][0] - y[i][0]) - 2. * z * (x[i][1] * dp - y[i][1])]); if t == 0. { return o; } [0, 1].map(|i| [(1. - t) * o[i][0] + t * y[i][0] + c[i][0], (1. - t) * o[i][1] + (4. - eta) * c[i][0] - 2. * z * c[i][1]]) }
/// Only the denominators K (spin 2, scalar).
pub fn den(k: Kin, a: &Reg, z: f64) -> [f64; 2] { let (t, c) = a.add(z); if t == 1. { let y = k(z); return [y[0][0] + c[0][0], y[1][0] + c[1][0]]; } let x = k(reg(*a, z)[0]); if t == 0. { return [x[0][0], x[1][0]]; } let y = k(z); [0, 1].map(|i| (1. - t) * x[i][0] + t * y[i][0] + c[i][0]) }
/// Density: points per segment in |q| and in angle. At 0.9 < p < 3.5 there are twice as many angles: the regulator of the second leg changes most steeply in angle there (error of L up to 0.7 % with 8 angles, below 0.1 % with 16).
#[derive(Clone, Copy, Debug)]
pub struct Grid { pub nr: usize, pub na: usize }
#[derive(Clone)]
pub struct Loop { pub a: Reg, /** mass in the vertices of the term u sqrt g */ pub m: f64, one: Vec<Vec<usize>>, two: Vec<Vec<usize>>, ls: Vec<(usize, usize, usize)>, pub z: Vec<f64>, t: Vec<Vec<Node>> }
/// (|q|, angle, weight z dz (2/pi) sin^2): segments in |q| with a boundary at |p|, where the integrand has a kink. far - regulator shape with an e^(-z) tail: the grid is longer, beyond 2.6 twice as sparse.
fn points(l: f64, g: Grid, far: bool) -> Vec<(f64, f64, f64)> {
    let mut e = vec![0., 0.8, 1.6, 2.6]; let mut end = 2.3; if far { e.extend([3.8, higgs::reg::FAR]); end = 4.9; } if l < end { for x in [l, 2. * l, 0.5 * l] { if x < end && e.iter().all(|y| (x - y).abs() > 0.12 * x.min(1.)) { e.push(x); } else if x == l { let j = (1..e.len()).min_by(|&i, &j| (e[i] - x).abs().total_cmp(&(e[j] - x).abs())).unwrap(); e[j] = x; } } } e.sort_by(f64::total_cmp);
    let na = if l > 0.9 && l < if far { 9. } else { 3.5 } { 2 * g.na } else { g.na }; let mut o = vec![]; for w in e.windows(2) { let n = ((g.nr as f64 * (w[1] - w[0]) / if w[0] < 2.59 { 0.8 } else { 1.6 }).ceil() as usize).max(g.nr / 2 + 2); for (r, q) in gl(n, w[0], w[1]) { for i in 1..=na { let t = PI * i as f64 / (na + 1) as f64; o.push((r, t, q * 2. * r.powi(3) * 2. / (na + 1) as f64 * t.sin().powi(2))); } } } o
}
/// Differences of functions (usually C and D) by the list: for each difference all functions in a row.
pub fn diffs<const N: usize>(f: &dyn Fn(f64) -> [J; N], z: &[f64], list: &[Vec<usize>], o: &mut Vec<f64>) { let ev = |z: f64| -> Vec<J> { f(z).to_vec() }; o.clear(); for (t, c) in func::table(&ev, z, list, &|_| true).iter().zip(list) { for d in t { o.push(func::pick(d, c.len())); } } }
#[inline(always)]
pub fn dn(a: &[f64], w: f64, m: f64, f: &[f64]) -> f64 { let mut s = a[0] * w + a[a.len() - 1] * m; for (x, y) in a[1..].iter().zip(f) { s += x * y; } s }
impl Loop {
    /// For the metric form s = 0.
    #[cfg(test)]
    pub fn new(a: impl Into<Reg>, z: &[f64], g: Grid, nt: usize) -> Loop { Loop::at(a, 0., z, g, nt) }
    pub fn at(a: impl Into<Reg>, s: f64, z: &[f64], g: Grid, nt: usize) -> Loop {
        let a = a.into(); let far = a.far(); let (one, two) = (Parts::one(s), Parts::two(s)); let at: Vec<(usize, (f64, f64, f64))> = z.iter().enumerate().flat_map(|(i, z)| points(z.sqrt(), g, far).into_iter().map(move |p| (i, p))).collect();
        let v = par(at.len(), nt, |i| { let (j, (r, t, w)) = at[i]; node(z[j].sqrt(), r, t, w, &one, &two) }); let mut t: Vec<Vec<Node>> = z.iter().map(|_| vec![]).collect(); for (n, (j, _)) in v.into_iter().zip(&at) { t[*j].push(n); }
        Loop { a, m: 0., one: one.list, two: two.list, ls: pairs(), z: z.to_vec(), t }
    }
    pub fn size(&self) -> (usize, usize) { let n = self.t.iter().map(|t| t.len()).sum(); (n, n * 8 * (self.t[0][0].a.len() + self.t[0][0].b.len() + 8)) }
    /// L (spin 2, scalar) at all z: w, f - couplings and functions in the vertices; k, eta - the propagator and its dimension. None - the spin 2 denominator is not positive or that of the scalar changed sign (the sign itself is arbitrary: at C > 0 it is minus).
    pub fn run(&self, w: f64, f: Pair, k: Kin, eta: f64, nt: usize) -> Option<Vec<[f64; 2]>> { par(self.z.len(), nt, |i| self.one(i, w, f, k, eta)).into_iter().collect() }
    fn one(&self, i: usize, w: f64, f: Pair, k: Kin, eta: f64) -> Option<[f64; 2]> {
        let z = self.z[i]; let nl = 2 + 2 * self.one.len(); let n2 = 2 + 2 * self.two.len(); let mut o = [0.; 2]; let (mut d1, mut d2) = (vec![], vec![]); let mut last = (f64::NAN, [[0.; 2]; 2], 0.); let sg = den(k, &self.a, 0.)[1].signum();
        for n in &self.t[i] {
            if n.z != last.0 { let r = reg(self.a, n.z); last = (n.z, leg(k, self.a, eta, n.z), r[2] / (r[0] * r[0])); if last.1[0][0] <= 0. || last.1[1][0] * sg <= 0. { return None; } } let l = last.1; let p1 = reg(self.a, n.z1)[0]; let k1 = den(k, &self.a, n.z1); if k1[0] <= 0. || k1[1] * sg <= 0. { return None; }
            diffs(f, &[z, n.z, n.z1], &self.one, &mut d1); diffs(f, &[z, n.z, 0., n.zs, n.z1], &self.two, &mut d2); let g = [l[0][1] / (l[0][0] * l[0][0]), l[1][1] / (l[1][0] * l[1][0])]; let mut s = [0.; 2];
            for e in 0..2 { for m in 0..2 { let j = 2 * e + m; s[e] -= g[m] * dn(&n.b[j * n2..(j + 1) * n2], w, self.m, &d2); } s[e] += last.2 * (n.g[e][1] - 2. * n.g[e][0] / p1); }
            for ((wv, jo, ji), a) in self.ls.iter().zip(n.a.chunks(nl)) { let v = dn(a, w, self.m, &d1); s[(*wv == 3) as usize] += WAVES[*wv].1 * 4. * g[(*ji == 5) as usize] / k1[(*jo == 5) as usize] * v * v; }
            for e in 0..2 { o[e] += n.w * s[e]; } }
        Some(o.map(|x| x / (8. * PI * PI)))
    }
}
/// The same loops when the functions are given by values at the set nodes: the vertices and denominators are linear in them, so rows are stored, and the gradient is exact. Only Prop depends on a.
/// A vertex row is the product of a small table (geometry, independent of the functions) with the divided differences of the Chebyshev polynomials; the translation to values at the nodes is done once for the whole sum.
/// The vertices are polynomials in the metric form s: first-order ones are linear, second-order ones and ghosts are of degree two. They are stored at s = 0, 1/2 and 1 (the last two - if needed), Mix assembles any s.
pub struct Rows { pub n: usize, pub z: Vec<f64>, b: crate::fun::Basis, ls: Vec<(usize, usize, usize)>, l: [usize; 2], t: Vec<Shell>, /** number of the first point at each z */ from: Vec<usize>, lists: Lists, sets: [OnceLock<Arc<Flat>>; 3], /** how to compute the missing ones */ make: (Grid, bool, usize, String) }
/// Geometry of all points in a row: a - first-order vertices [w, C and D by the list of differences, m] by the list pairs, b - second-order (external, internal mode), g - ghosts.
pub struct Flat { a: Vec<f64>, b: Vec<f64>, g: Vec<[[f64; 2]; 2]> }
/// Vertices at some s: one table or three with weights.
pub struct Mix { t: Vec<Arc<Flat>>, w: [[f64; 3]; 2] }
impl Mix {
    /// Vertices of point h: la and lb - count of numbers per point in a and b; o - place for assembly.
    #[inline(always)]
    fn at<'a>(&'a self, h: usize, la: usize, lb: usize, o: &'a mut (Vec<f64>, Vec<f64>)) -> (&'a [f64], &'a [f64], [[f64; 2]; 2]) {
        let (i, j) = (h * la..(h + 1) * la, h * lb..(h + 1) * lb); let [x, y, z] = match &self.t[..] { [t] => return (&t.a[i], &t.b[j], t.g[h]), [x, y, z] => [x, y, z], _ => unreachable!() }; let [q, l] = self.w; o.0.clear(); o.1.clear();
        o.0.extend(x.a[i.clone()].iter().zip(&z.a[i]).map(|(x, z)| l[0] * x + l[2] * z)); o.1.extend(x.b[j.clone()].iter().zip(&y.b[j.clone()]).zip(&z.b[j]).map(|((x, y), z)| q[0] * x + q[1] * y + q[2] * z)); (&o.0, &o.1, [0, 1].map(|e| [0, 1].map(|k| q[0] * x.g[h][e][k] + q[1] * y.g[h][e][k] + q[2] * z.g[h][e][k])))
    }
}
/// Weights of the values at s = 0, 1/2, 1: for a second-degree polynomial and for a linear one.
pub fn weights(s: f64) -> [[f64; 3]; 2] { [[(1. - s) * (1. - 2. * s), 4. * s * (1. - s), s * (2. * s - 1.)], [1. - s, 0., s]] }
/// Points with one external z and one |q|: for each angle z1 and weight. Their difference rows are largely shared.
struct Ring { z: f64, at: Vec<(f64, f64)> }
/// Rings of one external z and the rows of polynomial differences of all rings in a row, by n: first those common to the ring, then the own ones of each angle (Lists).
struct Shell { rings: Vec<Ring>, f: Vec<f64> }
/// Which differences the vertices need. Points: 0 - external z, 1 - z = q^2, 2 - zero, 3 - zs = (q - p)^2, 4 - z1 = (q + p)^2.
/// Differences without 3 and 4 do not depend on the angle (common); for the others only the differences with 4 (own) are stored: the angles are placed symmetrically, and zs of an angle is z1 of the mirror one.
struct Lists { common: Vec<Vec<usize>>, own: Vec<Vec<usize>>, /** where the differences of the lists Parts::one and Parts::two lie */ at: [Vec<Place>; 2] }
#[derive(Clone, Copy)]
enum Place { Common(usize), Own(usize), Twin(usize) }
impl Place { /** number of a row in a ring with nc common, no own rows and na angles, for angle a */ #[inline(always)] fn row(self, nc: usize, no: usize, na: usize, a: usize) -> usize { match self { Place::Common(i) => i, Place::Own(i) => nc + a * no + i, Place::Twin(i) => nc + (na - 1 - a) * no + i } } }
impl Lists {
    fn new(one: &[Vec<usize>], two: &[Vec<usize>]) -> Lists {
        let (mut common, mut own) = (vec![], vec![]); let find = |v: &mut Vec<Vec<usize>>, c: Vec<usize>| v.iter().position(|x| *x == c).unwrap_or_else(|| { v.push(c); v.len() - 1 });
        let mut put = |c: Vec<usize>| if c.contains(&3) { assert!(!c.contains(&4), "difference in zs and z1 at once"); Place::Twin(find(&mut own, c.into_iter().map(|x| if x == 3 { 4 } else { x }).collect())) } else if c.contains(&4) { Place::Own(find(&mut own, c)) } else { Place::Common(find(&mut common, c)) };
        let at = [one.iter().map(|c| put(c.iter().map(|x| [0, 1, 4][*x]).collect())).collect(), two.iter().map(|c| put(c.clone())).collect()]; Lists { common, own, at }
    }
}
/// Divided differences of all set functions at points z: the same to the bit as func::table and func::pick, but values and pairs are computed once for all lists and without intermediate tables.
struct Split<'a> { ev: &'a dyn Fn(f64) -> Vec<J>, z: Vec<f64>, f: Vec<Vec<J>>, two: Vec<Vec<f64>> }
impl<'a> Split<'a> {
    fn new(ev: &'a dyn Fn(f64) -> Vec<J>, z: Vec<f64>) -> Split<'a> { Split { ev, f: z.iter().map(|z| ev(*z)).collect(), two: vec![vec![]; z.len() * z.len()], z } }
    fn pair(&mut self, a: usize, b: usize) -> usize { let i = a * self.z.len() + b; if self.two[i].is_empty() { self.two[i] = func::dd2(self.ev, self.z[a], self.z[b], &self.f[a], &self.f[b]); } i }
    /// Row over points c.
    fn row(&mut self, c: &[usize], o: &mut Vec<f64>) { match *c {
        [a] => o.extend(self.f[a].iter().map(|x| x[0])), [a, b] => { let i = self.pair(a, b); o.extend(&self.two[i]); }
        [a, b, d] => { let mut i = [a, b, d]; i.sort_by(|x, y| self.z[*x].total_cmp(&self.z[*y])); let h = self.z[i[2]] - self.z[i[0]]; if h > func::NEAR { let (x, y) = (self.pair(i[0], i[1]), self.pair(i[1], i[2])); o.extend(self.two[x].iter().zip(&self.two[y]).map(|(x, y)| (y - x) / h)); } else { o.extend(func::dd3(self.ev, [self.z[a], self.z[b], self.z[d]], [&self.f[a], &self.f[b], &self.f[d]])); } }
        _ => unreachable!() } }
}
#[inline(always)]
fn four(v: &[f64]) -> F4 { F4::set([v[0], v[1], v[2], v[3]]) }
/// (f, a) and (f, b) in one pass.
#[inline(always)]
fn both(f: &[f64], a: &[f64], b: &[f64]) -> [f64; 2] {
    let n = f.len(); let (a, b) = (&a[..n], &b[..n]); let mut s = [[F4::ZERO; 2]; 2]; let m = n / 8 * 8; for j in (0..m).step_by(8) { for k in 0..2 { let x = four(&f[j + 4 * k..]); s[0][k] = x.madd(four(&a[j + 4 * k..]), s[0][k]); s[1][k] = x.madd(four(&b[j + 4 * k..]), s[1][k]); } }
    let mut o = s.map(|s| (s[0] + s[1]).total()); for j in m..n { o[0] += f[j] * a[j]; o[1] += f[j] * b[j]; } o
}
/// o[k] += sum g[l][k] x (row l) for four receivers at once; rows of f in a row, by skip + n, the first skip numbers of a row are skipped.
fn spread(f: &[f64], skip: usize, n: usize, g: &[[f64; 4]], o: [&mut [f64]; 4]) {
    let [a, b, c, d] = o; let mut o: [&mut [f64]; 4] = [&mut a[..n], &mut b[..n], &mut c[..n], &mut d[..n]]; let m = n / 4 * 4;
    // 24 rows each: that many fit in the near cache together with the receivers
    for (f, g) in f.chunks(24 * (skip + n)).zip(g.chunks(24)) {
        for j in (0..m).step_by(4) { let mut s = o.each_ref().map(|o| four(&o[j..])); for (f, g) in f.chunks_exact(skip + n).zip(g) { let x = four(&f[skip + j..]); for k in 0..4 { s[k] = x.madd(F4::all(g[k]), s[k]); } } for k in 0..4 { o[k][j..j + 4].copy_from_slice(&s[k].get()); } }
        for j in m..n { for (f, g) in f.chunks_exact(skip + n).zip(g) { for k in 0..4 { o[k][j] += g[k] * f[skip + j]; } } }
    }
}
/// Version of the geometry file: raise it on any change of the vertices (geom.rs) or of the order of fields.
const VERSION: u64 = 3;
fn mix(h: u64, k: u64) -> u64 { (h ^ k).wrapping_mul(0x100000001b3).rotate_left(29) }
/// Geometry of points from a file (it is one for all a and states, and takes a minute to compute, each metric form has its own) or by calculation with writing into it. Key - z, density, metric form and sizes; dir empty - no file. At the end of the file is a checksum: a corrupted one is recomputed.
fn nodes(z: &[f64], g: Grid, at: &[(usize, (f64, f64, f64))], one: &Parts, two: &Parts, nt: usize, dir: &str) -> Vec<Node> {
    debug_assert_eq!(one.s, two.s); let run = || par(at.len(), nt, |i| { let (j, (r, t, w)) = at[i]; node(z[j].sqrt(), r, t, w, one, two) }); if dir.is_empty() { return run(); }
    let mut h = 0xcbf29ce484222325u64; let mut key = vec![VERSION, g.nr as u64, g.na as u64, at.len() as u64, one.len() as u64, two.len() as u64, one.s.to_bits()]; key.extend(z.iter().map(|x| x.to_bits())); key.extend(at.iter().flat_map(|a| [a.1.0.to_bits(), a.1.1.to_bits()])); for k in key { h = mix(h, k); } let sum = |b: &[u8]| b.chunks_exact(8).fold(h, |h, b| mix(h, u64::from_le_bytes(b.try_into().unwrap())));
    let name = format!("{dir}/geom_{h:016x}.bin"); let (na, nb) = (pairs().len() * one.len(), 4 * two.len()); let len = 8 + na + nb;
    if let Ok(v) = std::fs::read(&name) { let body = 8 * len * at.len(); if v.len() == body + 8 && sum(&v[..body]).to_le_bytes() == v[body..] { return v[..body].chunks_exact(8 * len).map(|c| { let x: Vec<f64> = c.chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect(); Node { z: x[0], z1: x[1], zs: x[2], w: x[3], g: [[x[4], x[5]], [x[6], x[7]]], a: x[8..8 + na].to_vec(), b: x[8 + na..].to_vec() } }).collect(); } }
    let v = run(); let mut o = Vec::with_capacity(8 * len * v.len() + 8); for n in &v { assert!(n.a.len() == na && n.b.len() == nb); for x in [n.z, n.z1, n.zs, n.w, n.g[0][0], n.g[0][1], n.g[1][0], n.g[1][1]].iter().chain(&n.a).chain(&n.b) { o.extend(x.to_le_bytes()); } } o.extend(sum(&o).to_le_bytes()); let tmp = format!("{name}.{}", std::process::id()); if std::fs::write(&tmp, &o).is_ok() { let _ = std::fs::rename(&tmp, &name); } v
}
/// Denominators and rates at a given a: r, r' - rows for w and the function; phi1 - P and P^2 phi_j(P) at z1. add - added terms t c g to the denominator, R and R' and to the denominator at z1 (Reg::add), they do not depend on the state.
pub struct Prop { t: Vec<Vec<Leg>> }
/// Denominators of a ring: rows k, r, r' and k1 of each angle in a row, by n + 1; for an angle - P(z1) and the added terms.
struct Leg { f: Vec<f64>, gh: f64, add: [[f64; 2]; 2], at: Vec<(f64, [f64; 2])> }
/// Value, derivative in eta and gradient with respect to [m, w_T, w_S, C.., D..] separately from the propagators and from the vertices (the latter - with respect to [w, C.., D.., m]).
pub struct Val { pub v: f64, pub e: f64, pub g: Vec<f64>, pub gv: Vec<f64> }
/// Sum of products with eight accumulators: the compiler does not change the order of addition itself, and without this the loop is not vectorized.
#[inline(always)]
pub fn sum(a: &[f64], b: &[f64]) -> f64 { let (x, y) = (a.chunks_exact(8), b.chunks_exact(8)); let mut t: f64 = x.remainder().iter().zip(y.remainder()).map(|(a, b)| a * b).sum(); let mut s = [0.; 8]; for (a, b) in x.zip(y) { for i in 0..8 { s[i] += a[i] * b[i]; } } for x in s { t += x; } t }
/// Row of kappa(p) and its derivative with respect to [w, function coefficients].
fn krow(b: &crate::fun::Basis, p: f64) -> (Vec<f64>, Vec<f64>) { let f = b.raw(p); let mut k = vec![p]; let mut d = vec![1.]; for f in f { k.push(p * p * f[0]); d.push(2. * p * f[0] + p * p * f[1]); } (k, d) }
impl Flat { fn of(v: Vec<Node>) -> Flat { let mut o = Flat { a: Vec::with_capacity(v.len() * v[0].a.len()), b: Vec::with_capacity(v.len() * v[0].b.len()), g: Vec::with_capacity(v.len()) }; for n in v { o.a.extend(n.a); o.b.extend(n.b); o.g.push(n.g); } o } }
/// Set for eval_all: propagator state, vertex couplings, added term to the rate of legs in the loop rings (along) and its factor, rate of the vertex couplings themselves.
pub struct Set<'a> { pub x: &'a [f64], pub v: &'a [f64], pub add: Option<(&'a [Vec<[f64; 2]>], f64)>, pub vt: Option<&'a [f64]> }
/// The same in Chebyshev coefficients and the sign of the scalar denominator.
struct Load<'a> { x: &'a [f64], v: &'a [f64], add: Option<(&'a [Vec<[f64; 2]>], f64)>, vt: Option<Vec<f64>>, sg: f64 }
impl Rows {
    #[cfg(test)]
    pub fn new(b: &crate::fun::Basis, z: &[f64], g: Grid, nt: usize, dir: &str) -> Rows { Rows::to(b, z, g, false, nt, dir) }
    /// far - grid for regulator shapes with an e^(-z) tail.
    pub fn to(b: &crate::fun::Basis, z: &[f64], g: Grid, far: bool, nt: usize, dir: &str) -> Rows {
        let (one, two) = (Parts::one(0.), Parts::two(0.)); let n = b.z.len(); let at = Rows::places(z, g, far); let ev = |z: f64| -> Vec<J> { b.raw(z) }; let geo = nodes(z, g, &at, &one, &two, nt, dir);
        let lists = Lists::new(&one.list, &two.list); let from: Vec<usize> = (0..=z.len()).map(|j| at.partition_point(|a| a.0 < j)).collect();
        let t = par(z.len(), nt, |j| { let mut s = Shell { rings: vec![], f: vec![] }; for q in geo[from[j]..from[j + 1]].chunk_by(|a, b| a.z == b.z) {
            let na = q.len(); for a in 0..na { assert!((q[a].zs - q[na - 1 - a].z1).abs() <= 1e-12 * (z[j] + q[a].z), "the angles are placed asymmetrically"); }
            if s.f.is_empty() { s.f.reserve_exact((from[j + 1] - from[j]) / na * (lists.common.len() + na * lists.own.len()) * n); }
            let mut f = Split::new(&ev, [z[j], q[0].z, 0.].into_iter().chain(q.iter().map(|q| q.z1)).collect()); for c in &lists.common { f.row(c, &mut s.f); } for a in 0..na { for c in &lists.own { let c: Vec<usize> = c.iter().map(|x| if *x == 4 { 3 + a } else { *x }).collect(); f.row(&c, &mut s.f); } }
            s.rings.push(Ring { z: q[0].z, at: q.iter().map(|q| (q.z1, q.w)).collect() }); } s });
        Rows { n, z: z.to_vec(), b: b.clone(), ls: pairs(), l: [one.len(), two.len()], t, from, lists, sets: [OnceLock::from(Arc::new(Flat::of(geo))), OnceLock::new(), OnceLock::new()], make: (g, far, nt, dir.into()) }
    }
    /// Function of |q|^2 on the loop rings: [external z][ring].
    pub fn along(&self, f: &dyn Fn(f64) -> [f64; 2]) -> Vec<Vec<[f64; 2]>> { self.t.iter().map(|t| t.rings.iter().map(|q| f(q.z)).collect()).collect() }
    /// Loop points at all external z: (z number, (|q|, angle, weight)).
    fn places(z: &[f64], g: Grid, far: bool) -> Vec<(usize, (f64, f64, f64))> { z.iter().enumerate().flat_map(|(i, z)| points(z.sqrt(), g, far).into_iter().map(move |p| (i, p))).collect() }
    /// Vertices at metric form s. A point is assembled already during the calculation, in the processor cache: assembling the whole table in advance takes twice as long (new memory pages) and holds another 0.4 GB.
    pub fn mix(&self, s: f64) -> Mix {
        let at = |i: usize| self.sets[i].get_or_init(|| { let (g, far, nt, dir) = &self.make; let s = 0.5 * i as f64; Arc::new(Flat::of(nodes(&self.z, *g, &Rows::places(&self.z, *g, *far), &Parts::one(s), &Parts::two(s), *nt, dir))) }).clone(); let i = [0., 0.5, 1.].iter().position(|x| s == *x); Mix { w: weights(s), t: match i { Some(i) => vec![at(i)], None => vec![at(0), at(1), at(2)] } }
    }
    pub fn size(&self) -> (usize, usize) { let n = self.from[self.z.len()]; (n, 8 * (n * (self.ls.len() * self.l[0] + 4 * self.l[1] + 6) + self.t.iter().map(|t| t.f.len()).sum::<usize>())) }
    pub fn prop(&self, b: &crate::fun::Basis, a: impl Into<Reg>, nt: usize) -> Prop {
        let a = a.into(); Prop { t: par(self.t.len(), nt, |i| self.t[i].rings.iter().map(|q| {
            let flat = |p: f64| -> Vec<f64> { std::iter::once(p).chain(b.flat(p).iter().map(|f| p * p * f)).collect() }; let blend = |t: f64, x: &mut Vec<f64>, y: &[f64]| for (x, y) in x.iter_mut().zip(y) { *x = (1. - t) * *x + t * y; };
            let [p, dp, rd] = reg(a, q.z); let (t, add) = a.add(q.z); let (k0, d0) = krow(b, q.z); let (mut k, d) = if t == 1. { (k0.clone(), d0.clone()) } else { krow(b, p) }; let mut r: Vec<f64> = k.iter().zip(&k0).map(|(x, y)| x - y).collect(); let mut d: Vec<f64> = d.iter().zip(&d0).map(|(x, y)| x * dp - y).collect(); if t != 0. { blend(t, &mut k, &k0); for x in r.iter_mut().chain(&mut d) { *x *= 1. - t; } }
            let mut f = Vec::with_capacity((3 + q.at.len()) * k.len()); f.extend(k); f.extend(r); f.extend(d);
            let at = q.at.iter().map(|(z1, _)| { let p1 = reg(a, *z1)[0]; let (t, c) = a.add(*z1); let mut k1 = flat(if t == 1. { *z1 } else { p1 }); if t != 0. && t != 1. { blend(t, &mut k1, &flat(*z1)); } f.extend(k1); (p1, [c[0][0], c[1][0]]) }).collect(); Leg { f, gh: rd / (p * p), add, at } }).collect()) }
    }
    /// f - vertices (mix), x - state [m, w_T, w_S, C.., D..], v - vertex couplings [w, C.., D.., m]. None - the spin 2 denominator is not positive or that of the scalar changed sign (the sign itself is arbitrary: at C > 0 it is minus).
    pub fn eval(&self, f: &Mix, p: &Prop, x: &[f64], v: &[f64], eta: f64, grad: bool, nt: usize) -> Option<Vec<[Val; 2]>> { self.eval_all(f, p, &[Set { x, v, add: None, vt: None }], eta, grad, nt)?.pop() }
    /// The same for several sets at once, in one pass over the tables: [set][external z].
    pub fn eval_all(&self, f: &Mix, p: &Prop, sets: &[Set], eta: f64, grad: bool, nt: usize) -> Option<Vec<Vec<[Val; 2]>>> {
        let n = self.n; let turn = |x: &[f64], k: usize| -> Vec<f64> { let mut o = x[..k].to_vec(); o.extend(self.b.coef(&x[k..k + n])); o.extend(self.b.coef(&x[k + n..k + 2 * n])); o.extend(&x[k + 2 * n..]); o }; let own: Vec<(Vec<f64>, Vec<f64>)> = sets.iter().map(|s| (turn(s.x, 3), turn(s.v, 1))).collect();
        let l = p.t.last()?.last()?; let all: Vec<Load> = own.iter().zip(sets).map(|((x, v), s)| Load { x, v, add: s.add, vt: s.vt.map(|v| turn(v, 1)), sg: (x[0] + self.part(&l.f[l.f.len() - n - 1..], x)[1] + l.at.last().unwrap().1[1]).signum() }).collect(); let r: Vec<Vec<[Val; 2]>> = par(self.z.len(), nt, |i| self.at(i, f, p, &all, eta, grad)).into_iter().collect::<Option<_>>()?;
        let mut o: Vec<Vec<[Val; 2]>> = sets.iter().map(|_| Vec::with_capacity(r.len())).collect(); for r in r { for (o, r) in o.iter_mut().zip(r) { o.push(r); } } Some(o)
    }
    /// Fraction of the state without m in kappa of both modes from the row [P, P^2 phi..]; works for r, r' too.
    fn part(&self, k: &[f64], x: &[f64]) -> [f64; 2] { let n = self.n; let [c, d] = both(&k[1..1 + n], &x[3..3 + n], &x[3 + n..3 + 2 * n]); [x[1] * k[0] + d, -0.5 * x[2] * k[0] - 1.5 * c] }
    fn at(&self, i: usize, f: &Mix, p: &Prop, sets: &[Load], eta: f64, grad: bool) -> Option<Vec<[Val; 2]>> {
        let (n, nv, [la, lb]) = (self.n, 2 + 2 * self.n, self.l); let lp = self.ls.len() * la; let mut keep = (vec![], vec![]); let mut all: Vec<[Val; 2]> = sets.iter().map(|_| [0, 1].map(|_| Val { v: 0., e: 0., g: vec![0.; 3 + 2 * n], gv: vec![0.; nv] })).collect(); let (nc, no) = (self.lists.common.len(), self.lists.own.len());
        // small vectors of vertices [w, <difference, C>, <difference, D>.., m] and gradients with respect to them; val and gr - values and gradients over the rows of the ring, gl - over the rows of the denominators: [external mode e][C, D or mode m]
        let mut vs = self.l.map(|l| vec![0.; l]); let mut ds = self.l.map(|l| [vec![0.; l], vec![0.; l]]); let (mut val, mut gr, mut gl) = (vec![], vec![], vec![]); let (mut ts, mut vat) = (vs.clone(), vec![]); let (mut h, mut from) = (self.from[i], 0); let last = 1 + 2 * n;
        for (ring, (q, l)) in self.t[i].rings.iter().zip(&p.t[i]).enumerate() {
            let na = q.at.len(); let nr = nc + na * no; let rows = &self.t[i].f[from..from + nr * n]; from += nr * n; h += na;
            for (Load { x, v, add: more, vt, sg }, o) in sets.iter().zip(&mut all) {
            let sg = *sg; for v2 in &mut vs { let l = v2.len(); v2[0] = v[0]; v2[l - 1] = v[last]; } if let Some(v) = vt { for v2 in &mut ts { let l = v2.len(); v2[0] = v[0]; v2[l - 1] = v[last]; } vat.clear(); vat.extend(rows.chunks_exact(n).map(|f| both(f, &v[1..1 + n], &v[1 + n..last]))); } val.clear(); val.extend(rows.chunks_exact(n).map(|f| both(f, &v[1..1 + n], &v[1 + n..last]))); if grad { gr.clear(); gr.resize(nr, [0.; 4]); gl.clear(); gl.resize(3 + na, [0.; 4]); }
            let leg = |j: usize| self.part(&l.f[j * (n + 1)..(j + 1) * (n + 1)], x); let plus = |x: [f64; 2], y: [f64; 2]| [x[0] + y[0], x[1] + y[1]]; let [c, e] = l.add; let (k, r, d) = (plus(leg(0), [x[0] + c[0], x[0] + e[0]]), plus(leg(1), [c[0], e[0]]), plus(leg(2), [c[1], e[1]])); if k[0] <= 0. || k[1] * sg <= 0. { return None; }
            let y = [0, 1].map(|m| (4. - eta) * r[m] - 2. * q.z * d[m] + more.map_or(0., |a| a.1 * a.0[i][ring][m])); let g = [0, 1].map(|m| y[m] / (k[m] * k[m]));
            for (a, ((_, w), (p1, add))) in q.at.iter().zip(&l.at).enumerate() {
                let (ga, gb, gg) = f.at(h - na + a, lp, 4 * lb, &mut keep); let k1 = plus(leg(3 + a), [x[0] + add[0], x[0] + add[1]]); if k1[0] <= 0. || k1[1] * sg <= 0. { return None; }
                let mut s = [[0.; 2]; 2]; let mut u = [[0.; 2]; 2]; let mut vr = [[0.; 2]; 2]; // factors at g of the internal mode and derivatives with respect to k1; vr - from the vertex rate
                for (v, at) in vs.iter_mut().zip(&self.lists.at) { for (v, c) in v[1..].chunks_exact_mut(2).zip(at) { v.copy_from_slice(&val[c.row(nc, no, na, a)]); } } let [va, vb] = &vs; if vt.is_some() { for (v, at) in ts.iter_mut().zip(&self.lists.at) { for (v, c) in v[1..].chunks_exact_mut(2).zip(at) { v.copy_from_slice(&vat[c.row(nc, no, na, a)]); } } } if grad { for d in ds.iter_mut().flatten() { d.fill(0.); } } let [da, db] = &mut ds;
                for e in 0..2 { for m in 0..2 { let j = 2 * e + m; let b = &gb[j * lb..(j + 1) * lb]; s[e][m] -= sum(b, vb); if grad { for (o, b) in db[e].iter_mut().zip(b) { *o -= w * g[m] * b; } } } }
                for ((wv, jo, ji), a) in self.ls.iter().zip(ga.chunks_exact(la)) { let (e, h, m) = ((*wv == 3) as usize, (*jo == 5) as usize, (*ji == 5) as usize); let t = sum(a, va); let c = 4. * WAVES[*wv].1 / k1[h]; s[e][m] += c * t * t; u[e][h] -= c * t * t * g[m] / k1[h]; if grad { let f = 2. * w * c * t * g[m]; for (o, a) in da[e].iter_mut().zip(a) { *o += f * a; } }
                    if vt.is_some() { let x = c * sum(a, &ts[0]) / k[m]; vr[e][m] -= x * t; u[e][h] += x * t / k1[h]; if grad { for (o, a) in da[e].iter_mut().zip(a) { *o -= w * x * a; } } } }
                // rate of vertices: d~(V / k) = V d~(1 / k) + V' / k, for the bubble the derivative is split equally between the two lines
                if vt.is_some() { for e in 0..2 { for m in 0..2 { let j = 2 * e + m; let x = vr[e][m] + sum(&gb[j * lb..(j + 1) * lb], &ts[1]) / k[m]; o[e].v += w * x; if grad { gl[0][j] -= w * x / k[m]; o[e].g[0] -= w * x / k[m]; } } } }
                if grad { for (d, at) in ds.iter().zip(&self.lists.at) { for e in 0..2 { let d = &d[e]; o[e].gv[0] += d[0]; o[e].gv[last] += d[d.len() - 1]; for (d, c) in d[1..].chunks_exact(2).zip(at) { let g = &mut gr[c.row(nc, no, na, a)]; g[2 * e] += d[0]; g[2 * e + 1] += d[1]; } } } }
                for e in 0..2 { let o = &mut o[e]; o.v += w * (s[e][0] * g[0] + s[e][1] * g[1] + l.gh * (gg[e][1] - 2. * gg[e][0] / p1)); for m in 0..2 { let c = w * s[e][m] / (k[m] * k[m]); o.e -= c * r[m]; if grad { let f = -2. * c * y[m] / k[m]; let h = w * u[e][m]; let j = 2 * e + m; gl[0][j] += f; gl[1][j] += (4. - eta) * c; gl[2][j] -= 2. * q.z * c; gl[3 + a][j] = h; o.g[0] += f + h; } } }
            }
            if grad {
                // spin 2 sees w_T and D, the scalar - w_S / -2 and C / (-2 / 3)
                for (g, f) in gl.iter_mut().zip(l.f.chunks_exact(n + 1)) { for e in 0..2 { o[e].g[1] += g[2 * e] * f[0]; o[e].g[2] -= 0.5 * g[2 * e + 1] * f[0]; g[2 * e + 1] *= -1.5; } }
                let [x, y] = o; { let ((c, d), (e, f)) = (x.g[3..].split_at_mut(n), y.g[3..].split_at_mut(n)); spread(&l.f, 1, n, &gl, [d, c, f, e]); } let ((c, d), (e, f)) = (x.gv[1..last].split_at_mut(n), y.gv[1..last].split_at_mut(n)); spread(rows, 0, n, &gr, [c, d, e, f]);
            }
            }
        }
        if grad { let back = |g: &mut [f64]| for g in g.chunks_mut(n) { let t = self.b.turn(g); g.copy_from_slice(&t); }; for o in all.iter_mut().flatten() { back(&mut o.g[3..]); back(&mut o.gv[1..1 + 2 * n]); } }
        let c = 1. / (8. * PI * PI); for o in all.iter_mut().flatten() { o.v *= c; o.e *= c; for x in o.g.iter_mut().chain(&mut o.gv) { *x *= c; } } Some(all)
    }
}
#[cfg(test)]
mod tests { use super::*; use crate::sys::taylor;
    /// Graviton loops do not change if the denominators and vertex couplings are multiplied by one number: at K' = K and V' = V their rate is zero at every point. Only the ghosts remain.
    #[test]
    fn scale() { let b = crate::fun::Basis::new(6, 0.3, 30.); let n = 6; let q = Rows::new(&b, &[0.02, 0.4, 3.], Grid { nr: 3, na: 4 }, 2, ""); let a = Reg::gauss(1.).with([0.04, -0.08]); let f = q.mix(0.); let p = q.prop(&b, a, 2); let mut x = vec![0.03, 0.02, 0.05]; x.extend(b.z.iter().map(|z| 0.1 / (1. + z))); x.extend(b.z.iter().map(|z| 0.6 / (1. + 0.3 * z))); let mut v = vec![0.04]; v.extend(b.z.iter().map(|z| -0.2 + 0.1 * z / (1. + z))); v.extend(b.z.iter().map(|z| 0.5 / (1. + z))); v.push(0.01);
        let (c, d) = (b.coef(&x[3..3 + n]), b.coef(&x[3 + n..])); let kin = |z: f64| { let (c, d) = (b.jet(&c, z), b.jet(&d, z)); [[x[0] + x[1] * z + d[0] * z * z, x[1] + 2. * d[0] * z + d[1] * z * z], [x[0] - 0.5 * x[2] * z - 1.5 * c[0] * z * z, -0.5 * x[2] - 3. * c[0] * z - 1.5 * c[1] * z * z]] }; let k = q.along(&|z| den(&kin, &a, z)); let at = |add, vt| q.eval_all(&f, &p, &[Set { x: &x, v: &v, add, vt }], 0.3, false, 2).unwrap().pop().unwrap(); let (o, y, t) = (at(None, None), at(Some((&k[..], 0.7)), Some(&v.iter().map(|v| 0.7 * v).collect::<Vec<_>>()[..])), at(Some((&k[..], 0.7)), None));
        for i in 0..3 { for s in 0..2 { println!("{} {} {}", o[i][s].v, y[i][s].v, t[i][s].v); assert!((o[i][s].v - y[i][s].v).abs() < 1e-11 * (1. + t[i][s].v.abs()) && (o[i][s].v - t[i][s].v).abs() > 1e-4); } } }
    /// Ring rows against func::table and func::pick: common and own ones - to the bit, mirror ones - to rounding; points far, close, very close and coinciding.
    #[test]
    fn split_exact() { let b = crate::fun::Basis::bent(9, 0.3, 324., 0.); let ev = |z: f64| b.raw(z); let (one, two) = (Parts::one(0.).list, Parts::two(0.).list); let l = Lists::new(&one, &two); let (nc, no) = (l.common.len(), l.own.len()); assert_eq!((nc, no), (9, 6));
        for (z, q, z1) in [(1., 2., [0.5, 3.]), (0.02, 0.05, [0.03, 0.1]), (2., 2., [4., 2.05]), (1.3, 0.7, [1.3, 1.3]), (0.05, 0.05, [0.05, 0.05]), (5., 5.1, [5.3, 5.05])] { let mut f = Split::new(&ev, vec![z, q, 0., z1[0], z1[1]]); let mut o = vec![]; for c in &l.common { f.row(c, &mut o); } for a in 0..2 { for c in &l.own { f.row(&c.iter().map(|x| if *x == 4 { 3 + a } else { *x }).collect::<Vec<_>>(), &mut o); } }
            for a in 0..2 { for (list, at, zs) in [(&one, &l.at[0], vec![z, q, z1[a]]), (&two, &l.at[1], vec![z, q, 0., z1[1 - a], z1[a]])] { for ((t, c), p) in func::table(&ev, &zs, list, &|_| true).iter().zip(list).zip(at) { let k = p.row(nc, no, 2, a); for (d, o) in t.iter().zip(&o[k * 9..]) { assert!(func::pick(d, c.len()).to_bits() == o.to_bits(), "{c:?} at {zs:?}"); } } } } } }
    /// spread against a plain sum: more rows than a batch, the length is not a multiple of four, the first number of a row is skipped.
    #[test]
    fn spread_plain() { let (n, l) = (10, 31); let x = |i: usize| ((i * 7 + 3) as f64).sin(); let f: Vec<f64> = (0..(n + 1) * l).map(x).collect(); let g: Vec<[f64; 4]> = (0..l).map(|i| std::array::from_fn(|k| x(5000 + 4 * i + k))).collect(); let mut o = vec![vec![0.5; n]; 4]; let [a, b, c, d] = &mut o[..] else { panic!() }; spread(&f, 1, n, &g, [a, b, c, d]);
        for k in 0..4 { for j in 0..n { let e = 0.5 + (0..l).map(|i| g[i][k] * f[i * (n + 1) + 1 + j]).sum::<f64>(); assert!((o[k][j] - e).abs() < 1e-14); } } }
    /// Test functions: C = c0 + c1 / (1 + z / 3), D = d0 + d1 exp(-(z / 2.5)^2).
    fn trial(c: [f64; 2], d: [f64; 2]) -> impl Fn(f64) -> [J; 2] + Sync { move |z| { let v = func::var(z); let p = func::div(&func::cst(1.), &[1. + z / 3., 1. / 3., 0., 0.]); let e = func::exp(&func::sc(-0.16, &func::mul(&v, &v))); [func::add(&func::cst(c[0]), c[1], &p), func::add(&func::cst(d[0]), d[1], &e)] } }
    pub fn kin<'a>(u: f64, w: f64, f: &'a (dyn Fn(f64) -> [J; 2] + Sync)) -> impl Fn(f64) -> [[f64; 2]; 2] + Sync + 'a { move |z| { let [c, d] = f(z); [[-u + w * z + d[0] * z * z, w + 2. * d[0] * z + d[1] * z * z], [-u - 0.5 * w * z - 1.5 * c[0] * z * z, -0.5 * w - 3. * c[0] * z - 1.5 * c[1] * z * z]] } }
    /// Against a separately written vertex code (e^h, a = 2, z = 2): u = -0.18, w = 0.03, C = -(0.4 + 0.1 / (1 + z / 3)), D = 0.03 + 0.01 exp(-(z / 2.5)^2); eta = 0 and 0.7.
    #[test]
    fn older() { let f = trial([-0.4, -0.1], [0.03, 0.01]); let k = kin(-0.18, 0.03, &f); let l = Loop::new(2., &[2.], Grid { nr: 16, na: 24 }, 4); for (e, v) in [(0., [-0.121183757, 0.520549319]), (0.7, [-0.112436566, 0.485081285])] { let o = l.run(0.03, &f, &k, e, 4).unwrap()[0]; for i in 0..2 { assert!((o[i] - v[i]).abs() < 3e-6, "{o:?}"); } } }
    /// Logarithms at constant C, D without w and u: the shift from the background S_D = 798, S_C = 180 r^2 + 180 r + 10 (r = C / D) reduces to one field factor: dS_C = -0.6 r dS_D. And the mass: both projections at z = 0 are equal.
    #[test]
    fn universal() { let z: Vec<f64> = (0..6).map(|i| 0.05 * (1. - (PI * (i as f64 + 0.5) / 6.).cos())).collect(); let l = Loop::new(2., &z, Grid { nr: 16, na: 14 }, 4); for r in [0.3, 1., 3.] { let f = trial([r, 0.], [1., 0.]); let k = kin(0., 0., &f); let v = l.run(0., &f, &k, 0., 4).unwrap(); let c = |s: usize| taylor(&z, &v.iter().map(|x| x[s]).collect::<Vec<_>>()); let (t, s) = (c(0), c(1)); let (sd, sc) = (960. * PI * PI * t[2], 384. * PI * PI * s[2]); let (x, y) = (sc - 180. * r * r - 180. * r - 10., -0.6 * r * (sd - 798.)); println!("r {r}: S_D {sd:.3} S_C {sc:.3}; {x:.3} against {y:.3}; mass {:.6e} {:.6e}", t[0], s[0]); assert!((x - y).abs() < 0.5 && (t[0] - s[0]).abs() < 1e-5 * (1. + t[0].abs())); } }
    /// The logarithm S_D at constant C = D without w and mass is the same for all regulator shapes and at R = c g: 843.926 for e^(-z^2), a = 2 (universal).
    #[test]
    fn shapes() { let z: Vec<f64> = (0..5).map(|i| 0.05 * (1. - (PI * (i as f64 + 0.5) / 5.).cos())).collect(); let mut l = Loop::new(Reg::new(1.8, higgs::reg::EXP), &z, Grid { nr: 10, na: 12 }, 4); let f = trial([1., 0.], [1., 0.]); let k = kin(0., 0., &f); for a in [l.a, Reg::new(3.2, higgs::reg::BOSE), l.a.with([0.7, -0.9]), Reg::gauss(2.).with([2., -1.])] { l.a = a; let v = l.run(0., &f, &k, 0., 4).unwrap(); let c = |s: usize| taylor(&z, &v.iter().map(|x| x[s]).collect::<Vec<_>>()); let (t, s) = (c(0), c(1)); let (sd, sc) = (960. * PI * PI * t[2], 384. * PI * PI * s[2]); println!("{a:?}: S_D {sd:.3} S_C {sc:.3}; mass {:.6e} {:.6e}", t[0], s[0]); assert!((sd - 843.926).abs() < 1. && (sc - 370. + 0.6 * (sd - 798.)).abs() < 1. && (t[0] - s[0]).abs() < 1e-5 * (1. + t[0].abs())); } }
    /// The working 8 angles against 20 at external p = 1.5 with an e^(-z) tail: without doubling the error is 7 times above the tolerance.
    #[test]
    fn dense() { let g = Reg::new(1.8, higgs::reg::EXP); let f = trial([-0.4, -0.1], [0.03, 0.01]); let k = kin(-0.18, 0.03, &f); let [x, y] = [8, 20].map(|na| Loop::new(g, &[2.25], Grid { nr: 8, na }, 4).run(0.03, &f, &k, 0.3, 4).unwrap()[0]); println!("{x:?} {y:?}"); for s in 0..2 { assert!((x[s] - y[s]).abs() < 1e-5 * (1. + y[s].abs())); } }
    /// Geometry through a file: the same as by calculation; a corrupted file is not accepted.
    #[test]
    fn stored() { let dir = std::env::temp_dir().join(format!("fluct_{}", std::process::id())); std::fs::create_dir_all(&dir).unwrap(); let d = dir.to_str().unwrap(); let b = crate::fun::Basis::new(8, 0.3, 64.); let g = Grid { nr: 4, na: 4 }; let same = |x: &Rows, y: &Rows| { let (p, q) = (x.mix(0.), y.mix(0.)); p.t[0].a == q.t[0].a && p.t[0].b == q.t[0].b && p.t[0].g == q.t[0].g && x.t.iter().zip(&y.t).all(|(x, y)| x.f == y.f && x.rings.iter().zip(&y.rings).all(|(x, y)| x.at == y.at)) }; let r = Rows::new(&b, &[1.3], g, 1, ""); assert!(same(&r, &Rows::new(&b, &[1.3], g, 1, d)) && same(&r, &Rows::new(&b, &[1.3], g, 1, d))); let f = std::fs::read_dir(&dir).unwrap().next().unwrap().unwrap().path(); let mut v = std::fs::read(&f).unwrap(); v[200] ^= 1; std::fs::write(&f, &v).unwrap(); assert!(same(&r, &Rows::new(&b, &[1.3], g, 1, d))); std::fs::remove_dir_all(&dir).unwrap(); }
    /// Rows against a direct calculation with the same functions; gradient and derivative in eta - against differences. The regulator is the old one, halfway to c g, and c g.
    #[test]
    fn rows() { let b = crate::fun::Basis::new(8, 0.3, 64.); let zs = b.z.clone(); let n = zs.len(); let c: Vec<f64> = zs.iter().map(|z| 0.1 + 0.1 / (1. + z)).collect(); let d: Vec<f64> = zs.iter().map(|z| 0.03 + 0.02 / (1. + z)).collect(); let (m, wt, ws) = (0.03, 0.02, 0.05);
        let (cc, dc) = (b.coef(&c), b.coef(&d)); let f = |z: f64| [b.jet(&cc, z), b.jet(&dc, z)]; let k = |z: f64| { let [c, d] = f(z); [[m + wt * z + d[0] * z * z, wt + 2. * d[0] * z + d[1] * z * z], [m - 0.5 * ws * z - 1.5 * c[0] * z * z - 0.2 * 0., -0.5 * ws - 3. * c[0] * z - 1.5 * c[1] * z * z]] };
        let g = Grid { nr: 6, na: 8 }; let ze = [0.05, 1.3, 9.]; let mut l = Loop::new(2., &ze, g, 4); let r = Rows::new(&b, &ze, g, 4, ""); for own in [[0.; 4], [0.4, 0.05, -0.06, 0.], [1., 0.05, -0.06, 0.]] { l.a = Reg { own, ..Reg::gauss(2.) }; let p = r.prop(&b, l.a, 2); let mut x = vec![m, wt, ws]; x.extend(&c); x.extend(&d); let v = |x: &[f64]| { let mut v = vec![x[1]]; v.extend(&x[3..]); v.push(0.); v }; let f0 = r.mix(0.); let o = r.eval(&f0, &p, &x, &v(&x), 0.3, true, 2).unwrap(); let q = l.run(wt, &f, &k, 0.3, 2).unwrap();
        for (o, q) in o.iter().zip(&q) { for s in 0..2 { assert!((o[s].v - q[s]).abs() < 1e-8 * (1. + q[s].abs()), "{} {}", o[s].v, q[s]); } }
        for j in 0..3 + 2 * n { let h = 1e-6; let at = |t: f64| { let mut y = x.clone(); y[j] += t; r.eval(&f0, &p, &y, &v(&y), 0.3, false, 2).unwrap() }; let (u, w) = (at(h), at(-h)); for i in 0..3 { for s in 0..2 { let e = (u[i][s].v - w[i][s].v) / (2. * h); let mut a = o[i][s].g[j]; if j == 1 { a += o[i][s].gv[0]; } if j > 2 { a += o[i][s].gv[j - 2]; } assert!((a - e).abs() < 1e-4 * (1. + e.abs()), "{i} {s} {j}: {a} {e}"); } } }
        let (u, w) = (r.eval(&f0, &p, &x, &v(&x), 0.301, false, 2).unwrap(), r.eval(&f0, &p, &x, &v(&x), 0.299, false, 2).unwrap()); for i in 0..3 { for s in 0..2 { assert!(((u[i][s].v - w[i][s].v) / 0.002 - o[i][s].e).abs() < 1e-8); } } } }
    /// Part of L at w p^2 for constant C, D: slope in z for spin 2 and scalar; w separately in the propagation and in the vertices; and the logarithm of the top for the rate 4 kappa - 2 z kappa' of the whole kinetic term. The one-loop coefficient does not depend on the regulator. When w is everywhere, spin 2 and scalar agree (w_T = w_S), while the rate of propagation alone (without the rate of w in the vertices) gives them different logarithms.
    #[test]
    fn planck() { let z = [0.004, 0.008, 0.016, 0.032]; let pi = 16. * PI * PI; let slope = |l: &[[f64; 2]]| [0, 1].map(|i| pi * crate::sys::taylor(&z, &l.iter().map(|l| l[i]).collect::<Vec<_>>())[1]);
        let lp = Loop::new(Reg::gauss(1.).with([1., -1.]), &z, Grid { nr: 12, na: 14 }, 3); let tops = [4., 8.]; let (one, two) = (Parts::one(0.), Parts::two(0.)); let na = 14;
        let shell: Vec<Vec<Vec<Node>>> = tops.windows(2).map(|w| z.iter().map(|z| gl(8, w[0], w[1]).into_iter().flat_map(|(r, q)| (1..=na).map(move |i| { let t = PI * i as f64 / (na + 1) as f64; (r, t, q * 2. * r.powi(3) * 2. / (na + 1) as f64 * t.sin().powi(2)) })).map(|(r, t, w)| node(z.sqrt(), r, t, w, &one, &two)).collect()).collect()).collect();
        for (c, d) in [(1., 1.), (0.5, 1.), (1., 0.5)] { let f = |_: f64| [[c, 0., 0., 0.], [d, 0., 0., 0.]]; let e = 1e-3; let kin = |w: f64| move |z: f64| [[w * z + d * z * z, w + 2. * d * z], [-0.5 * w * z - 1.5 * c * z * z, -0.5 * w - 3. * c * z]];
            let dif = |a: Vec<[f64; 2]>, b: Vec<[f64; 2]>| -> Vec<[f64; 2]> { a.iter().zip(&b).map(|(a, b)| [0, 1].map(|i| (a[i] - b[i]) / (2. * e))).collect() }; let run = |v: f64, w: f64| lp.run(v, &f, &kin(w), 0., 3).unwrap(); let line = slope(&dif(run(0., e), run(0., -e))); let both = slope(&dif(run(e, e), run(-e, -e)));
            // rate 4 kappa - 2 z kappa' on the shell: w both in the vertices and in the propagation
            let full = |sh: &Vec<Vec<Node>>, w: f64| -> Vec<[f64; 2]> { let mut l = lp.clone(); l.a = l.a.with([0., 0.]); l.t = sh.clone(); let k = kin(w); let nl = 2 + 2 * l.one.len(); let n2 = 2 + 2 * l.two.len(); (0..z.len()).map(|i| { let mut o = [0.; 2]; let (mut d1, mut d2) = (vec![], vec![]); for n in &l.t[i] { let [a, b] = k(n.z); let g = [a, b].map(|x| (4. * x[0] - 2. * n.z * x[1]) / (x[0] * x[0])); let k1 = k(n.z1); diffs(&f, &[z[i], n.z, n.z1], &l.one, &mut d1); diffs(&f, &[z[i], n.z, 0., n.zs, n.z1], &l.two, &mut d2); let mut s = [0.; 2]; for e in 0..2 { for m in 0..2 { let j = 2 * e + m; s[e] -= g[m] * dn(&n.b[j * n2..(j + 1) * n2], w, 0., &d2); } }
                for ((wv, jo, ji), a) in l.ls.iter().zip(n.a.chunks(nl)) { let v = dn(a, w, 0., &d1); s[(*wv == 3) as usize] += WAVES[*wv].1 * 4. * g[(*ji == 5) as usize] / k1[(*jo == 5) as usize][0] * v * v; } for e in 0..2 { o[e] += n.w * s[e]; } } o.map(|x| x / (8. * PI * PI)) }).collect() };
            let log: Vec<[f64; 2]> = shell.iter().map(|s| slope(&dif(full(s, e), full(s, -e))).map(|x| x / 2f64.ln())).collect();
            println!("LOG C {c} D {d}: w everywhere {both:.5?}; only in propagation {line:.5?}; rate of the whole kinetic term, per ln q: {log:.5?}");
            let need = -5. * c / (d * d) - 2.1296 / d + 0.4506 / c; assert!((both[0] - need).abs() < 1e-3 * need.abs() && (both[1] + 0.5 * need).abs() < 2e-3 * need.abs()); for i in 0..2 { assert!((log[0][i] + 2. * line[i]).abs() < 2e-3 * line[i].abs()); } assert!((line[1] + 0.5 * line[0]).abs() > 0.2 * line[0].abs()); } }

}
