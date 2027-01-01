//! Derivation of the data/*.txt fractions: loop coefficients in front of products of propagators.
//! The background is constant: X^a_m = d_m phi^a, F^b_mn; for the fermion momentum p, order p^1. Needed are the second derivatives of the Lagrangian L(h, X, F)
//! and the matrices E_am(h, X, F) from psi-bar gamma_a E_am d_m psi, then the average over directions of q.
//! The calculation is exact: residues modulo p = 2^64 - 2^32 + 1, which has i, sqrt 2 and roots of unity of degree 51; the fraction is restored at the end.
//! Modes: Our - g^-1 = exp(-h), tr h = 0; Lin - g = 1 + h, scalar mode delta_mn (beta = 0); Lin1 - mode delta/6 + qq/3 (beta = 1).
use std::collections::BTreeMap;
use std::ops::{Add, AddAssign, Mul, Neg, Sub};

const P: u64 = 0xffff_ffff_0000_0001;
const EPS: u64 = 0xffff_ffff;
/// Residue modulo P.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub struct Fp(u64);
impl Add for Fp { type Output = Fp; #[inline(always)] fn add(self, o: Fp) -> Fp { let (s, c) = self.0.overflowing_add(o.0); let (t, b) = s.overflowing_sub(P); Fp(if c || !b { t } else { s }) } }
impl Sub for Fp { type Output = Fp; #[inline(always)] fn sub(self, o: Fp) -> Fp { let (s, b) = self.0.overflowing_sub(o.0); Fp(if b { s.wrapping_add(P) } else { s }) } }
impl Neg for Fp { type Output = Fp; #[inline(always)] fn neg(self) -> Fp { Fp(0) - self } }
impl AddAssign for Fp { #[inline(always)] fn add_assign(&mut self, o: Fp) { *self = *self + o; } }
impl Mul for Fp { type Output = Fp; #[inline(always)] fn mul(self, o: Fp) -> Fp {
    let x = self.0 as u128 * o.0 as u128; let (lo, hi) = (x as u64, (x >> 64) as u64); // 2^64 = 2^32 - 1, 2^96 = -1
    let (mut t, b) = lo.overflowing_sub(hi >> 32); if b { t = t.wrapping_sub(EPS); } let (mut r, c) = t.overflowing_add((hi & EPS) * EPS); if c { r = r.wrapping_add(EPS); } Fp(if r >= P { r - P } else { r }) } }
impl Fp {
    pub const O: Fp = Fp(0); pub const I: Fp = Fp(1);
    pub fn int(x: i64) -> Fp { if x < 0 { -Fp(x.unsigned_abs()) } else { Fp(x as u64) } }
    pub fn pow(self, mut e: u64) -> Fp { let (mut b, mut r) = (self, Fp::I); while e > 0 { if e & 1 == 1 { r = r * b; } b = b * b; e >>= 1; } r }
    pub fn inv(self) -> Fp { assert!(self.0 != 0); self.pow(P - 2) }
    pub fn frac(n: i64, d: i64) -> Fp { Fp::int(n) * Fp::int(d).inv() }
    /// Primitive root of degree n; 7 generates the whole group.
    pub fn root(n: u64) -> Fp { assert!((P - 1) % n == 0); Fp(7).pow((P - 1) / n) }
    /// The fraction with this residue. For a random residue a fraction with numerator and denominator up to 10^6 would be found with probability about 10^-7, so the size check catches errors.
    pub fn rat(self) -> (i64, i64) {
        let (mut a, mut b, mut s, mut t) = (P as i128, self.0 as i128, 0i128, 1i128); while b > 1 << 31 { let q = a / b; (a, b) = (b, a - q * b); (s, t) = (t, s - q * t); }
        let (n, d) = if t < 0 { (-b, -t) } else { (b, t) }; assert!(n.abs() < 1_000_000 && d < 1_000_000, "not a fraction: {self:?}"); (n as i64, d as i64)
    }
}
fn show(x: Fp) -> String { let (n, d) = x.rat(); if d == 1 { n.to_string() } else { format!("{n}/{d}") } }

/// Number with two small added terms: value, derivatives in the first and in the second, mixed.
#[derive(Clone, Copy, Default)]
struct H([Fp; 4]);
impl Add for H { type Output = H; #[inline(always)] fn add(self, o: H) -> H { H(std::array::from_fn(|i| self.0[i] + o.0[i])) } }
impl AddAssign for H { #[inline(always)] fn add_assign(&mut self, o: H) { *self = *self + o; } }
impl Mul for H { type Output = H; #[inline(always)] fn mul(self, o: H) -> H { let (a, b) = (self.0, o.0); H([a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[2] * b[0], a[0] * b[3] + a[3] * b[0] + a[1] * b[2] + a[2] * b[1]]) } }
impl H { fn num(x: Fp) -> H { H([x, Fp::O, Fp::O, Fp::O]) } fn by(self, c: Fp) -> H { H(self.0.map(|x| x * c)) } }
type H4 = [[H; 4]; 4];
fn hm(a: &H4, b: &H4) -> H4 { let mut c = H4::default(); for i in 0..4 { for k in 0..4 { for j in 0..4 { c[i][j] += a[i][k] * b[k][j]; } } } c }
fn hdot(a: &H4, b: &H4) -> H { let mut s = H::default(); for i in 0..4 { for j in 0..4 { s += a[i][j] * b[i][j]; } } s }
fn hsum(it: impl Iterator<Item = H>) -> H { it.fold(H::default(), |s, x| s + x) }
/// c0 + c1 h + c2 h^2.
fn series(h: &H4, h2: &H4, c1: Fp, c2: Fp) -> H4 { std::array::from_fn(|i| std::array::from_fn(|j| h[i][j].by(c1) + h2[i][j].by(c2) + H::num(if i == j { Fp::I } else { Fp::O }))) }

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Mode { Our, Lin, Lin1 }
type M4 = [[Fp; 4]; 4];
const PAIR: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
/// Orthonormal basis of symmetric matrices.
fn sym() -> Vec<M4> { let z = Fp::root(8); let r = (z + z.inv()) * Fp::frac(1, 2); let mut o = vec![]; for i in 0..4 { for j in i..4 { let mut b = M4::default(); if i == j { b[i][i] = Fp::I; } else { b[i][j] = r; b[j][i] = r; } o.push(b); } } o } // r = 2^(-1/2)
/// Background.
#[derive(Clone)]
struct Back { x: Vec<[Fp; 4]>, f: Vec<M4> }
/// Lagrangian: L2, g1, g2, f1..f4, m1, m2; matrices E: free, s1, s2, t1, t2.
struct Lag { l: [H; 9], e: [H4; 5] }
impl Back {
    fn n(&self) -> usize { 10 + 4 * self.x.len() + 6 * self.f.len() }
    /// Fields h (10), dX (4 per scalar), dF (6 per vector) get added terms: the i-th field the first, the j-th the second.
    fn lag(&self, sym: &[M4], mode: Mode, i: usize, j: usize) -> Lag {
        let y = |k: usize| H([Fp::O, if k == i { Fp::I } else { Fp::O }, if k == j { Fp::I } else { Fp::O }, Fp::O]); let q = |n, d| Fp::frac(n, d);
        let mut h = H4::default(); for k in [i, j] { if k < 10 && (k == i || i != j) { for a in 0..4 { for b in 0..4 { h[a][b] += y(k).by(sym[k][a][b]); } } if i == j { break; } } } let h2 = hm(&h, &h);
        let one = H::num(Fp::I); let t = hsum((0..4).map(|a| h[a][a])); let t2 = hsum((0..4).map(|a| h2[a][a]));
        let (gi, e, sg, isg) = if mode == Mode::Our { (series(&h, &h2, q(-1, 1), q(1, 2)), series(&h, &h2, q(-1, 2), q(1, 8)), one, one) }
            else { (series(&h, &h2, q(-1, 1), Fp::I), series(&h, &h2, q(-1, 2), q(3, 8)), one + t.by(q(1, 2)) + (t * t).by(q(1, 8)) + t2.by(q(-1, 4)), one + t.by(q(-1, 2)) + (t * t).by(q(1, 8)) + t2.by(q(1, 4))) };
        let (ns, nv) = (self.x.len(), self.f.len()); let x: Vec<[H; 4]> = (0..ns).map(|a| std::array::from_fn(|m| H::num(self.x[a][m]) + y(10 + 4 * a + m))).collect();
        let f: Vec<H4> = (0..nv).map(|b| { let mut f: H4 = std::array::from_fn(|m| std::array::from_fn(|n| H::num(self.f[b][m][n]))); for (k, (m, n)) in PAIR.into_iter().enumerate() { let v = y(10 + 4 * ns + 6 * b + k); f[m][n] += v; f[n][m] += v.by(-Fp::I); } f }).collect();
        let dual = |f: &H4| { let mut r = H4::default(); for (m, n, a, b) in [(0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2), (2, 3, 0, 1), (3, 1, 0, 2), (1, 2, 0, 3)] { r[m][n] = f[a][b]; r[n][m] = f[b][a]; } r }; // F F~: the metric enters only through 1/sqrt g
        let tr = |f: &H4| -> H4 { std::array::from_fn(|i| std::array::from_fn(|j| f[j][i])) };
        let (mut xx, mut ff) = (H4::default(), H4::default()); for x in &x { for m in 0..4 { for n in 0..4 { xx[m][n] += x[m] * x[n]; } } } let up: Vec<H4> = f.iter().map(|f| { let a = hm(f, &gi); let b = hm(&a, &tr(f)); for m in 0..4 { for n in 0..4 { ff[m][n] += b[m][n]; } } hm(&gi, &a) }).collect();
        let xg: Vec<[H; 4]> = x.iter().map(|x| std::array::from_fn(|n| hsum((0..4).map(|m| x[m] * gi[m][n])))).collect(); let dl: Vec<H4> = f.iter().map(dual).collect();
        // sums: trace and sum of squares of the matrices X X, F F, F F~ over field indices
        let sums = |n: usize, g: &dyn Fn(usize, usize) -> H| { let (mut t, mut s) = (H::default(), H::default()); for a in 0..n { for b in 0..n { let v = g(a, b); if a == b { t += v; } s += v * v; } } (t, s) };
        let (tx, qx) = sums(ns, &|a, b| hsum((0..4).map(|m| xg[a][m] * x[b][m]))); let (tf, qf) = sums(nv, &|a, b| hdot(&up[a], &f[b])); let (td, qd) = sums(nv, &|a, b| hdot(&f[a], &dl[b])); let gfg = hm(&hm(&gi, &ff), &gi);
        let l = [sg * (tx.by(q(1, 2)) + tf.by(q(1, 4))), (sg * tx * tx).by(q(1, 8)), (sg * qx).by(q(1, 4)), (sg * tf * tf).by(q(1, 8)), (sg * qf).by(q(1, 8)), (isg * qd).by(q(1, 8)), (isg * td * td).by(q(1, 8)), (sg * hdot(&gfg, &xx)).by(q(1, 2)), (sg * tx * tf).by(q(1, 4))];
        let by = |a: &H4, c: H| -> H4 { a.map(|r| r.map(|x| x * c)) }; Lag { l, e: [by(&e, sg), by(&hm(&hm(&e, &xx), &gi), sg), by(&e, sg * tx), by(&hm(&hm(&e, &ff), &gi), sg), by(&e, sg * tf)] }
    }
}

/// Rectangular matrix.
#[derive(Clone)]
struct Mat { r: usize, c: usize, v: Vec<Fp> }
impl Mat {
    fn new(r: usize, c: usize) -> Mat { Mat { r, c, v: vec![Fp::O; r * c] } }
    fn at(&self, i: usize, j: usize) -> Fp { self.v[i * self.c + j] }
    fn set(&mut self, i: usize, j: usize, x: Fp) { self.v[i * self.c + j] = x; }
    fn mul(&self, o: &Mat) -> Mat { assert_eq!(self.c, o.r); let mut m = Mat::new(self.r, o.c); for i in 0..self.r { for k in 0..self.c { let x = self.at(i, k); if x == Fp::O { continue; } for j in 0..o.c { m.v[i * o.c + j] += x * o.v[k * o.c + j]; } } } m }
    fn t(&self) -> Mat { let mut m = Mat::new(self.c, self.r); for i in 0..self.r { for j in 0..self.c { m.set(j, i, self.at(i, j)); } } m }
    /// Trace of a b.
    fn tr(&self, o: &Mat) -> Fp { let mut s = Fp::O; for i in 0..self.r { for j in 0..self.c { s += self.at(i, j) * o.at(j, i); } } s }
    /// Trace of a b over a block: rows of a from rows, columns of a from cols.
    fn tr_in(&self, o: &Mat, rows: &std::ops::Range<usize>, cols: &std::ops::Range<usize>) -> Fp { let mut s = Fp::O; for i in rows.clone() { for j in cols.clone() { let x = self.at(i, j); if x != Fp::O { s += x * o.at(j, i); } } } s }
    fn block(&self, rows: std::ops::Range<usize>, cols: std::ops::Range<usize>) -> Mat { let mut m = Mat::new(rows.len(), cols.len()); for (a, i) in rows.enumerate() { for (b, j) in cols.clone().enumerate() { m.set(a, b, self.at(i, j)); } } m }
    /// Keep columns cols, zero the rest.
    fn only(&self, cols: &std::ops::Range<usize>) -> Mat { let mut m = self.clone(); for i in 0..m.r { for j in 0..m.c { if !cols.contains(&j) { m.set(i, j, Fp::O); } } } m }
}
/// Solution of a x = b (rows of b - several right sides by columns).
fn solve(mut a: Vec<Vec<Fp>>, mut b: Vec<Vec<Fp>>) -> Vec<Vec<Fp>> {
    let n = a.len(); for k in 0..n { let p = (k..n).find(|&i| a[i][k] != Fp::O).expect("degenerate system"); a.swap(p, k); b.swap(p, k); let d = a[k][k].inv(); a[k].iter_mut().chain(&mut b[k]).for_each(|x| *x = *x * d);
        for i in 0..n { let c = a[i][k]; if i != k && c != Fp::O { let (ak, bk) = (a[k].clone(), b[k].clone()); for (x, y) in a[i].iter_mut().zip(ak).chain(b[i].iter_mut().zip(bk)) { *x = *x - c * y; } } } } b
}
/// Points u = cos^2 with rational cosine and sine and weights for which the average of u^k equals mom(k) for k < n: [(cos, sin, weight)].
fn nodes(n: usize, from: i64, mom: impl Fn(i64) -> Fp) -> Vec<(Fp, Fp, Fp)> {
    let p: Vec<(Fp, Fp)> = (0..n as i64).map(|k| { let t = from + k; (Fp::frac(1 - t * t, 1 + t * t), Fp::frac(2 * t, 1 + t * t)) }).collect(); let a = (0..n as u64).map(|k| p.iter().map(|(c, _)| (*c * *c).pow(k)).collect()).collect(); let b = (0..n as i64).map(|k| vec![mom(k)]).collect();
    solve(a, b).into_iter().zip(p).map(|(w, (c, s))| (c, s, w[0])).collect()
}
/// Average over S^3 of even polynomials of degree up to 12. q = (cos A e^(i f1), sin A e^(i f2)): u = cos^2 A is uniformly distributed, for the angles - a lattice of 51 points f1 = 4 x, f2 = -3 x: an even function has harmonics a f1 + b f2 with even a + b, and at |a| + |b| <= 12 the condition 4 a = 3 b (mod 51) is satisfied only by zero.
fn sphere(from: i64) -> Vec<([Fp; 4], Fp)> {
    let z = Fp::root(51); let i = Fp::root(4); let (h, hi) = (Fp::frac(1, 2), (i + i).inv()); let cs = |k: u64| { let (a, b) = (z.pow(k % 51), z.pow(51 - k % 51)); ((a + b) * h, (a - b) * hi) };
    nodes(7, from, |k| Fp::frac(1, k + 1)).into_iter().flat_map(|(c, s, w)| (0..51).map(move |k| { let ((c1, s1), (c2, s2)) = (cs(4 * k), cs(48 * k)); ([c * c1, c * s1, s * c2, s * s2], w * Fp::frac(1, 51)) })).collect()
}
/// Free graviton propagators at |q| = 1 in the sym basis: spin 2 and scalar mode (S at tr h = 0, otherwise R).
fn grav(q: &[Fp; 4], sym: &[M4], mode: Mode) -> [Mat; 2] {
    let id = |i: usize, j: usize| if i == j { Fp::I } else { Fp::O }; let th: M4 = std::array::from_fn(|i| std::array::from_fn(|j| id(i, j) - q[i] * q[j])); let th3 = Fp::frac(1, 3);
    let (s, c): (M4, Fp) = match mode { Mode::Our => (std::array::from_fn(|i| std::array::from_fn(|j| q[i] * q[j] - id(i, j) * Fp::frac(1, 4))), Fp::frac(4, 3)), Mode::Lin => (std::array::from_fn(|i| std::array::from_fn(|j| id(i, j))), Fp::I), Mode::Lin1 => (std::array::from_fn(|i| std::array::from_fn(|j| id(i, j) * Fp::frac(1, 6) + q[i] * q[j] * th3)), Fp::I) };
    let dot = |a: &M4, b: &M4| { let mut s = Fp::O; for i in 0..4 { for j in 0..4 { s += a[i][j] * b[i][j]; } } s }; let mm = |a: &M4, b: &M4| { let mut c = M4::default(); for i in 0..4 { for k in 0..4 { for j in 0..4 { c[i][j] += a[i][k] * b[k][j]; } } } c };
    let (mut t, mut g) = (Mat::new(10, 10), Mat::new(10, 10)); let sb: Vec<Fp> = sym.iter().map(|b| dot(&s, b)).collect(); let tb: Vec<Fp> = sym.iter().map(|b| dot(&th, b)).collect();
    for (i, b) in sym.iter().enumerate() { let x = mm(&mm(&th, b), &th); for j in 0..10 { t.set(i, j, dot(&x, &sym[j]) - tb[i] * tb[j] * th3); g.set(i, j, c * sb[i] * sb[j]); } } [t, g]
}
fn scalar_kind(mode: Mode) -> char { if mode == Mode::Our { 'S' } else { 'R' } }
/// Row of the transition matrix: field number k through (h, chi^a, A^b) at momentum q; the i at q is moved into the fields. dX_m = q_m chi, dF_mn = q_m A_n - q_n A_m.
fn embed(q: &[Fp; 4], ns: usize, k: usize) -> Vec<(usize, Fp)> {
    if k < 10 { vec![(k, Fp::I)] } else if k < 10 + 4 * ns { vec![(10 + (k - 10) / 4, q[(k - 10) % 4])] } else { let j = k - 10 - 4 * ns; let (m, n) = PAIR[j % 6]; let o = 10 + ns + 4 * (j / 6); vec![(o + n, q[m]), (o + m, -q[n])] }
}
/// B^T h B, h - matrix over fields.
fn low(h: &Mat, b: &[Vec<(usize, Fp)>], n: usize) -> Mat { let mut a = Mat::new(h.r, n); for i in 0..h.r { for (j, l) in b.iter().enumerate() { let x = h.at(i, j); if x != Fp::O { for &(k, c) in l { a.v[i * n + k] += x * c; } } } } let mut o = Mat::new(n, n); for (i, l) in b.iter().enumerate() { let row = &a.v[i * n..(i + 1) * n]; if row.iter().all(|x| *x == Fp::O) { continue; } for &(k, c) in l { for (o, x) in o.v[k * n..(k + 1) * n].iter_mut().zip(row) { if *x != Fp::O { *o += c * *x; } } } } o }

type Key = (String, String);
type Out = BTreeMap<Key, Fp>;
fn key(kinds: &str, g: &[&str]) -> Key { let mut k: Vec<char> = kinds.chars().collect(); k.sort(); let mut g = g.to_vec(); g.sort(); (k.into_iter().collect(), g.concat()) }
/// Sums over directions: the terms come in the same order, so the key is built once, at the first direction.
#[derive(Default)]
struct Sum { k: Vec<Key>, v: Vec<Fp>, n: usize }
impl Sum { fn add(&mut self, k: impl FnOnce() -> Key, v: Fp) { if self.n == self.k.len() { self.k.push(k()); self.v.push(Fp::O); } self.v[self.n] += v; self.n += 1; } fn out(self) -> Out { let mut o = Out::new(); for (k, v) in self.k.into_iter().zip(self.v) { *o.entry(k).or_default() += v; } o } }
const POT: [&str; 8] = ["g1", "g2", "f1", "f2", "f3", "f4", "m1", "m2"];
const FER: [&str; 4] = ["s1", "s2", "t1", "t2"];

/// Hessians of L2 and of the eight couplings in the fields.
fn hessians(bg: &Back, sym: &[M4], mode: Mode) -> Vec<Mat> { let n = bg.n(); let mut o = vec![Mat::new(n, n); 9]; for i in 0..n { for j in 0..=i { let l = bg.lag(sym, mode, i, j).l; for k in 0..9 { let v = l[k].0[3]; o[k].set(i, j, v); o[k].set(j, i, v); } } } o }
/// (1/2) Tr ln of order 2 and 4 in the background: {(species, couplings): number}. M - mixing of h with fields from L2, V - h h from L2, x, y, z - parts of a coupling: fields-fields, h-fields, h h.
fn potential(bg: &Back, sym: &[M4], mode: Mode, dirs: &[([Fp; 4], Fp)]) -> (Out, Out) {
    let hs = hessians(bg, sym, mode); let ns = bg.x.len(); let nm = ns + 4 * bg.f.len(); let n = 10 + nm; let (mut o2, mut o4) = (Sum::default(), Sum::default()); let q = Fp::frac; let sc = scalar_kind(mode); let hk = ['T', sc]; let mk = [('P', 0..ns), ('A', ns..nm)];
    for (d, w) in dirs { (o2.n, o4.n) = (0, 0); let w = *w; let b: Vec<_> = (0..bg.n()).map(|k| embed(d, ns, k)).collect(); let g = grav(d, sym, mode); let l: Vec<Mat> = hs.iter().map(|h| low(h, &b, n)).collect(); let v = l[0].block(0..10, 0..10); let m = l[0].block(0..10, 10..n);
        let part: Vec<(&str, Mat, Mat, Mat)> /* name, x, y^T, z */ = POT.iter().zip(&l[1..]).map(|(k, l)| (*k, l.block(10..n, 10..n), l.block(10..n, 0..10), l.block(0..10, 0..10))).collect(); let full = 0..10;
        let gv: Vec<Mat> = g.iter().map(|g| g.mul(&v)).collect(); let md: Vec<Mat> = mk.iter().map(|(_, r)| m.only(r)).collect(); let gm: Vec<Mat> = g.iter().map(|g| g.mul(&m)).collect();
        let gs: Vec<Vec<Mat>> = gm.iter().map(|gm| md.iter().map(|md| gm.mul(&md.t())).collect()).collect(); // G_k M D_l M^T
        let mm: Vec<Mat> = gm.iter().map(|gm| m.t().mul(gm)).collect(); // M^T G_k M
        for (a, ka) in hk.iter().enumerate() {
            o2.add(|| key(&ka.to_string(), &[]), w * q(1, 2) * g[a].tr(&v));
            for p in &part { o4.add(|| key(&ka.to_string(), &[p.0]), w * q(1, 2) * g[a].tr(&p.3)); }
            for (l, (kl, _)) in mk.iter().enumerate() { let s = format!("{ka}{kl}"); o2.add(|| key(&s, &[]), -(w * q(1, 2) * (0..10).map(|i| gs[a][l].at(i, i)).fold(Fp::O, |s, x| s + x)));
                for p in &part { o4.add(|| key(&s, &[p.0]), -(w * gm[a].tr_in(&p.2, &full, &mk[l].1))); }
                for (r, kr) in hk.iter().enumerate() { o4.add(|| key(&format!("{s}{kr}"), &[]), w * q(1, 2) * gs[a][l].tr(&gv[r])); for (u, (ku, _)) in mk.iter().enumerate() { o4.add(|| key(&format!("{s}{kr}{ku}"), &[]), -(w * q(1, 4) * gs[a][l].tr(&gs[r][u]))); } }
                for (kr, rr) in &mk { for p in &part { o4.add(|| key(&format!("{s}{kr}"), &[p.0]), w * q(1, 2) * mm[a].tr_in(&p.1, rr, &mk[l].1)); } } } // trace of D_r M^T G M D_l x
            for (r, kr) in hk.iter().enumerate() { o4.add(|| key(&format!("{ka}{kr}"), &[]), -(w * q(1, 4) * gv[a].tr(&gv[r]))); } }
        for (kl, rl) in &mk { for (i, p) in part.iter().enumerate() { o2.add(|| key(&kl.to_string(), &[p.0]), w * q(1, 2) * rl.clone().map(|i| p.1.at(i, i)).fold(Fp::O, |s, x| s + x));
            for (kr, rr) in &mk { for (j, p2) in part[..=i].iter().enumerate() { o4.add(|| key(&format!("{kl}{kr}"), &[p.0, p2.0]), -(w * q(1, if i == j { 4 } else { 2 }) * p.1.tr_in(&p2.1, rr, rl))); } } } } } // couplings (i, j) and (j, i) give the same
    (o2.out(), o4.out())
}
/// Weyl loop: added term X_mn to delta_mn in psi-bar gamma_m d_n psi gives -(1/2) tr_4 ln = -ln (q + X q)^2 per Weyl; orders X and X^2.
fn weyl(bg: &Back, sym: &[M4], mode: Mode, dirs: &[([Fp; 4], Fp)]) -> (Out, Out) {
    let e = bg.lag(sym, mode, usize::MAX, usize::MAX).e; let (mut o2, mut o4) = (Sum::default(), Sum::default());
    for (d, w) in dirs { (o2.n, o4.n) = (0, 0); let v: Vec<[Fp; 4]> = (1..5).map(|k| std::array::from_fn(|m| (0..4).fold(Fp::O, |s, n| s + e[k][m][n].0[0] * d[n]))).collect(); let dot = |a: &[Fp; 4], b: &[Fp; 4]| (0..4).fold(Fp::O, |s, m| s + a[m] * b[m]);
        for (a, u) in FER.iter().zip(&v) { let x = dot(d, u); o2.add(|| key("f", &[a]), -(*w * (x + x))); for (b, y) in FER.iter().zip(&v) { let z = dot(d, y); o4.add(|| key("ff", &[a, b]), -(*w * (dot(u, y) - (x * z + x * z)))); } } }
    (o2.out(), o4.out())
}

type G = [[Fp; 4]; 4];
fn gm(a: &G, b: &G) -> G { let mut c = G::default(); for i in 0..4 { for k in 0..4 { if a[i][k] != Fp::O { for j in 0..4 { c[i][j] += a[i][k] * b[k][j]; } } } } c }
fn gadd(a: &G, b: &G) -> G { std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j])) }
fn gby(a: &G, c: Fp) -> G { a.map(|r| r.map(|x| x * c)) }
/// Dirac matrices, {g_m, g_n} = 2 delta_mn.
fn gammas() -> [G; 4] { let i = Fp::root(4); let (o, l) = (Fp::O, Fp::I); let s = [[[o, l], [l, o]], [[o, -i], [i, o]], [[l, o], [o, -l]]]; std::array::from_fn(|k| std::array::from_fn(|a| std::array::from_fn(|b| { let (x, y, p, q) = (a / 2, b / 2, a % 2, b % 2); if x == y { o } else if k == 3 { if p == q { l } else { o } } else if x == 0 { -i * s[k][p][q] } else { i * s[k][p][q] } }))) }
/// Matrix and its derivatives in the external momentum p_n at p = 0.
#[derive(Clone)]
struct Lin { v: G, d: [G; 4] }
impl Lin { fn mul(&self, o: &Lin) -> Lin { Lin { v: gm(&self.v, &o.v), d: std::array::from_fn(|n| gadd(&gm(&self.v, &o.d[n]), &gm(&self.d[n], &o.v))) } } fn neg(&self) -> Lin { Lin { v: gby(&self.v, -Fp::I), d: std::array::from_fn(|n| gby(&self.d[n], -Fp::I)) } } }
/// gamma_m a_mn k_n with factor c; k = share q + p.
fn slash(g: &[G; 4], a: &dyn Fn(usize, usize) -> Fp, q: &[Fp; 4], share: Fp, c: Fp) -> Lin { let d: [G; 4] = std::array::from_fn(|n| { let mut s = G::default(); for m in 0..4 { let x = a(m, n); if x != Fp::O { s = gadd(&s, &gby(&g[m], x * c)); } } s }); let mut v = G::default(); for n in 0..4 { v = gadd(&v, &gby(&d[n], share * q[n])); } Lin { v, d } }

/// Diagonal S_aa of the added term to psi-bar i gamma_a S_am p_m psi of order order in the background: {(species, couplings): S_aa}. Fermion species: f - G_psi, d - z dG_psi/dz.
fn fermion(bg: &Back, sym: &[M4], mode: Mode, dirs: &[([Fp; 4], Fp)], order: usize) -> BTreeMap<Key, [Fp; 4]> {
    let (nf, ns) = (bg.n(), bg.x.len()); let n = 10 + ns + 4 * bg.f.len(); let hs = hessians(bg, sym, mode); let gam = gammas(); let i1 = Fp::root(4); let half = Fp::frac(1, 2); let id = |a: usize, b: usize| if a == b { Fp::I } else { Fp::O };
    // E: values, first and second derivatives [free, s1, s2, t1, t2][a][m]
    let mut ev = vec![M4::default(); 5]; let mut e1 = vec![vec![Fp::O; nf]; 80]; let mut e2 = vec![Mat::new(nf, nf); 80];
    for i in 0..nf { for j in 0..=i { let l = bg.lag(sym, mode, i, j).e; for k in 0..5 { for a in 0..4 { for m in 0..4 { let x = l[k][a][m].0; let r = 16 * k + 4 * a + m; ev[k][a][m] = x[0]; e1[r][i] = x[1]; e2[r].set(i, j, x[3]); e2[r].set(j, i, x[3]); } } } } }
    let name = |k: usize| if k == 0 { vec![] } else { vec![FER[k - 1]] }; let is_h = |c: char| "TSR".contains(c); let sc = scalar_kind(mode); let mut o: BTreeMap<Key, [Fp; 4]> = BTreeMap::new(); let mut put = |k: Key, x: [Fp; 4]| { let e = o.entry(k).or_default(); for a in 0..4 { e[a] += x[a]; } };
    for (q, w) in dirs { let w = *w; let b: Vec<_> = (0..nf).map(|k| embed(q, ns, k)).collect(); let g = grav(q, sym, mode);
        let l: Vec<Mat> = hs.iter().map(|h| low(h, &b, n)).collect(); let cut = |m: &Mat, a: bool, b: bool| { let mut r = m.clone(); for i in 0..n { for j in 0..n { if !((i < 10) == a && (j < 10) == b || (i < 10) == b && (j < 10) == a) { r.set(i, j, Fp::O); } } } r }; let (v1, v2) = (cut(&l[0], true, false), cut(&l[0], true, true));
        let wide = |g: &Mat| { let mut m = Mat::new(n, n); for i in 0..10 { for j in 0..10 { m.set(i, j, g.at(i, j)); } } m }; let diag = |r: std::ops::Range<usize>| { let mut m = Mat::new(n, n); for i in r { m.set(i, i, Fp::I); } m }; let d = [('T', wide(&g[0])), (sc, wide(&g[1])), ('P', diag(10..10 + ns)), ('A', diag(10 + ns..n))];
        // boson propagator in the background of orders 0, 1, 2
        type Prop = Vec<(String, Vec<&'static str>, Mat)>; let mut bs: [Prop; 3] = [d.iter().map(|(k, m)| (k.to_string(), vec![], m.clone())).collect(), vec![], vec![]]; let minus = |mut m: Mat| { m.v.iter_mut().for_each(|x| *x = -*x); m };
        if order == 2 { for (k, dk) in &d { for (l2, dl) in &d { if is_h(*k) != is_h(*l2) { bs[1].push((format!("{k}{l2}"), vec![], minus(dk.mul(&v1).mul(dl)))); continue; }
            if is_h(*k) { bs[2].push((format!("{k}{l2}"), vec![], minus(dk.mul(&v2).mul(dl)))); } else { for (c, h) in POT.iter().zip(&l[1..]) { bs[2].push((format!("{k}{l2}"), vec![c], minus(dk.mul(&cut(h, false, false)).mul(dl)))); } }
            for (r, dr) in &d { if is_h(*r) != is_h(*k) { bs[2].push((format!("{k}{r}{l2}"), vec![], dk.mul(&v1).mul(dr).mul(&v1).mul(dl))); } } } } }
        // psi-bar psi vertex with two bosons: background order 0 - hh from E0 and fields-fields from couplings, 1 - h-fields, 2 - hh from couplings
        let ed: Vec<Mat> = (0..80).map(|r| if r % 16 % 5 == 0 { low(&e2[r], &b, n) } else { Mat::new(0, 0) }).collect();
        for k in 0..5 { let sets: Vec<(usize, bool, bool)> = if k == 0 { vec![(0, true, true)] } else { vec![(0, false, false), (1, true, false), (2, true, true)] };
            for (ow, a1, b1) in sets { if ow > order { continue; } let m: Vec<Mat> = (0..4).map(|a| cut(&ed[16 * k + 5 * a], a1, b1)).collect(); for (kn, c, p) in &bs[order - ow] { put(key(kn, &[c.clone(), name(k)].concat()), std::array::from_fn(|a| w * half * m[a].tr(p))); } } }
        // exchange: -(i gamma_a kb_m E'_am,i) S (i gamma_b kb_n E'_bn,j) D_ij, kb = p + q/2
        let grad = |k: usize, h: bool| -> Vec<Lin> { let mut u = vec![M4::default(); n]; for a in 0..4 { for m in 0..4 { for (f, l) in b.iter().enumerate() { if (f < 10) == h { for &(i, c) in l { u[i][a][m] += e1[16 * k + 4 * a + m][f] * c; } } } } } u.iter().map(|u| slash(&gam, &|a, m| u[a][m], q, half, i1)).collect() };
        let us: [Vec<(Vec<&str>, Vec<Lin>)>; 3] = [vec![(vec![], grad(0, true))], if order > 0 { (1..5).map(|k| (name(k), grad(k, false))).collect() } else { vec![] }, if order > 0 { (1..5).map(|k| (name(k), grad(k, true))).collect() } else { vec![] }];
        let s = |k: char| { let f = slash(&gam, &id, q, Fp::I, -i1); if k == 'f' { f } else { Lin { v: G::default(), d: std::array::from_fn(|n| gby(&f.v, q[n] + q[n])) } } }; // S = -i (q + p)-slash G((q + p)^2)
        let mut sf: [Vec<(String, Vec<&str>, Lin)>; 3] = [vec![("f".into(), vec![], s('f')), ("d".into(), vec![], s('d'))], vec![], vec![]]; if order == 2 { for k in 1..5 { let dk = slash(&gam, &|a, m| ev[k][a][m], q, Fp::I, i1); for (a, c) in [('f', 'f'), ('f', 'd'), ('d', 'f')] { sf[2].push((format!("{a}{c}"), name(k), s(a).mul(&dk).mul(&s(c)).neg())); } } }
        let c4 = -(Fp::int(4) * i1).inv();
        for (i, j, l2) in (0..27).map(|x| (x / 9, x / 3 % 3, x % 3)) { if i + j + l2 > order { continue; } let m = order - i - j - l2; if bs[m].is_empty() { continue; }
            for (c1, u) in &us[i] { for (k2, c2, s) in &sf[j] { for (c3, v) in &us[l2] {
                // t[a][i, j] = tr gamma_a (V_i S V_j) of order p_a
                let mut t: Vec<Mat> = vec![Mat::new(n, n); 4]; let live = |u: &[Lin]| -> Vec<usize> { (0..n).filter(|i| u[*i].v != G::default() || u[*i].d != [G::default(); 4]).collect() }; let (iu, iv) = (live(u), live(v)); let us: Vec<Lin> = iu.iter().map(|i| u[*i].mul(s)).collect(); let tr = |a: &G, b: &G| { let mut s = Fp::O; for i in 0..4 { for j in 0..4 { s += a[i][j] * b[j][i]; } } s };
                for a in 0..4 { let l: Vec<(G, G)> = us.iter().map(|x| (gm(&gam[a], &x.v), gm(&gam[a], &x.d[a]))).collect(); for (x, l) in iu.iter().zip(&l) { for y in &iv { let v = &v[*y]; t[a].set(*x, *y, tr(&l.0, &v.d[a]) + tr(&l.1, &v.v)); } } }
                for (k4, cc, p) in &bs[m] { let pt = p.t(); put(key(&format!("{k2}{k4}"), &[c1.clone(), c2.clone(), c3.clone(), cc.clone()].concat()), std::array::from_fn(|a| w * c4 * t[a].tr(&pt))); } } } } }
    }
    o
}

/// Integer random backgrounds; nonzero ones - the first two fields of each species, so that the invariants are independent.
fn random(seed: &mut u64, ns: usize, nv: usize) -> Back { let mut r = || { *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); Fp::int(((*seed >> 33) % 7) as i64 - 3) }; let mut x = vec![[Fp::O; 4]; ns]; let mut f = vec![M4::default(); nv]; for x in x.iter_mut().take(2) { *x = std::array::from_fn(|_| r()); } for f in f.iter_mut().take(2) { for (m, n) in PAIR { let v = r(); f[m][n] = v; f[n][m] = -v; } } Back { x, f } }
fn line(o: &mut Vec<String>, name: &str, k: &Key, c: [Fp; 4]) { if c.iter().any(|x| *x != Fp::O) { let g: Vec<String> = k.1.chars().map(|c| c.to_string()).collect(); o.push(format!("{name} {} {} {}", k.0, if g.is_empty() { "1".into() } else { g.join("*") }, c.map(show).join(" "))); } }
/// Number = c + ds ns + dv nv from the values at (n0, n0), (n0 + 1, n0), (n0, n0 + 1).
fn split(v: [Fp; 3], n0: i64) -> [Fp; 4] { let (s, t) = (v[1] - v[0], v[2] - v[0]); [v[0] - Fp::int(n0) * (s + t), s, t, Fp::O] }
/// All rows of the table: output, species, couplings on the right, coefficients (constant, at N_s, N_v, N_w). seed changes the backgrounds and nodes - the answer must not change; th - threads.
pub fn derive(mode: Mode, seed: u64, th: usize) -> Vec<String> {
    let sym = sym(); let dirs = sphere(2 + seed as i64); let mut s = seed + 1; let mut out = vec![];
    // potential: eight backgrounds for eight invariants and a ninth - a check that there are no other structures
    let bgs: Vec<[Back; 3]> = (0..9).map(|_| { let s0 = s; let mut m = || [(2, 2), (3, 2), (2, 3)].map(|(a, b)| { s = s0; random(&mut s, a, b) }); let r = m(); s = s.wrapping_mul(31).wrapping_add(7); r }).collect();
    type Run = ([(Out, Out); 3], (Out, Out)); let run = |b: &[Back; 3]| -> Run { (std::array::from_fn(|i| potential(&b[i], &sym, mode, &dirs)), weyl(&b[0], &sym, mode, &dirs)) };
    let mut runs: Vec<(usize, Run)> = std::thread::scope(|sc| { let h: Vec<_> = (0..th).map(|t| { let (bgs, run) = (&bgs, &run); sc.spawn(move || (0..9).skip(t).step_by(th).map(|i| (i, run(&bgs[i]))).collect::<Vec<_>>()) }).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() }); runs.sort_by_key(|x| x.0);
    let inv: Vec<[H; 9]> = bgs.iter().map(|b| b[0].lag(&sym, mode, usize::MAX, usize::MAX).l).collect(); let parts: Vec<[Fp; 2]> = bgs.iter().map(|b| [Back { x: b[0].x.clone(), f: vec![] }, Back { x: vec![], f: b[0].f.clone() }].map(|b| b.lag(&sym, mode, usize::MAX, usize::MAX).l[0].0[0])).collect();
    for four in [true, false] {
        let names: Vec<&str> = if four { POT.to_vec() } else { vec!["Zphi", "ZA"] }; let n = names.len(); let rows: Vec<Vec<Fp>> = (0..9).map(|i| if four { (1..9).map(|k| inv[i][k].0[0]).collect() } else { parts[i].to_vec() }).collect();
        let pick = |i: usize, c: usize| -> &Out { let r = &runs[i].1; let p = if c < 3 { &r.0[c] } else { &r.1 }; if four { &p.1 } else { &p.0 } }; let fit = |k: &Key, c: usize| -> Vec<Fp> { let v: Vec<Fp> = (0..9).map(|i| pick(i, c).get(k).copied().unwrap_or_default()).collect(); let x: Vec<Fp> = solve(rows[..n].to_vec(), v[..n].iter().map(|x| vec![*x]).collect()).iter().map(|x| x[0]).collect(); for (r, v) in rows.iter().zip(&v) { assert_eq!(r.iter().zip(&x).fold(Fp::O, |s, (a, b)| s + *a * *b), *v, "extra structure {k:?}"); } x };
        for k in pick(0, 0).keys() { let v = [0, 1, 2].map(|c| fit(k, c)); for (i, nm) in names.iter().enumerate() { line(&mut out, nm, k, split([v[0][i], v[1][i], v[2][i]], 2)); } }
        for k in pick(0, 3).keys() { for (nm, x) in names.iter().zip(fit(k, 3)) { line(&mut out, nm, k, [Fp::O, Fp::O, Fp::O, x]); } }
    }
    // fermion: background v = e1 (SO(3) remains) or F = e12 + 2 e34 (SO(2) x SO(2)); the average over the diagonal blocks is invariant, so one angle is enough
    let from = 2 + seed as i64; let z = Fp::O; let da: Vec<_> = nodes(10, from, |k| (1..=k).fold(Fp::I, |s, j| s * Fp::frac(2 * j - 1, 2 * j + 2))).into_iter().map(|(c, s, w)| ([c, s, z, z], w)).collect(); let db: Vec<_> = nodes(10, from, |k| Fp::frac(1, k + 1)).into_iter().map(|(c, s, w)| ([c, z, s, z], w)).collect();
    let e = |x: i64| Fp::int(x); let mut fx = M4::default(); for (m, n, v) in [(0, 1, 1), (2, 3, 2)] { fx[m][n] = e(v); fx[n][m] = e(-v); }
    for (names, dirs, vec, mat, cut) in [(["s1", "s2"], &da, [[e(1), e(1)], [z, e(1)]], false, 1), (["t1", "t2"], &db, [[e(1), e(10)], [e(4), e(10)]], true, 2)] {
        let bg = |ns: usize, nv: usize, on: bool, fx: M4| { let mut b = Back { x: vec![[z; 4]; ns], f: vec![M4::default(); nv] }; if on { if mat { b.f[0] = fx; } else { b.x[0][0] = Fp::I; } } b }; let size = [(1, 1), (2, 1), (1, 2)];
        let r = size.map(|(a, b)| fermion(&bg(a, b, true, fx), &sym, mode, dirs, 2)); let mean = |x: &[Fp]| x.iter().fold(z, |s, x| s + *x) * Fp::int(x.len() as i64).inv();
        let more = if mat { let mut f = fx; f[2][3] = e(3); f[3][2] = e(-3); Some(fermion(&bg(1, 1, true, f), &sym, mode, dirs, 2)) } else { None }; // second background e12 + 3 e34: there must be no third structure, F F~; for scalars there are only two
        for k in r[0].keys() { let v: Vec<Vec<Vec<Fp>>> = r.iter().map(|r| { let d = r[k]; solve(vec.iter().map(|x| x.to_vec()).collect(), vec![vec![mean(&d[..cut])], vec![mean(&d[cut..])]]) }).collect(); if let Some(m) = &more { let (d, x) = (m[k], &v[0]); assert_eq!([mean(&d[..2]), mean(&d[2..])], [x[0][0] + e(20) * x[1][0], e(9) * x[0][0] + e(20) * x[1][0]], "extra structure {k:?}"); } for (i, nm) in names.iter().enumerate() { line(&mut out, nm, k, split([v[0][i][0], v[1][i][0], v[2][i][0]], 1)); } }
        if !mat { let r = size.map(|(a, b)| fermion(&bg(a, b, false, fx), &sym, mode, dirs, 0)); for k in r[0].keys() { line(&mut out, "Zpsi", k, split([0, 1, 2].map(|i| mean(&r[i][k])), 1)); } }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Field: subtraction through zero, inverse, roots of unity, restoring a fraction.
    #[test]
    fn field() {
        let m = Fp(P - 1); assert_eq!(m * m, Fp::I); assert_eq!(m + Fp::I, Fp::O); assert_eq!(Fp::O - Fp::I, m); let mut s = 1u64;
        for _ in 0..2000 { s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); let (a, b) = (Fp(s % P), Fp((s >> 3) % P)); let big = |a: u64, b: u64| ((a as u128 * b as u128) % P as u128) as u64; assert_eq!((a * b).0, big(a.0, b.0)); assert_eq!((a + b).0, ((a.0 as u128 + b.0 as u128) % P as u128) as u64); assert_eq!(a - b + b, a); assert_eq!(a * a.inv(), Fp::I); }
        let i = Fp::root(4); assert_eq!(i * i, m); let z = Fp::root(51); assert!(z.pow(51) == Fp::I && z.pow(17) != Fp::I && z.pow(3) != Fp::I); for (n, d) in [(-179, 144), (1, 1), (0, 1), (15, 2048), (-3, 7)] { assert_eq!(Fp::frac(n, d).rat(), (n, d)); }
        for a in sym() { for b in sym() { let s = (0..16).fold(Fp::O, |s, k| s + a[k / 4][k % 4] * b[k / 4][k % 4]); assert_eq!(s, if a == b { Fp::I } else { Fp::O }); } }
    }
    /// Averages over S^3: <q^(2a) ..> = prod (2a_i - 1)!! / (4 6 8 ..) for all monomials of degree up to 12; odd ones - zero; one angle - the same numbers for q_1.
    #[test]
    fn averages() {
        let dirs = sphere(3); let ff = |n: i64| (1..=n).fold(Fp::I, |s, j| s * Fp::int(2 * j - 1)); for (q, _) in &dirs { assert_eq!(q.iter().fold(Fp::O, |s, x| s + *x * *x), Fp::I); }
        for a in 0..=12u64 { for b in 0..=12 - a { for c in 0..=12 - a - b { for d in 0..=12 - a - b - c { let n = a + b + c + d; if n % 2 == 1 { continue; } let v = dirs.iter().fold(Fp::O, |s, (q, w)| s + *w * q[0].pow(a) * q[1].pow(b) * q[2].pow(c) * q[3].pow(d));
            let want = if [a, b, c, d].iter().any(|x| x % 2 == 1) { Fp::O } else { [a, b, c, d].iter().fold(Fp::I, |s, x| s * ff((*x / 2) as i64)) * (0..n as i64 / 2).fold(Fp::I, |s, j| s * Fp::int(4 + 2 * j)).inv() }; assert_eq!(v, want, "{a} {b} {c} {d}"); } } } }
        for (c, s, _) in nodes(10, 2, |k| Fp::frac(1, k + 1)) { assert_eq!(c * c + s * s, Fp::I); }
    }
    /// Dirac algebra and projectors: spin 2 is transverse, traceless, D^2 = D, trace 5; the scalar mode at tr h = 0 is a projector with trace 1, orthogonal to the first.
    #[test]
    fn projectors() {
        let g = gammas(); for a in 0..4 { for b in 0..4 { let s = gadd(&gm(&g[a], &g[b]), &gm(&g[b], &g[a])); for i in 0..4 { for j in 0..4 { assert_eq!(s[i][j], if a == b && i == j { Fp::int(2) } else { Fp::O }); } } } }
        let b = sym(); let q = sphere(2)[7].0; let [t, s] = grav(&q, &b, Mode::Our); let tr = |m: &Mat| (0..10).fold(Fp::O, |s, i| s + m.at(i, i)); assert!(t.mul(&t).v == t.v && s.mul(&s).v == s.v && t.mul(&s).v.iter().all(|x| *x == Fp::O)); assert_eq!((tr(&t), tr(&s)), (Fp::int(5), Fp::I));
        for i in 0..10 { for n in 0..4 { let x = (0..10).fold(Fp::O, |s, j| s + t.at(i, j) * (0..4).fold(Fp::O, |s, m| s + b[j][m][n] * q[m])); assert_eq!(x, Fp::O); } }
    }
    fn table(m: Mode, seed: u64, want: &str) { assert_eq!(derive(m, seed, 1).join("\n"), want.trim().replace('\r', "")); }
    /// The data/*.txt tables are derived again with other random backgrounds and nodes.
    #[test]
    fn our() { table(Mode::Our, 3, include_str!("../data/our.txt")); }
    #[test]
    fn lin() { table(Mode::Lin, 2, include_str!("../data/lin.txt")); }
    #[test]
    fn lin1() { table(Mode::Lin1, 4, include_str!("../data/lin1.txt")); }
}
