//! Graviton loops in S_C and S_D by closed formulas together with the derivatives with respect to the couplings and the responses to their rates (gauge tr h = 0).
//! The integrand at a point depends on the couplings only through w, m and the numbers "key x track": the tracks are C, D, rho_T, rho_S, Y_T, Y_S, the keys are values and divided differences at momenta 0, p, q, q +- p (alg::K2).
//! All six functions are given by Taylor series on a common grid in z, so the reverse pass accumulates derivatives with respect to the series coefficients, and the set of functions is multiplied by them once per momentum: the cost of the Jacobian hardly depends on the number of functions.
use crate::{alg::K2, four::F4, func::*, sum::*, tt::*};
use std::sync::atomic::{AtomicUsize, Ordering};
pub(crate) const J: usize = 14;                                             // series terms: more than in func, for the sake of double differences
pub(crate) const LN: usize = 8;                                             // tracks: C, D, rho_T, rho_S, Y_T, Y_S and two empty ones
pub(crate) const NK: usize = K2.len();
pub(crate) const N1: usize = 14;                                            // first-order places: w, C and D in K1, rho[q, q'] at -nabla^2
pub(crate) type V8 = [f64; LN];
/// a b + c in one instruction, if the processor has it.
#[inline(always)]
fn fma(a: f64, b: f64, c: f64) -> f64 { if cfg!(target_feature = "fma") { a.mul_add(b, c) } else { a * b + c } }
#[inline(always)]
fn axpy(k: f64, x: &V8, o: &mut V8) { for i in 0..LN { o[i] = fma(k, x[i], o[i]); } }
// Key numbers of K2; direction o = 0 (neighbour q - p) and 1 (q + p) have their own.
pub(crate) const KP: usize = 0; pub(crate) const K0: usize = 11; pub(crate) const KQ: usize = 13; pub(crate) const KQQ: usize = 18; pub(crate) const KPQ: usize = 6;
pub(crate) const NB: [usize; 2] = [20, 19]; pub(crate) const NP: [usize; 2] = [7, 3]; pub(crate) const NQ: [usize; 2] = [16, 14]; pub(crate) const NQQ: [usize; 2] = [17, 15];
/// (key, point, point); points: 0 - zero, 1 - p, 2 - q, 3 - q - p, 4 - q + p.
const PAIR: [(usize, usize, usize); 9] = [(1, 0, 1), (10, 1, 1), (3, 4, 1), (6, 1, 2), (7, 3, 1), (12, 0, 2), (14, 4, 2), (16, 3, 2), (18, 2, 2)];
/// (key, points a, b, c, keys of the pairs bc, ac, ab).
const TRIO: [(usize, [usize; 3], [usize; 3]); 7] = [(2, [0, 1, 2], [6, 12, 1]), (4, [4, 1, 1], [10, 3, 3]), (5, [4, 1, 2], [6, 14, 3]), (8, [3, 1, 2], [6, 16, 7]), (9, [3, 1, 1], [10, 7, 7]), (15, [4, 2, 2], [18, 14, 14]), (17, [3, 2, 2], [18, 16, 16])];
const SPOT: [usize; 5] = [K0, KP, KQ, 20, 19];                   // key of the value at a point

/// A double precision number with a remainder (32 digits).
#[derive(Clone, Copy)]
struct Dd(f64, f64);
impl Dd {
    fn add(self, o: Dd) -> Dd { let s = self.0 + o.0; let b = s - self.0; let e = (self.0 - (s - b)) + (o.0 - b) + self.1 + o.1; let t = s + e; Dd(t, e - (t - s)) }
    fn mul(self, o: Dd) -> Dd { let p = self.0 * o.0; let e = self.0.mul_add(o.0, -p) + self.0 * o.1 + self.1 * o.0; let t = p + e; Dd(t, e - (t - p)) }
    fn k(self, k: f64) -> Dd { self.mul(Dd(k, 0.)) }
    fn neg(self) -> Dd { Dd(-self.0, -self.1) }
    fn inv(self) -> Dd { let x = 1. / self.0; let e = self.k(x).neg().add(Dd(1., 0.)); Dd(x, 0.).add(e.k(x)) }
    fn sqrt(self) -> Dd { let x = self.0.sqrt(); let e = Dd(x, 0.).k(x).neg().add(self); Dd(x, 0.).add(e.k(0.5 / x)) }
}
/// Series with such numbers: the operations are the same as for func::Jet.
type Dj = [Dd; J];
const NIL: Dj = [Dd(0., 0.); J];
fn dadd(a: &Dj, b: &Dj, k: f64) -> Dj { std::array::from_fn(|i| a[i].add(b[i].k(k))) }
fn dshift(a: &Dj, x: f64) -> Dj { let mut o = *a; o[0] = o[0].add(Dd(x, 0.)); o }
fn dmul(a: &Dj, b: &Dj) -> Dj { let mut o = NIL; for i in 0..J { for j in 0..J - i { o[i + j] = o[i + j].add(a[i].mul(b[j])); } } o }
fn drec(b: &Dj) -> Dj { let q = b[0].inv(); let mut o = NIL; o[0] = q; for i in 1..J { let mut s = Dd(0., 0.); for j in 0..i { s = s.add(o[j].mul(b[i - j])); } o[i] = s.mul(q).neg(); } o }
fn dsqrt(a: &Dj) -> Dj { let mut o = NIL; o[0] = a[0].sqrt(); let q = o[0].k(2.).inv(); for i in 1..J { let mut s = a[i]; for j in 1..i { s = s.add(o[j].mul(o[i - j]).neg()); } o[i] = s.mul(q); } o }
/// Terms of the functions of the set around z in order: 1, x, poles, roots in x, v, roots in v. The value of ln itself is taken as ordinary: its error is common to all terms and is not amplified.
fn terms(f: &Fun, z: &Dj) -> Vec<Dj> {
    let mut one = NIL; one[0] = Dd(1., 0.); let x = dmul(z, &drec(&dshift(z, f.l))); let mut o = vec![one, x]; let root = |y: &Dj| dsqrt(&dshift(&dmul(y, y), 1.)); for (a, _) in &f.pole { let mut y = z.map(|v| v.k(1. / a)); y[0] = y[0].add(Dd(1., 0.)); o.push(drec(&y)); } for (t, _) in &f.knot { o.push(root(&dshift(&x, -t).map(|v| v.k(1. / f.h)))); }
    if !f.log.is_empty() { let ln = |l: f64| -> Dj { let b = drec(&dshift(z, l)); let mut o = NIL; o[0] = Dd((z[0].0 / l).ln_1p(), 0.); for i in 1..J { let mut s = Dd(0., 0.); for j in 1..=i { s = s.add(z[j].mul(b[i - j]).k(j as f64)); } o[i] = s.k(1. / i as f64); } o }; let mut v = ln(Z0); if f.far > 0. { v = dadd(&v, &ln(f.far), -1.); } o.push(v); for (t, h, _) in &f.log { o.push(root(&dshift(&v, -t).map(|v| v.k(1. / h)))); } } o
}
/// Factors for terms.
fn coefs(f: &Fun) -> Vec<f64> { let mut o = vec![f.c, f.b]; o.extend(f.pole.iter().chain(&f.knot).map(|p| p.1)); if !f.log.is_empty() { o.push(f.slope); o.extend(f.log.iter().map(|l| l.2)); } o }
fn blend(c: &[f64], t: &[Dj]) -> Dj { let mut o = NIL; for (c, t) in c.iter().zip(t) { if *c != 0. { o = dadd(&o, t, *c); } } o }
/// Segment width and closeness threshold of points as fractions of the distance to the singularity. A triple difference from a series loses (NEAR + WIDTH / 2)^(J - 2), from values 1e-16 / NEAR^2, and at p = 0.02 the sums are multiplied by 240 / p^4 = 1.5e9: with ten terms, as in func, S_D there jumped by 100.
const WIDTH: f64 = 0.05;
const NEAR: f64 = 0.08;
/// Common grid of series: starts of the segments, (middle, distance to the singularity).
pub(crate) struct Cells { edge: Vec<f64>, pub(crate) mid: Vec<(f64, f64)>, /** distance not greater than z + gap */ gap: f64, /** from which segment to start the search: by the high bits of z, starting from cell low */ hint: Vec<u32>, low: usize }
/// Cell hint: order of z and five bits of the mantissa.
#[inline(always)]
fn cell_of(z: f64) -> usize { (z.to_bits() >> 47) as usize }
impl Cells {
    fn new(f: &Fun, top: f64) -> Cells { Cells::least(&[f], top) }
    /// Common grid of several functions: the distance is the smallest.
    fn least(f: &[&Fun], top: f64) -> Cells { let mut spots: Vec<(f64, f64)> = f.iter().flat_map(|f| f.spots()).map(|(u, v)| (u, v * v)).collect(); spots.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1))); spots.dedup(); /* C and D of one state have common singular points */ let far = |z: f64| spots.iter().map(|(u, v)| (z - u) * (z - u) + v).fold(f.iter().map(|f| f.open(z)).fold(f64::INFINITY, f64::min).powi(2), f64::min).sqrt(); let cap = |z: f64| if z < TOP + 1. { 1. } else { f64::INFINITY }; let (mut edge, mut mid, mut z) = (vec![], vec![], 0.); while z <= top { let mut w = WIDTH * far(z).min(cap(z)); if z < TOP + 1. { w = w.min(TOP + 1. - z).max(1e-9); } edge.push(z); let m = z + 0.5 * w; mid.push((m, far(m).min(cap(m)))); z += w; } edge.push(z); let gap = mid.iter().map(|(m, n)| n - m).fold(0., f64::max); let low = cell_of(1e-7); let hint = (low..=cell_of(z)).map(|i| if i == low { 0 } else { edge.partition_point(|e| *e <= f64::from_bits((i as u64) << 47)) as u32 - 1 }).collect(); Cells { edge, mid, gap, hint, low } }
    #[inline(always)]
    fn find(&self, z: f64) -> usize { assert!(z < self.edge[self.mid.len()], "series built up to {}, needed at {z}", self.edge[self.mid.len()]); let mut c = self.hint[cell_of(z.max(0.)).saturating_sub(self.low)] as usize; while self.edge[c + 1] <= z { c += 1; } c }
}
/// Polynomials homogeneous in K = q^2, X = q p and P = p^2: computed from K / P and X / P and multiplied by P^deg, so the numbers do not depend on p. Outputs for all terms at once; numbers by monomials in a row.
/// Outputs per block: eight accumulator registers.
const BLOCK: usize = 32;
/// o = sum c m over rows m of W numbers. Direct instructions: otherwise the accumulators do not stay in registers, and this is 3-4 times slower.
#[cfg(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma"))]
#[inline(always)]
fn block<const W: usize>(c: &[f64], m: &[f64], o: &mut [f64]) { use std::arch::x86_64::*; assert!(W % 4 == 0 && W <= BLOCK && m.len() == W * c.len() && o.len() == W); /* bounds checked by the line above */ unsafe { let mut a = [_mm256_setzero_pd(); BLOCK / 4]; let mut r = m.as_ptr(); for c in c { let k = _mm256_set1_pd(*c); for (j, a) in a[..W / 4].iter_mut().enumerate() { *a = _mm256_fmadd_pd(k, _mm256_loadu_pd(r.add(4 * j)), *a); } r = r.add(W); } for (j, a) in a[..W / 4].iter().enumerate() { _mm256_storeu_pd(o.as_mut_ptr().add(4 * j), *a); } } }
#[cfg(not(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma")))]
#[inline(always)]
fn block<const W: usize>(c: &[f64], m: &[f64], o: &mut [f64]) { o.fill(0.); for (c, m) in c.iter().zip(m.chunks_exact(W)) { for (o, m) in o.iter_mut().zip(m) { *o += c * m; } } }
pub(crate) struct Poly { /** first the ones even in X */ pub(crate) mono: Vec<(i32, i32)>, pub(crate) even: usize, n: usize, /** in blocks of BLOCK outputs, inside a block by monomials */ m: Vec<f64>, /** degree of P for each output */ pub(crate) deg: Vec<i32> }
pub(crate) const LOW: i32 = 4;                                              // lowest degree of K: -LOW
impl Poly {
    /// Terms (output, degree of K, X and P, factor).
    fn new(n: usize, t: &[(usize, i32, i32, i32, f64)]) -> Poly { let mut mono: Vec<(i32, i32)> = t.iter().map(|t| (t.1, t.2)).collect(); mono.sort_by_key(|m| (m.1 & 1, m.0, m.1)); mono.dedup(); let even = mono.iter().filter(|m| m.1 & 1 == 0).count(); assert!(mono.iter().all(|m| m.0 >= -LOW && m.0 + LOW < 16 && (0..16).contains(&m.1))); let row = n.div_ceil(LN) * LN; let mut m = vec![0.; row * mono.len()]; let place = |o: usize, i: usize| { let b = o / BLOCK; let w = BLOCK.min(row - b * BLOCK); b * BLOCK * mono.len() + i * w + o % BLOCK }; let mut deg = vec![i32::MIN; n]; for (o, k, x, p, c) in t { let d = k + x + p; assert!(deg[*o] == i32::MIN || deg[*o] == d, "terms of different dimension"); deg[*o] = d; m[place(*o, mono.iter().position(|m| *m == (*k, *x)).unwrap())] += c; } for d in &deg { assert!((0..12).contains(d), "degree of P: {d}"); } deg.resize(row, 0); Poly { mono, even, n: row, m, deg } }
    /// Coefficients of output o at all monomials.
    pub(crate) fn row(&self, o: usize) -> impl Iterator<Item = f64> + '_ { let (b, l) = (o / BLOCK, self.mono.len()); let w = BLOCK.min(self.n - b * BLOCK); (0..l).map(move |i| self.m[b * BLOCK * l + i * w + o % BLOCK]) }
    /// Numbers at the given p: the factor P^deg is included.
    fn at(&self, up: &[f64; 12]) -> Vec<f64> { let l = self.mono.len(); let mut v = self.m.clone(); for b in 0..self.n.div_ceil(BLOCK) { let w = BLOCK.min(self.n - b * BLOCK); for i in 0..l { for o in 0..w { v[b * BLOCK * l + i * w + o] *= up[self.deg[b * BLOCK + o] as usize]; } } } v }
    /// Values at -X and X (one pass: the parts even and odd in X); m is from at.
    #[inline(always)]
    fn both<const N: usize>(&self, m: &[f64], k: &[f64; 16], x: &[f64; 16], o: &mut [[f64; N]; 2]) { assert!(self.n <= N && N % LN == 0);
        let mut c = [0.; 80]; for (c, (a, b)) in c.iter_mut().zip(&self.mono) { *c = k[(a + LOW) as usize] * x[*b as usize]; } let c = &c[..self.mono.len()]; let mut m = m; let mut at = 0;
        while at < self.n { let w = BLOCK.min(self.n - at); let (h, t) = m.split_at(w * c.len()); m = t; let (e, d) = h.split_at(w * self.even); for (half, c, h) in [(0, &c[..self.even], e), (1, &c[self.even..], d)] { let o = &mut o[half][at..at + w]; match w { 32 => block::<32>(c, h, o), 24 => block::<24>(c, h, o), 16 => block::<16>(c, h, o), _ => block::<8>(c, h, o) } } at += w; }
        let (e, d) = o.split_at_mut(1); for (e, d) in e[0].iter_mut().zip(&mut d[0]) { (*e, *d) = (*e - *d, *e + *d); } }
}
fn powers(x: f64, low: i32) -> [f64; 16] { let mut o = [0.; 16]; o[0] = x.powi(-low); for i in 1..16 { o[i] = o[i - 1] * x; } if low > 0 { o[low as usize] = 1.; for i in low as usize + 1..16 { o[i] = o[i - 1] * x; } } o }
/// Forms of the tensor wave of one branch (tens.txt).
pub(crate) struct Tens { pub(crate) one: Poly, /** (place, place, degree (1 - s) / 2, degree of 1 / q'^2) */ pub(crate) oat: Vec<(usize, usize, usize, i32)>, pub(crate) side: Poly, /** (place of K2 for direction -, for +, degree of c, degree of 1 / q'^2) */ pub(crate) sat: Vec<([usize; 2], usize, i32)>, pub(crate) mid: Poly, pub(crate) mat: Vec<(usize, usize)> }
pub(crate) const BB: usize = 1 + 2 * NK;                                    // place of -nabla^2 in second order
pub(crate) const K1: [&str; 6] = ["p", "ip", "op", "i", "io", "o"];
/// Name from tens.txt: (place, degree of c, dimension).
fn slot(n: &str, keys: &[&str], b: usize) -> (usize, usize, i32) { let (n, c) = n.strip_suffix('*').map_or((n, 0), |n| (n, 1)); if n == "w" { return (0, c, 1); } if n == "b" { return (b, c, 1); } let k = &n[1..]; (1 + keys.iter().position(|x| *x == k).unwrap() + if &n[..1] == "D" { keys.len() } else { 0 }, c, 1 + k.len() as i32) }
fn frac(x: &str) -> f64 { x.split_once('/').map_or_else(|| x.parse().unwrap(), |(a, b)| a.parse::<f64>().unwrap() / b.parse::<f64>().unwrap()) }
impl Tens {
    fn new(name: &str) -> Tens {
        let (mut one, mut oat, mut side, mut sat, mut mid, mut mat) = (vec![], vec![], vec![], vec![], vec![], vec![]);
        for l in include_str!("tens.txt").lines() { let (h, r) = l.split_once('|').unwrap(); let h: Vec<&str> = h.split_whitespace().collect(); if h[1] != name { continue; } let r: Vec<&str> = r.split_whitespace().collect(); let int = |x: &str| x.parse::<i32>().unwrap();
            match h[0] {
                "1" => { let ((i, ci, di), (j, cj, dj)) = (slot(h[2], &K1, N1 - 1), slot(h[3], &K1, N1 - 1)); let (a, b) = (int(h[4]), int(h[5])); for t in r.chunks(3) { let (i, j) = (int(t[0]), int(t[1])); one.push((oat.len(), i - a, j, di + dj - i - j + a + b, frac(t[2]))); } oat.push((i, j, ci + cj, b)); }
                "2" => { let (s, c, d) = slot(h[2], &K2, BB); let (a, b) = (int(h[3]), int(h[4])); let plus = h[2].contains('+'); assert!(plus || b == 0); let n = if plus { sat.len() } else { mat.len() }; for t in r.chunks(3) { let (i, j) = (int(t[0]), int(t[1])); (if plus { &mut side } else { &mut mid }).push((n, i - a, j, d - i - j + a + b, frac(t[2]))); }
                    if plus { let m = slot(&h[2].replace('+', "-"), &K2, BB).0; sat.push(([m, s], c, b)); } else { mat.push((s, c)); } }
                "y" => { let (s, c, d) = slot(h[2], &K2, BB); let mut at = std::collections::BTreeMap::new(); let m = mat.len(); mat.push((s, c)); for t in r.chunks(4) { let (i, j, b) = (int(t[0]), int(t[1]), int(t[2])); if b < 0 { mid.push((m, i, j, d - i - j, frac(t[3]))); } else { let n = *at.entry(b).or_insert_with(|| { sat.push(([s, s], c, b)); sat.len() - 1 }); side.push((n, i, 0, d - i + b, frac(t[3]))); } } }
                _ => {} } }
        Tens { one: Poly::new(oat.len(), &one), oat, side: Poly::new(sat.len(), &side), sat, mid: Poly::new(mat.len(), &mid), mat }
    }
}
/// Terms c P^a K^b X^d from tt: the outputs are (place, structure, degree of c).
pub(crate) struct Scal { pub(crate) p: Poly, pub(crate) at: Vec<(usize, usize, usize)> }
impl Scal { fn new(t: &[&[Term]; 2]) -> Scal { let mut at = vec![]; let mut o = vec![]; for (c, t) in t.iter().enumerate() { for (i, s, e, k) in t.iter() { let n = at.iter().position(|x| *x == (*i, *s, c)).unwrap_or_else(|| { at.push((*i, *s, c)); at.len() - 1 }); o.push((n, e[1], e[2], e[0], *k)); } } Scal { p: Poly::new(at.len(), &o), at } } }
pub(crate) struct Forms { pub(crate) tens: [Tens; 2], pub(crate) raw: [Scal; 5] }
/// Numbers of the forms at a point: depend only on the geometry, so they are common to all couplings and all c. The first index is the neighbour q - p or q + p.
struct Shape { one: [[[f64; 96]; 2]; 2], side: [[[f64; 32]; 2]; 2], mid: [[[f64; 24]; 2]; 2], raw: [[[f64; 64]; 2]; 5] }
const BLANK: Shape = Shape { one: [[[0.; 96]; 2]; 2], side: [[[0.; 32]; 2]; 2], mid: [[[0.; 24]; 2]; 2], raw: [[[0.; 64]; 2]; 5] };
/// Numbers of the polynomials of all forms at the given p, in order: for each branch one, side, mid, then raw.
struct Scaled(Vec<Vec<f64>>);
impl Forms {
    fn at(&self, up: &[f64; 12]) -> Scaled { Scaled(self.tens.iter().flat_map(|t| [&t.one, &t.side, &t.mid]).chain(self.raw.iter().map(|r| &r.p)).map(|p| p.at(up)).collect()) }
    #[inline(always)]
    fn shape(&self, m: &Scaled, kp: &[f64; 16], px: &[f64; 16], s: &mut Shape) { for (b, t) in self.tens.iter().enumerate() { t.one.both(&m.0[3 * b], kp, px, &mut s.one[b]); t.side.both(&m.0[3 * b + 1], kp, px, &mut s.side[b]); t.mid.both(&m.0[3 * b + 2], kp, px, &mut s.mid[b]); } for (i, r) in self.raw.iter().enumerate() { r.p.both(&m.0[6 + i], kp, px, &mut s.raw[i]); } }
}
/// Couplings of one state on its own series grid: grid, series, (s, m, w).
pub(crate) type Links<'a> = (&'a Cells, &'a [[V8; J]], (f64, f64, f64));
pub(crate) fn forms() -> &'static Forms { static F: std::sync::OnceLock<Forms> = std::sync::OnceLock::new(); F.get_or_init(|| Forms { tens: [Tens::new("TT"), Tens::new("S")], raw: [&RAW1, &RAW2, &SRAW1, &SRAW2, &SV2].map(Scal::new) }) }
/// Points of one momentum and the ghosts of both waves.
struct Page { p: f64, at: Vec<(f64, f64, f64)>, ghost: [f64; 2] }
/// Sets of functions on the series grid: phi - the functions themselves; reg and yreg - rho and Y = 4 rho - 2 z rho' at K(z) = z (index 0) and phi_j z^2 (1 + j), up to TOP + 1.
pub struct Quick { pub ps: Vec<f64>, n: usize, grid: Cells, cut: usize, phi: Vec<f64>, reg: Vec<f64>, yreg: Vec<f64>, page: Vec<Page> }
/// One wave of one momentum: t without the factor 240 / p^4 or 16 / p^4 (parts: TT, scalar, exchange, ghosts), derivatives with respect to m, w, C, D and responses to the rates of w, C, D.
#[derive(Clone, Debug)]
pub struct Wave { pub part: [f64; 4], pub grad: Vec<f64>, pub resp: Vec<f64>, /** derivative with respect to c = (1 - s) / 2 at constant couplings; computed only on request */ pub ins: f64 }
impl Wave { pub fn t(&self) -> f64 { self.part.iter().sum() } }
struct Acc { part: [f64; 3], k: [V8; NK], w: f64, m: f64, bar: Vec<[V8; J]>, fixed: [V8; NK] }
/// Numbers at a point: keys, squared momenta q - p, q, q + p, denominators [branch][point].
struct Here { k: [V8; NK], w: f64, z: [f64; 3], g: [[f64; 3]; 2], /** shares of the neighbours q - p and q + p: [1, 1], or [2, 0] at points where only the first is refined */ f: [f64; 2] }
const FAR: u32 = u32::MAX;
/// How the key was obtained: segment and weights of the series coefficients, or FAR - through lower keys.
struct Way { cell: [u32; NK], h: [[f64; J]; NK] }

/// The halves and sphere points go farther than this from zero: the largest q^2 and (q + p)^2.
const EDGE: f64 = 2.6;
/// Largest argument of the functions in sums at momenta up to p: (p + q)^2 at |q - p| = EDGE; the sum::grid grid has its own limit top, it is farther at p < 14.
pub fn reach(p: f64) -> f64 { ((2. * p + EDGE).powi(2) + 0.1).max(top(p)) }
/// Points (q_x > 0, |q_perp|, weight), measures as in sum::grid. The expression depends on the directions of q and q - p, and at q = 0 and q = p it is not smooth in Cartesian coordinates. So the domain is divided by the plane q_x = p / 2, and in each half the coordinates are polar around its own point: everything is smooth in radius and angle, and convergence is spectral.
/// Farther than 2.6 from both points the regulator is zero.
pub fn halves(p: f64, dens: f64) -> Vec<(f64, f64, f64)> {
    let n = |n: f64| gauss((n * dens).ceil() as usize); let mut cut = vec![0., 0.5 * p, p]; while cut[cut.len() - 1] * 1.8 < 0.4 { cut.push(cut[cut.len() - 1] * 1.8); } let far = cut[cut.len() - 1]; cut.extend([0.4, 0.55, 0.7, 0.85, 1., 1.15, 1.3, 1.45, 1.6, 1.75, 1.9, 2.1, 2.35].iter().filter(|x| (**x > far + 0.05 || **x < far) && [0.5 * p, p].iter().all(|q| (*x - q).abs() > 0.05))); cut.retain(|c| *c < 2.55); cut.push(EDGE); cut.sort_by(f64::total_cmp);
    let mid = p > 1.1 && p < 3.7; let angle = n(if p < 1.1 { 12. } else if p < 2.5 { 22. } else if p < 3.7 { 28. } else if p < 4.5 { 20. } else { 12. }); let along = n(if mid { 12. } else { 9. }); let half = std::f64::consts::FRAC_PI_2; let mut o = vec![];
    for c in cut.windows(2) { for (t, u) in &along { let r = c[0] + (c[1] - c[0]) * (t + 1.) / 2.; let u = u * (c[1] - c[0]) / 2.; let edge = (0.5 * p / r).min(1.).acos();
        // around zero 0 < q_x < p / 2, around p everything to the right of p / 2
        for (at, dir, a, b) in [(0., 1., edge, half), (p, 1., 0., half), (p, -1., edge, half)] { for (t, v) in &angle { let (y, x) = (a + (b - a) * (t + 1.) / 2.).sin_cos(); o.push((at + dir * r * x, r * y, u * v * (b - a) / 2. * r * (r * y).powi(2) * 8. / std::f64::consts::PI)); } } } } o
}
/// Rule of the discs grid: segment length in radius, points per segment, angles g0 + g1 r (1 - (r / 2)^4) at radius r, end in radius. The numbers were chosen in direct::points.
#[derive(Clone, Copy, Debug)]
pub struct Rule { pub step: f64, pub along: f64, pub angle: [f64; 2], pub edge: f64 }
/// The same domains and coordinates as in halves, but the radial segments are longer, and each radius has as many angles as it needs: at small r the integrand hardly depends on the angle, at r > 1.8 the regulator e^{-r^4} damps it. Three times fewer points than halves at the same error. dens is a factor of the number of points.
pub fn discs(p: f64, u: &Rule, dens: f64) -> Vec<(f64, f64, f64)> {
    let n = |n: f64| (n * dens).ceil() as usize; let mut at = vec![0., 0.5 * p]; if p < u.edge - 0.05 { at.push(p); while at[at.len() - 1] * 1.8 < 0.4 { at.push(at[at.len() - 1] * 1.8); } } at.retain(|c| *c < u.edge - 0.05); at.push(u.edge); let mut cut = vec![0.]; for c in at.windows(2) { let k = ((c[1] - c[0]) / u.step - 0.05).ceil().max(1.); cut.extend((1..=k as usize).map(|i| c[0] + (c[1] - c[0]) * i as f64 / k)); }
    let along = gauss(n(u.along)); let half = std::f64::consts::FRAC_PI_2; let mut angles: Vec<Vec<(f64, f64)>> = vec![]; let mut o = vec![];
    for c in cut.windows(2) { for (t, v) in &along { let r = c[0] + (c[1] - c[0]) * (t + 1.) / 2.; let v = v * (c[1] - c[0]) / 2.; let m = n(u.angle[0] + u.angle[1] * r * (1. - (r / 2.).powi(4)).max(0.)); while angles.len() <= m { angles.push(if angles.is_empty() { vec![] } else { gauss(angles.len()) }); } let edge = (0.5 * p / r).min(1.).acos();
        for (at, dir, a, b) in [(0., 1., edge, half), (p, 1., 0., half), (p, -1., edge, half)] { for (t, w) in &angles[m] { let (y, x) = (a + (b - a) * (t + 1.) / 2.).sin_cos(); o.push((at + dir * r * x, r * y, v * w * (b - a) / 2. * r * (r * y).powi(2) * 8. / std::f64::consts::PI)); } } } } o
}
pub fn spread<T: Send>(n: usize, threads: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> { let next = AtomicUsize::new(0); let mut v: Vec<(usize, T)> = std::thread::scope(|s| { let h: Vec<_> = (0..threads.max(1)).map(|_| s.spawn(|| { let mut o = vec![]; loop { let i = next.fetch_add(1, Ordering::Relaxed); if i >= n { return o; } o.push((i, f(i))); } })).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() }); v.sort_by_key(|v| v.0); v.into_iter().map(|v| v.1).collect() }
/// Ghosts at ib = 0, average over directions (frame::ghosts): |V1|^2 of the neighbour q - p multiplied by q^2 (q - p)^2, and the trace V2 multiplied by q^2 (q - p)^2 (q + p)^2, are polynomials in x = q_x, p and y = q_perp^2: (degrees of x, p, y; coefficient multiplied by 240). For the neighbour q + p the sign of x is opposite. The coefficients were found by a fit to frame::ghosts, residual 1e-15, and turned out to be integers.
type Terms = &'static [(i32, i32, i32, f64)];
const GHOST: [[Terms; 2]; 2] = [
    [&[(2, 6, 0, 30.), (3, 5, 0, -60.), (4, 4, 0, 30.), (0, 6, 1, 20.), (1, 5, 1, -80.), (2, 4, 1, 80.), (0, 4, 2, 14.), (1, 3, 2, -64.), (2, 2, 2, 128.), (3, 1, 2, -128.), (4, 0, 2, 64.), (0, 2, 3, 112.), (1, 1, 3, -128.), (2, 0, 3, 128.), (0, 0, 4, 64.)],
     &[(2, 6, 0, 60.), (4, 4, 0, -120.), (6, 2, 0, 60.), (0, 6, 1, 160.), (2, 4, 1, -140.), (4, 2, 1, -60.), (6, 0, 1, 160.), (0, 4, 2, 420.), (2, 2, 2, 268.), (4, 0, 2, 480.), (0, 2, 3, 420.), (2, 0, 3, 480.), (0, 0, 4, 160.)]],
    [&[(2, 6, 0, 45.), (3, 5, 0, 450.), (4, 4, 0, 585.), (5, 3, 0, -7020.), (6, 2, 0, 12420.), (7, 1, 0, -8640.), (8, 0, 0, 2160.), (0, 6, 1, 30.), (1, 5, 1, 150.), (2, 4, 1, -150.), (3, 3, 1, -2880.), (4, 2, 1, 8640.), (5, 1, 1, -8640.), (6, 0, 1, 2880.), (0, 4, 2, 525.), (1, 3, 2, 1740.), (2, 2, 2, -2220.), (3, 1, 2, 960.), (4, 0, 2, -480.), (0, 2, 3, 600.), (1, 1, 3, 960.), (2, 0, 3, -960.), (0, 0, 4, 240.)],
     &[(2, 6, 0, 90.), (4, 4, 0, 1980.), (6, 2, 0, -4230.), (8, 0, 0, 2160.), (0, 6, 1, 780.), (2, 4, 1, 690.), (4, 2, 1, 630.), (6, 0, 1, 6720.), (0, 4, 2, 990.), (2, 2, 2, 3390.), (4, 0, 2, 7200.), (0, 2, 3, 450.), (2, 0, 3, 2880.), (0, 0, 4, 240.)]]];
/// V1 of the neighbours q - p and q + p and V2 at the point (x, y).
fn ghost_at(wave: usize, x: f64, y: f64, p: f64) -> [f64; 3] {
    let y = y * y; let pw = |v: f64| { let mut o = [1.; 9]; for i in 1..9 { o[i] = o[i - 1] * v; } o }; let (px, pp, py) = (pw(x), pw(p), pw(y)); let (q, a, b) = (x * x + y, (x - p).powi(2) + y, (x + p).powi(2) + y);
    let sum = |t: Terms| t.iter().fold([0.; 2], |s, (i, j, k, c)| { let v = c / 240. * px[*i as usize] * pp[*j as usize] * py[*k as usize]; if i % 2 == 0 { [s[0] + v, s[1]] } else { [s[0], s[1] + v] } }); let (u, v) = (sum(GHOST[wave][0]), sum(GHOST[wave][1])); [(u[0] + u[1]) / (q * a), (u[0] - u[1]) / (q * b), v[0] / (q * a * b)]
}
/// Ghosts: do not depend on the couplings. Regulator factor W = d_t P / P.
pub(crate) fn ghost(p: f64, at: &[(f64, f64, f64)], reg: f64) -> [f64; 2] {
    let gh = |z: f64| -> Jet { let v = var(z); let e = mulk(&exp(&mulk(&mul(&v, &v), -1.)), reg); mulk(&div(&mul(&add(&con(1.), &mulk(&mul(&v, &v), 2.)), &e), &add(&v, &e)), 2.) }; let s = Series::new(&Fun::constant(0.), TOP + 1., 1., gh); let mut o = [0.; 2];
    for (qx, y, wt) in at { let z = [(qx - p).powi(2) + y * y, qx * qx + y * y, (qx + p).powi(2) + y * y]; let w = z.map(|z| if z < TOP { s.two(z) } else { (0., 0.) });
        let two = |b: usize| { let (a, b, fa, fb) = (z[1], z[b], w[1], w[b]); if a.max(b) < TOP { s.pair(a, b, fa, fb).1 } else if a == b { 0. } else { ((fb.0 - fa.0) / (b - a) - fa.1) / (b - a) } }; let (l, r) = (two(0), two(2)); for wave in 0..2 { let a = ghost_at(wave, *qx, *y, p); o[wave] -= wt / 2. * (w[1].1 * a[2] + l * a[0] + r * a[1]); } } o
}
impl Quick {
    /// fs - set of functions C and D, reg - factor of the regulator z + reg e^{-z^2}, dens - density of the point grid (halves).
    pub fn new(fs: &[Fun], reg: f64, ps: &[f64], dens: f64, threads: usize) -> Quick { Quick::on(fs, reg, ps, &|p| halves(p, dens), threads) }
    /// The same on own points.
    pub fn on(fs: &[Fun], reg: f64, ps: &[f64], points: &(dyn Fn(f64) -> Vec<(f64, f64, f64)> + Sync), threads: usize) -> Quick {
        let n = fs.len(); let top = ps.iter().map(|p| reach(*p)).fold(0., f64::max); let wide = fs.iter().max_by_key(|f| f.log.len() + f.knot.len() + f.pole.len()).unwrap(); let grid = Cells::new(wide, top); let nc = grid.mid.len(); let cut = grid.edge.partition_point(|e| *e < TOP + 1. - 1e-6).min(nc);
        // A function of the set is a sum of large terms with cancellation. With ordinary numbers its error in neighbouring segments is different, and a double difference with the factor 240 / p^4 gave noise of 400 in S_D(0.02).
        let cf: Vec<Vec<f64>> = fs.iter().map(|f| { assert!(f.pole.iter().zip(&wide.pole).all(|(a, b)| a.0 == b.0) && f.knot.iter().zip(&wide.knot).all(|(a, b)| a.0 == b.0) && f.log.iter().zip(&wide.log).all(|(a, b)| (a.0, a.1) == (b.0, b.1)) && (f.l, f.h, f.far) == (wide.l, wide.h, wide.far), "functions of the set on different nodes"); let c = coefs(f); assert_eq!(c.len(), coefs(wide).len()); c }).collect();
        let one = spread(nc, threads, |i| { let mut z = NIL; z[0] = Dd(grid.mid[i].0, 0.); z[1] = Dd(1., 0.); let t = terms(wide, &z); let f: Vec<Dj> = cf.iter().map(|c| blend(c, &t)).collect(); if i >= cut { return (f, vec![]); }
            let zz = dmul(&z, &z); let e = gaussian(&zz, reg); let p = dadd(&z, &e, 1.); let pp = dmul(&p, &p); let t = terms(wide, &p); let mut r = vec![e]; r.extend(cf.iter().zip(&f).map(|(c, f)| dadd(&dmul(&blend(c, &t), &pp), &dmul(f, &zz), -1.))); (f, r) });
        let mut phi = vec![0.; nc * J * n]; let mut a = vec![0.; cut * J * (n + 1)]; let mut b = a.clone(); for (i, (f, r)) in one.iter().enumerate() { let m = grid.mid[i].0; for k in 0..J { for (j, f) in f.iter().enumerate() { phi[(i * J + k) * n + j] = f[k].0; } for (j, r) in r.iter().enumerate() { let at = (i * J + k) * (n + 1) + j; a[at] = r[k].0; if k + 1 < J { let d = r[k].k(4. - 2. * k as f64).add(r[k + 1].k(-2. * (k + 1) as f64 * m)); b[at] = d.0; } } } }
        let page = spread(ps.len(), threads, |i| { let p = ps[i]; let at = points(p); Page { p, ghost: ghost(p, &at, reg), at } });
        Quick { ps: ps.to_vec(), n, grid, cut, phi, reg: a, yreg: b, page }
    }
    pub fn stat(&self) -> String { format!("segments {}, points {}, {:.0} MB", self.grid.mid.len(), self.page.iter().map(|p| p.at.len()).sum::<usize>(), (8 * (self.phi.len() + self.reg.len() + self.yreg.len()) + self.page.iter().map(|p| 24 * p.at.len()).sum::<usize>()) as f64 / 1e6) }
    /// Series of the six functions at couplings w, c, d.
    fn load(&self, w: f64, c: &[f64], d: &[f64]) -> Vec<[V8; J]> {
        let n = self.n; let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
        (0..self.grid.mid.len()).map(|i| std::array::from_fn(|k| { let r = (i * J + k) * n; let f = &self.phi[r..r + n]; let mut o = [0.; LN]; o[0] = dot(f, c); o[1] = dot(f, d); if i < self.cut { let r = (i * J + k) * (n + 1); for (at, t) in [(2, &self.reg), (4, &self.yreg)] { let t = &t[r..r + n + 1]; o[at] = 0.5 * (w * t[0] + dot(&t[1..], d)); o[at + 1] = -0.25 * (w * t[0] + 3. * dot(&t[1..], c)); } } o })).collect()
    }
    /// All momenta: [S_D, S_C] at each; false - the denominator changes sign, and the sums were not computed. m - mass term, k = s (in the vertices c = (1 - s) / 2).
    pub fn eval(&self, s: f64, m: f64, w: f64, c: &[f64], d: &[f64], threads: usize) -> (Vec<[Wave; 2]>, bool) { self.run(s, m, w, c, d, false, threads) }
    /// ins - compute the derivative with respect to c as well.
    #[allow(clippy::too_many_arguments)]
    pub fn run(&self, s: f64, m: f64, w: f64, c: &[f64], d: &[f64], ins: bool, threads: usize) -> (Vec<[Wave; 2]>, bool) {
        assert!(c.len() == self.n && d.len() == self.n); let f = self.load(w, c, d); let a = |z: f64, v: &V8| [0.5 * m + 0.5 * z * (w + v[1] * z) + v[2], 0.5 * m - 0.25 * z * (w + 3. * v[0] * z) + v[3]]; let first = a(self.grid.mid[0].0, &f[0][0]).map(|x| x > 0.); let ok = f.iter().zip(&self.grid.mid).all(|(f, (z, _))| { let v = a(*z, &f[0]); v[0].is_finite() && v[1].is_finite() && (v[0] > 0.) == first[0] && (v[1] > 0.) == first[1] }); if !ok { return (vec![], false); }
        let order: Vec<usize> = { let mut v: Vec<usize> = (0..self.page.len()).collect(); v.sort_by_key(|i| std::cmp::Reverse(self.page[*i].at.len())); v }; let r = spread(order.len(), threads, |i| self.sum(&self.page[order[i]], &f, s, m, w, ins)); let mut o: Vec<(usize, [Wave; 2])> = order.into_iter().zip(r).collect(); o.sort_by_key(|o| o.0); (o.into_iter().map(|o| o.1).collect(), true)
    }
    fn sum(&self, g: &Page, f: &[[V8; J]], s: f64, m: f64, w: f64, ins: bool) -> [Wave; 2] { let (a, dc) = sums(&[(&self.grid, f, (s, m, w))], g.p, &g.at, [1.; 2], ins, true).remove(0); let mut wv = 0; a.map(|a| { let mut q = self.close(a, g.ghost[wv]); q.ins = dc[wv]; wv += 1; q }) }
    /// Derivatives with respect to the series coefficients into derivatives with respect to the couplings and responses.
    fn close(&self, a: Acc, ghost: f64) -> Wave {
        let n = self.n; let (mut gr, mut re) = (vec![0.; 2 + 2 * n], vec![0.; 1 + 2 * n]); gr[0] = a.m; gr[1] = a.w; let add = |k: f64, x: &[f64], o: &mut [f64]| { for (o, x) in o.iter_mut().zip(x) { *o += k * x; } };
        for (i, b) in a.bar.iter().enumerate() { for (k, b) in b.iter().enumerate() { if b.iter().all(|x| *x == 0.) { continue; } let r = (i * J + k) * n; let f = &self.phi[r..r + n]; add(b[0], f, &mut gr[2..2 + n]); add(b[1], f, &mut gr[2 + n..]);
            if i < self.cut { let r = (i * J + k) * (n + 1); let (p, y) = (&self.reg[r..r + n + 1], &self.yreg[r..r + n + 1]); gr[1] += (0.5 * b[2] - 0.25 * b[3]) * p[0] + (0.5 * b[4] - 0.25 * b[5]) * y[0]; re[0] += (0.5 * b[4] - 0.25 * b[5]) * p[0]; for (o, t, q) in [(2 + n, 0.5, 0), (2, -0.75, 1)] { add(t * b[2 + q], &p[1..], &mut gr[o..o + n]); add(t * b[4 + q], &y[1..], &mut gr[o..o + n]); add(t * b[4 + q], &p[1..], &mut re[o - 1..o - 1 + n]); } } } }
        Wave { part: [a.part[0], a.part[1], a.part[2], ghost], grad: gr, resp: re, ins: 0. }
    }
}
/// Grid point: forms, numbers of the state, P, X, |q_perp|^2 and weight.
struct Spot<'a> { fm: &'a Forms, sh: &'a Shape, h: &'a Here, pp: f64, xx: f64, r: f64, wt: f64 }
impl Spot<'_> { /** All parts of both waves at c = (1 - s) / 2; G - with derivatives. */ fn all<const G: bool>(&self, acc: &mut [Acc; 2], c: f64) { let (h, sh, pp, wt) = (self.h, self.sh, self.pp, self.wt); for b in 0..2 { tens::<G>(&self.fm.tens[b], b, h, &mut acc[0], sh, c, 0.5 * wt); } curved::<G>(&self.fm.raw, h, &mut acc[1], sh, c, pp, self.xx, self.r, wt / 32.); trade::<G>(h, &mut acc[0], pp, 1. - 2. * c, wt * 45. / 36. / 240.); swap::<G>(h, &mut acc[1], pp, c, self.r, wt * pp * pp / 16.); } }
/// One pass over the points for a state: accumulators and the way of obtaining the keys.
struct Pass { acc: [Acc; 2], idle: [Acc; 2], dc: [f64; 2], way: Way, h: Here }
fn blank(n: usize) -> Acc { Acc { part: [0.; 3], k: [[0.; LN]; NK], w: 0., m: 0., bar: vec![[[0.; LN]; J]; n], fixed: [[0.; LN]; NK] } }
/// Both waves of momentum p on the points at (weight as in halves) for each of the states; fw - shares of the neighbours (Here::f), ins - derivative with respect to c, grad - reverse pass.
fn sums(ls: &[Links], p: f64, at: &[(f64, f64, f64)], fw: [f64; 2], ins: bool, grad: bool) -> Vec<([Acc; 2], [f64; 2])> {
    let pp = p * p; let fm = forms(); let num = fm.at(&std::array::from_fn(|i| pp.powi(i as i32))); let mut sh = BLANK; let mut x = [0., pp, 0., 0., 0.];
    let mut ps: Vec<Pass> = ls.iter().map(|(g, f, (_, _, w))| { let n = if grad { f.len() } else { 0 }; let mut q = Pass { acc: [blank(n), blank(n)], idle: [blank(0), blank(0)], dc: [0.; 2], way: Way { cell: [FAR; NK], h: [[0.; J]; NK] }, h: Here { k: [[0.; LN]; NK], w: *w, z: [0.; 3], g: [[0.; 3]; 2], f: fw } };
        // keys without q are the same at all points
        for (i, k) in [(0, K0), (1, KP)] { g.value(f, x[i], k, &mut q.h.k, &mut q.way); } for r in &PAIR[..2] { g.pair(f, &x, r, &mut q.h.k, &mut q.way); } q }).collect();
    for (qx, y, wt) in at {
        let r = y * y; x[2] = qx * qx + r; x[3] = (qx - p).powi(2) + r; x[4] = (qx + p).powi(2) + r; let xx = p * qx; fm.shape(&num, &powers(x[2] / pp, LOW), &powers(xx / pp, 0), &mut sh);
        for ((g, f, (s, m, w)), q) in ls.iter().zip(&mut ps) { let (h, way) = (&mut q.h, &mut q.way); let c = 0.5 * (1. - s);
            for i in 2..5 { g.value(f, x[i], SPOT[i], &mut h.k, way); } for r in &PAIR[2..] { g.pair(f, &x, r, &mut h.k, way); } for r in &TRIO { g.trio(f, &x, r, &mut h.k, way); }
            h.z = [x[3], x[2], x[4]]; for (i, key) in [(0, 20), (1, KQ), (2, 19)] { let (z, v) = (h.z[i], &h.k[key]); h.g[0][i] = 1. / (0.5 * m + 0.5 * z * (w + v[1] * z) + v[2]); h.g[1][i] = 1. / (0.5 * m - 0.25 * z * (w + 3. * v[0] * z) + v[3]); }
            let of = Spot { fm, sh: &sh, h: &q.h, pp, xx, r, wt: *wt }; if grad { of.all::<true>(&mut q.acc, c); } else { of.all::<false>(&mut q.acc, c); }
            // at constant keys everything is quadratic in c, and the central difference is exact
            if ins { for e in [0.5, -0.5] { for a in &mut q.idle { a.part = [0.; 3]; } of.all::<false>(&mut q.idle, c + e); for (d, a) in q.dc.iter_mut().zip(&q.idle) { *d += a.part.iter().sum::<f64>() * 2. * e; } } }
            if grad { for a in &mut q.acc { g.back(&x, &q.way, a); } }
        }
    }
    ls.iter().zip(ps).map(|((g, _, _), mut q)| { if grad { for a in &mut q.acc { for r in &PAIR[..2] { let v = a.fixed[r.0]; g.down(&x, r, &v, &q.way, &mut a.fixed, &mut a.bar); } for k in [K0, KP] { let v = a.fixed[k]; put(&q.way, k, &v, &mut a.bar); } } } (q.acc, q.dc) }).collect()
}
impl Cells {
    #[inline(always)]
    fn value(&self, f: &[[V8; J]], z: f64, key: usize, o: &mut [V8; NK], way: &mut Way) { let c = self.find(z); let t = z - self.mid[c].0; let h = &mut way.h[key]; h[0] = 1.; for k in 1..J { h[k] = h[k - 1] * t; } way.cell[key] = c as u32; o[key] = take(&f[c], h); }
    /// Segment and weights of the series for a difference at close points; None - the points are far apart.
    #[inline(always)]
    pub(crate) fn close<const N: usize>(&self, z: [f64; N]) -> Option<(usize, [f64; J])> {
        let (mut a, mut b) = (z[0], z[0]); for v in z { a = a.min(v); b = b.max(v); } let mid = 0.5 * (a + b); if b - a >= NEAR * (mid + self.gap) { return None; } let c = self.find(mid); let (m, n) = self.mid[c]; if b - a >= NEAR * n { return None; }
        let mut h = [0.; J]; h[0] = 1.; for v in z { for k in 1..J { h[k] += (v - m) * h[k - 1]; } } let mut w = [0.; J]; w[N - 1..J].copy_from_slice(&h[..J + 1 - N]); Some((c, w))
    }
    /// The same with recording in way; false - the points are far apart.
    #[inline(always)]
    fn close_by<const N: usize>(&self, z: [f64; N], key: usize, way: &mut Way) -> bool { match self.close(z) { Some((c, h)) => { way.cell[key] = c as u32; way.h[key] = h; true } None => { way.cell[key] = FAR; false } } }
    /// All keys of a point except those not depending on q (K0, KP and the pairs between them): values and differences without recording the weights.
    #[inline(always)]
    pub(crate) fn keys(&self, f: &[[V8; J]], x: &[f64; 5], o: &mut [V8; NK]) {
        for i in 2..5 { self.just(f, x[i], &mut o[SPOT[i]]); } for r in &PAIR[2..] { self.two(f, x, r, o); }
        for (key, at, p) in &TRIO { if let Some((c, h)) = self.close(at.map(|i| x[i])) { o[*key] = take(&f[c], &h); } else { let (a, b, k) = Self::ends(x, at, p); let (u, v) = (o[a], o[b]); for i in 0..LN { o[*key][i] = k * (u[i] - v[i]); } } }
    }
    /// Keys without q at x = [0, p^2, ..].
    pub(crate) fn fixed(&self, f: &[[V8; J]], x: &[f64; 5], o: &mut [V8; NK]) { for i in 0..2 { self.just(f, x[i], &mut o[SPOT[i]]); } for r in &PAIR[..2] { self.two(f, x, r, o); } }
    #[inline(always)]
    fn two(&self, f: &[[V8; J]], x: &[f64; 5], (key, a, b): &(usize, usize, usize), o: &mut [V8; NK]) { if let Some((c, h)) = self.close([x[*a], x[*b]]) { o[*key] = take(&f[c], &h); } else { let k = 1. / (x[*b] - x[*a]); let (u, v) = (o[SPOT[*a]], o[SPOT[*b]]); for i in 0..LN { o[*key][i] = k * (v[i] - u[i]); } } }
    #[inline(always)]
    fn just(&self, f: &[[V8; J]], z: f64, o: &mut V8) { let c = self.find(z); let (f, t) = (&f[c], z - self.mid[c].0); let mut v = f[J - 1]; for f in f[..J - 1].iter().rev() { for i in 0..LN { v[i] = fma(v[i], t, f[i]); } } *o = v; }
    #[inline(always)]
    fn pair(&self, f: &[[V8; J]], x: &[f64; 5], (key, a, b): &(usize, usize, usize), o: &mut [V8; NK], way: &mut Way) { if self.close_by([x[*a], x[*b]], *key, way) { o[*key] = take(&f[way.cell[*key] as usize], &way.h[*key]); } else { let k = 1. / (x[*b] - x[*a]); let (u, v) = (o[SPOT[*a]], o[SPOT[*b]]); for i in 0..LN { o[*key][i] = k * (v[i] - u[i]); } } }
    /// Two outermost points and the pairs without them: f[a, b, c] = (f without the smallest - f without the largest) / (largest - smallest).
    #[inline(always)]
    fn ends(x: &[f64; 5], at: &[usize; 3], p: &[usize; 3]) -> (usize, usize, f64) { let z = at.map(|i| x[i]); let (mut i, mut k) = (0, 0); for j in 1..3 { if z[j] < z[i] { i = j; } if z[j] >= z[k] { k = j; } } (p[i], p[k], 1. / (z[k] - z[i])) }
    #[inline(always)]
    fn trio(&self, f: &[[V8; J]], x: &[f64; 5], (key, at, p): &(usize, [usize; 3], [usize; 3]), o: &mut [V8; NK], way: &mut Way) { if self.close_by(at.map(|i| x[i]), *key, way) { o[*key] = take(&f[way.cell[*key] as usize], &way.h[*key]); } else { let (a, b, k) = Self::ends(x, at, p); let (u, v) = (o[a], o[b]); for i in 0..LN { o[*key][i] = k * (u[i] - v[i]); } } }
    /// The derivative with respect to a pair goes into the series or into the values.
    #[inline(always)]
    fn down(&self, x: &[f64; 5], (key, a, b): &(usize, usize, usize), v: &V8, way: &Way, k: &mut [V8; NK], bar: &mut [[V8; J]]) { if way.cell[*key] != FAR { put(way, *key, v, bar); } else { let q = 1. / (x[*b] - x[*a]); axpy(q, v, &mut k[SPOT[*b]]); axpy(-q, v, &mut k[SPOT[*a]]); } }
    /// Reverse pass of a point: triples, pairs, values. Keys without q are accumulated until the end of the momentum.
    #[inline(always)]
    fn back(&self, x: &[f64; 5], way: &Way, a: &mut Acc) {
        for (key, at, p) in &TRIO { let v = a.k[*key]; if way.cell[*key] != FAR { put(way, *key, &v, &mut a.bar); } else { let (i, j, q) = Self::ends(x, at, p); axpy(q, &v, &mut a.k[i]); axpy(-q, &v, &mut a.k[j]); } }
        for q in &PAIR[2..] { let v = a.k[q.0]; self.down(x, q, &v, way, &mut a.k, &mut a.bar); } for i in 2..5 { let v = a.k[SPOT[i]]; put(way, SPOT[i], &v, &mut a.bar); } for k in [K0, KP, 1, 10] { let v = a.k[k]; axpy(1., &v, &mut a.fixed[k]); } a.k = [[0.; LN]; NK];
    }
}
/// Points where the hard momentum k is refined towards the sphere k0 as sinh with width s0: a narrow dip of the TT denominator. Of the pair q, q - p one is soft (not farther than 2.6), the other hard; the neighbour q + p gives the same as q - p, so the shares of the neighbours are [2, 0], and q_x goes both ways.
/// Measure d^4q = 4 pi y (k r / p) dk dr, r is the soft momentum, y is the distance to the axis; at the edges in r there is a root, so r is a sine.
pub fn sphere(p: f64, k0: f64, s0: f64, dens: f64) -> Vec<(f64, f64, f64)> {
    const R: f64 = EDGE; let (lo, hi) = (0.5 * p, p + R); let mut e: Vec<f64> = [k0, p, R, p - R, R - p].into_iter().filter(|k| *k > lo + 1e-6 && *k < hi - 1e-6).chain([lo, hi]).collect(); e.sort_by(f64::total_cmp); let g = gauss((8. * dens).ceil() as usize); let mut o = vec![]; let pi = std::f64::consts::PI;
    for e in e.windows(2) { if e[1] - e[0] < 1e-9 { continue; } let (a, b) = (((e[0] - k0) / s0).asinh(), ((e[1] - k0) / s0).asinh()); let n = ((b - a) / 1.2).max((e[1] - e[0]) / 0.35).ceil(); for i in 0..n as usize { let h = (b - a) / n; for (t, u) in &g { let t = a + h * (i as f64 + 0.5 * (1. + t)); let k = k0 + s0 * t.sinh(); let wk = 0.5 * u * h * s0 * t.cosh(); let (r0, r1) = ((p - k).abs(), k.min(R)); if r1 <= r0 { continue; }
        for (t, v) in gauss(((14. + 14. * (r1 - r0)) * dens).ceil() as usize) { let (sn, cs) = (0.5 * pi * t).sin_cos(); let r = 0.5 * (r0 + r1 + sn * (r1 - r0)); let w = wk * v * 0.25 * pi * cs * (r1 - r0); let x = (r * r + p * p - k * k) / (2. * p); let y = (r * r - x * x).max(0.).sqrt(); if y < 1e-12 { continue; } let w = 4. / pi * y * k * r / p * w; o.push((x, y, w)); o.push((p - x, y, w)); } } } } o
}
/// Axis v = ln(1 + z / Z0) - ln(1 + z / far) around a point: the value and the powers v - v0 as series in z. For functions of the local set (only roots in v) the series in v is short: g = sqrt(q), q is quadratic, and 2 q g' = q' g gives the coefficients from the two previous ones.
struct Axis { v0: Dd, pow: Vec<Dj> }
impl Axis {
    fn new(z: &Dj, far: f64) -> Axis { let ln = |l: f64| -> Dj { let b = drec(&dshift(z, l)); let mut o = NIL; o[0] = Dd((z[0].0 / l).ln_1p(), 0.); for i in 1..J { let mut s = Dd(0., 0.); for j in 1..=i { s = s.add(z[j].mul(b[i - j]).k(j as f64)); } o[i] = s.k(1. / i as f64); } o }; let mut v = ln(Z0); if far > 0. { v = dadd(&v, &ln(far), -1.); } let v0 = v[0]; v[0] = Dd(0., 0.); let mut one = NIL; one[0] = Dd(1., 0.); let mut pow = vec![one, v]; for i in 2..J { let p = dmul(&pow[i - 1], &v); pow.push(p); } Axis { v0, pow } }
    /// Whether the function fits: only a constant, v and roots in v with the same far.
    fn fits(f: &Fun, far: f64) -> bool { !f.log.is_empty() && f.far == far && f.b == 0. && f.pole.is_empty() && f.knot.is_empty() }
    fn of(&self, f: &Fun) -> Dj {
        let mut g = NIL; g[0] = self.v0.k(f.slope).add(Dd(f.c, 0.)); g[1] = Dd(f.slope, 0.);
        for (t, h, k) in &f.log { let i = Dd(*h, 0.).inv(); let y = self.v0.add(Dd(-t, 0.)).mul(i); let q0 = y.mul(y).add(Dd(1., 0.)); let r = q0.inv(); let (a, b) = (y.mul(i).mul(r), i.mul(i).mul(r)); let mut p = [Dd(0., 0.), q0.sqrt().k(*k)]; g[0] = g[0].add(p[1]); for n in 0..J - 1 { let e = p[1].mul(a).k((1 - 2 * n as i32) as f64).add(p[0].mul(b).k((2 - n as i32) as f64)); let e = e.mul(Dd(((n + 1) as f64).recip(), 0.)); p = [p[1], e]; g[n + 1] = g[n + 1].add(e); } }
        let mut o = NIL; for (n, g) in g.iter().enumerate() { for i in n..J { o[i] = o[i].add(self.pow[n][i].mul(*g)); } } o
    }
}
/// Four Dd numbers at once.
#[derive(Clone, Copy)]
struct D4(F4, F4);
impl D4 {
    #[inline(always)] fn of(v: [f64; 4]) -> D4 { D4(F4::set(v), F4::ZERO) }
    #[inline(always)] fn add(self, o: D4) -> D4 { let s = self.0 + o.0; let b = s - self.0; let e = (self.0 - (s - b)) + (o.0 - b) + self.1 + o.1; let t = s + e; D4(t, e - (t - s)) }
    #[inline(always)] fn mul(self, o: D4) -> D4 { let p = self.0 * o.0; let e = self.0.madd(o.0, -p) + self.0 * o.1 + self.1 * o.0; let t = p + e; D4(t, e - (t - p)) }
    #[inline(always)] fn k(self, k: f64) -> D4 { let k = F4::all(k); let p = self.0 * k; let e = self.0.madd(k, -p) + self.1 * k; let t = p + e; D4(t, e - (t - p)) }
    #[inline(always)] fn neg(self) -> D4 { D4(-self.0, -self.1) }
    #[inline(always)] fn inv(self) -> D4 { let x = D4(self.0.inv(), F4::ZERO); let e = self.mul(x).neg().add(D4::of([1.; 4])); x.add(e.mul(x)) }
    #[inline(always)] fn sqrt(self) -> D4 { let x = D4(self.0.root(), F4::ZERO); let e = x.mul(x).neg().add(self); x.add(e.mul(D4((x.0 * 2.).inv(), F4::ZERO))) }
    fn total(self) -> Dd { let (a, b) = (self.0.get(), self.1.get()); (0..4).fold(Dd(0., 0.), |s, i| s.add(Dd(a[i], b[i]))) }
}
impl Axis {
    /// of for two functions on the same nodes: the roots in v are shared and taken four at a time.
    fn pair(&self, a: &Fun, b: &Fun) -> [Dj; 2] {
        if a.log.len() != b.log.len() || a.log.iter().zip(&b.log).any(|(a, b)| (a.0, a.1) != (b.0, b.1)) { return [self.of(a), self.of(b)]; }
        let mut g = [[D4(F4::ZERO, F4::ZERO); J]; 2]; let v0 = D4(F4::all(self.v0.0), F4::all(self.v0.1));
        for (u, w) in a.log.chunks(4).zip(b.log.chunks(4)) { let col = |c: &[(f64, f64, f64)], f: fn(&(f64, f64, f64)) -> f64, none: f64| D4::of(std::array::from_fn(|i| c.get(i).map_or(none, f))); let ks = [col(u, |l| l.2, 0.), col(w, |l| l.2, 0.)]; let i = col(u, |l| l.1, 1.).inv(); let y = v0.add(col(u, |l| -l.0, 0.)).mul(i); let q0 = y.mul(y).add(D4::of([1.; 4])); let r = q0.inv(); let (a, b) = (y.mul(i).mul(r), i.mul(i).mul(r));
            let mut p = [D4(F4::ZERO, F4::ZERO), q0.sqrt()]; for (g, k) in g.iter_mut().zip(&ks) { g[0] = g[0].add(p[1].mul(*k)); } for n in 0..J - 1 { let e = p[1].mul(a).k((1 - 2 * n as i32) as f64).add(p[0].mul(b).k((2 - n as i32) as f64)).k(((n + 1) as f64).recip()); p = [p[1], e]; for (g, k) in g.iter_mut().zip(&ks) { g[n + 1] = g[n + 1].add(e.mul(*k)); } } }
        let mut o = [NIL; 2]; for ((o, g), f) in o.iter_mut().zip(&g).zip([a, b]) { let mut g = g.map(|g| g.total()); g[0] = g[0].add(self.v0.k(f.slope)).add(Dd(f.c, 0.)); g[1] = g[1].add(Dd(f.slope, 0.)); for (n, g) in g.iter().enumerate() { for i in n..J { o[i] = o[i].add(self.pow[n][i].mul(*g)); } } } o
    }
}
/// Series of pairs of functions around z; the axis of the local set is shared by them.
fn couples<const N: usize>(fs: [[&Fun; 2]; N], z: &Dj) -> [[Dj; 2]; N] { let far = fs[0][0].far; if fs.iter().flatten().all(|f| Axis::fits(f, far)) { let x = Axis::new(z, far); return fs.map(|[a, b]| x.pair(a, b)); } fs.map(|f| f.map(|f| blend(&coefs(f), &terms(f, z)))) }
/// The denominators of both branches do not change sign up to z = used.
fn clean(grid: &Cells, f: &[[V8; J]], (_, m, w): (f64, f64, f64), used: f64) -> bool { let a = |z: f64, v: &V8| [0.5 * m + 0.5 * z * (w + v[1] * z) + v[2], 0.5 * m - 0.25 * z * (w + 3. * v[0] * z) + v[3]]; let first = a(grid.mid[0].0, &f[0][0]).map(|v| v > 0.); f.iter().zip(&grid.mid).filter(|v| v.1.0 <= used).all(|(f, (z, _))| { let v = a(*z, &f[0]); v[0].is_finite() && v[1].is_finite() && (v[0] > 0.) == first[0] && (v[1] > 0.) == first[1] }) }
/// Couplings x with the regulator from the couplings by, ready for sums at momenta up to last.
pub struct Field { grid: Cells, f: Vec<[V8; J]>, sm: (f64, f64, f64), /** up to which argument of the functions the sign of the denominators is checked */ used: f64, /** the denominators do not change sign */ pub clean: bool }
impl Field {
    pub fn new(x: &State, by: &State, last: f64, threads: usize) -> Field {
        let grid = Cells::least(&[&x.c, &x.d, &by.c, &by.d], reach(last)); let one = |i: usize| -> [V8; J] { let mut z = NIL; let m = grid.mid[i].0; z[0] = Dd(m, 0.); z[1] = Dd(1., 0.); let soft = m < TOP + 1.; let ([c, d], [dz, cz]) = if soft { let [a, b] = couples([[&x.c, &x.d], [&by.d, &by.c]], &z); (a, b) } else { (couples([[&x.c, &x.d]], &z)[0], [NIL; 2]) }; let mut o = [[0.; LN]; J]; for k in 0..J { o[k][0] = c[k].0; o[k][1] = d[k].0; }
            if soft { let zz = dmul(&z, &z); let p = dadd(&z, &gaussian(&zz, by.reg), 1.); let pp = dmul(&p, &p); let [[dp, cp]] = couples([[&by.d, &by.c]], &p); let e = dadd(&p, &z, -1.); for (at, kp, kz, q, g) in [(2, dp, dz, 0.5, 0.5), (3, cp, cz, -0.25, -0.75)] { let r = dadd(&e.map(|v| v.k(q * by.w)), &dadd(&dmul(&kp, &pp), &dmul(&kz, &zz), -1.), g); for k in 0..J { o[k][at] = r[k].0; if k + 1 < J { o[k][at + 2] = r[k].k(4. - 2. * k as f64).add(r[k + 1].k(-2. * (k + 1) as f64 * m)).0; } } } } o };
        let f = spread(grid.mid.len(), threads, one); /* in the sum the hard momentum is not farther than EDGE from the external one; for the pair q, q + p with both hard the regulator is zero, and above the nodes C and D are a continuation, where a zero of the denominator means nothing */ let used = (last + EDGE).powi(2); let sm = (x.s, x.m, x.w); let clean = clean(&grid, &f, sm, used); Field { grid, f, sm, used, clean }
    }
    /// Couplings x from which the field is built, for one-dimensional integrals: the series are taken from here, not built again. ib - gauge.
    pub(crate) fn ready<'a>(&self, x: &'a State, ib: f64) -> Ready<'a> { let g = &self.grid; assert!((x.s, x.m, x.w) == self.sm); let end = g.edge[g.mid.len()]; let cut = self.f.iter().zip(&g.mid).position(|(_, m)| m.0 >= TOP + 1.).unwrap_or(g.mid.len()); let of = |lane: usize, n: usize| Series::ready(g.edge[..n].to_vec(), g.mid[..n].iter().zip(&self.f).map(|((m, r), f)| (*m, *r, std::array::from_fn(|k| f[k][lane]))).collect(), g.edge[n]); let all = g.mid.len(); Ready::of(x, ib, end, self.used, of(0, all), of(1, all), [of(2, cut), of(3, cut)], [of(4, cut), of(5, cut)]) }
    /// S_D and S_C without ghosts and without the factors 240 / p^4 and 16 / p^4.
    pub fn sum(&self, p: f64, at: &[(f64, f64, f64)], fw: [f64; 2]) -> [f64; 2] { Field::sums(&[self], p, at, fw).remove(0) }
    /// Field of the imaginary parts of C, D and w to the field with the same regulator by: rho and Y are zeros.
    pub fn side(x: &State, by: &State, last: f64, threads: usize) -> Field { let mut o = Field::new(x, by, last, threads); for f in &mut o.f { for v in f.iter_mut() { v[2..].fill(0.); } } o }
    /// Regulator multiplied by G = 1 + up, with dG / dln(1/k) = v: rho -> G rho, Y -> G Y - v rho. The signs of the denominators are checked anew.
    pub fn grown(mut self, (up, v): (f64, f64)) -> Field { for f in &mut self.f { for f in f.iter_mut() { for l in 2..4 { f[l + 2] = (1. + up) * f[l + 2] - v * f[l]; f[l] *= 1. + up; } } } self.clean = clean(&self.grid, &self.f, self.sm, self.used); self }
    /// To Y of both branches rho[v] is added - the response to the rates of the couplings v = (d w / dt, dC / dt, dD / dt) at constant z, t = ln k, as in State::speed; x are the couplings of the field itself.
    pub fn stir(&mut self, x: &State, v: &State, last: f64, threads: usize) { let o = Field::new(x, v, last, threads); assert!(o.grid.mid == self.grid.mid, "the rates are given on other nodes"); for (a, b) in self.f.iter_mut().zip(&o.f) { for (a, b) in a.iter_mut().zip(b) { for l in 0..2 { a[4 + l] += b[2 + l]; } } } }
    /// Sums at complex couplings self + i im (Field::side): [real, imaginary] parts of [S_D, S_C].
    pub fn turned(&self, im: &Field, p: f64, at: &[(f64, f64, f64)], fw: [f64; 2]) -> [[f64; 2]; 2] { crate::wide::turned(&self.links(), &im.links(), p, at, fw) }
    pub(crate) fn links(&self) -> Links<'_> { (&self.grid, &self.f[..], self.sm) }
    /// The same for several states in one pass: the polynomials of the geometry, the main part of the work, are shared by them.
    pub fn sums(fs: &[&Field], p: f64, at: &[(f64, f64, f64)], fw: [f64; 2]) -> Vec<[f64; 2]> { let l: Vec<Links> = fs.iter().map(|f| f.links()).collect(); crate::wide::sums(&l, p, at, fw) }
}
/// reg e^{-z^2} nearby.
fn gaussian(zz: &Dj, reg: f64) -> Dj { let mut e = NIL; e[0] = Dd(reg * (-zz[0].0).exp(), 0.); for i in 1..J { let mut s = Dd(0., 0.); for j in 1..=i { s = s.add(zz[j].mul(e[i - j]).k(-(j as f64))); } e[i] = s.k(1. / i as f64); } e }
#[inline(always)]
fn take(f: &[V8; J], h: &[f64; J]) -> V8 { let mut o = [0.; LN]; for k in 0..J { axpy(h[k], &f[k], &mut o); } o }
#[inline(always)]
fn put(way: &Way, key: usize, v: &V8, bar: &mut [[V8; J]]) { let b = &mut bar[way.cell[key] as usize]; for k in 0..J { axpy(way.h[key][k], v, &mut b[k]); } }
/// Derivative with respect to the denominator A of branch b at point i.
#[inline(always)]
fn den<const G: bool>(a: &mut Acc, h: &Here, b: usize, i: usize, v: f64) { if !G { return; } let z = h.z[i]; let key = [20, KQ, 19][i]; a.m += 0.5 * v; if b == 0 { a.w += 0.5 * z * v; a.k[key][1] += 0.5 * z * z * v; a.k[key][2] += v; } else { a.w -= 0.25 * z * v; a.k[key][0] -= 0.75 * z * z * v; a.k[key][3] += v; } }
/// Loop of one branch: v - first-order places of the neighbours, u = Q v, qb = Q e_b, Q - convolution of the square of the vertex; keys of the places are at; row - second order in w, C, D (K2), b2 - in -nabla^2; vol - volume.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn merge<const G: bool>(h: &Here, a: &mut Acc, b: usize, at: &[[usize; 6]; 2], v: &[[f64; N1]; 2], u: &[[f64; N1]; 2], qb: &[[f64; N1]; 2], row: &[f64; 1 + 2 * NK], b2: f64, vol: f64, wt: f64) {
    let (r, y) = (2 + b, 4 + b); let (y0, y1, r1, g0) = (h.k[KQ][y], h.k[KQQ][y], h.k[KQQ][r], h.g[b][1]); let mut a2 = row[0] * h.w + r1 * b2; for k in 0..NK { a2 += row[1 + k] * h.k[k][0] + row[1 + NK + k] * h.k[k][1]; } let mut y2 = y1 * b2; let mut t = 0.; let mut dg = 0.; let mut sum = 0.;
    for o in 0..2 { let gj = h.f[o] * h.g[b][2 * o]; let bb = h.f[o] * qb[o][N1 - 1]; // the difference Y[q, q', q] is not zero at hard q either, so the share is needed here too
        let ba = u[o][N1 - 1]; let aa: f64 = (0..N1).map(|i| u[o][i] * v[o][i]).sum(); let yp = h.k[NQ[o]][y]; a2 += h.k[NQQ[o]][r] * bb; y2 += h.k[NQQ[o]][y] * bb; let one = y0 * g0 * g0 * aa - yp * g0 * ba; t += gj * one; dg += gj * (2. * y0 * g0 * aa - yp * ba); sum += gj * aa; if !G { continue; }
        den::<G>(a, h, b, 2 * o, -wt * gj * h.g[b][2 * o] * one); a.k[NQ[o]][y] -= wt * g0 * gj * ba; a.k[NQQ[o]][y] += wt * g0 * bb; a.k[NQQ[o]][r] -= wt * y0 * g0 * g0 * bb;
        let (p, q) = (2. * wt * gj * y0 * g0 * g0, wt * gj * yp * g0); let e: [f64; N1] = std::array::from_fn(|i| p * u[o][i] - q * qb[o][i]); a.w += e[0]; for i in 0..6 { a.k[at[o][i]][0] += e[1 + i]; a.k[at[o][i]][1] += e[7 + i]; } a.k[NQ[o]][r] += e[N1 - 1]; }
    a.part[b] += wt * (t + y2 * g0 - y0 * g0 * g0 * a2 + vol * y0 * g0); if !G { return; } den::<G>(a, h, b, 1, -wt * g0 * g0 * (dg + y2 - 2. * y0 * g0 * a2 + vol * y0)); a.k[KQ][y] += wt * g0 * (g0 * (sum - a2) + vol); a.k[KQQ][y] += wt * g0 * b2; let q = -wt * y0 * g0 * g0; a.k[KQQ][r] += q * b2; a.w += q * row[0]; for k in 0..NK { a.k[k][0] += q * row[1 + k]; a.k[k][1] += q * row[1 + NK + k]; }
}
#[inline(always)]
fn slots(h: &Here, at: &[usize; 6], o: usize, r: usize) -> [f64; N1] { let mut v = [0.; N1]; v[0] = h.w; for i in 0..6 { v[1 + i] = h.k[at[i]][0]; v[7 + i] = h.k[at[i]][1]; } v[N1 - 1] = h.k[NQ[o]][r]; v }
/// TT and scalar loops in S_D.
#[allow(clippy::too_many_arguments)]
fn tens<const G: bool>(t: &Tens, b: usize, h: &Here, a: &mut Acc, sh: &Shape, c: f64, wt: f64) {
    let at: [[usize; 6]; 2] = [0, 1].map(|o| [KP, KPQ, NP[o], KQ, NQ[o], NB[o]]); let v = [0, 1].map(|o| slots(h, &at[o], o, 2 + b)); let cs = [1., c, c * c]; let (mut u, mut qb) = ([[0.; N1]; 2], [[0.; N1]; 2]); let mut row = [0.; 2 + 2 * NK];
    for o in 0..2 { let g = 1. / h.z[2 * o]; let gs = [1., g, g * g]; for ((i, j, n, b), e) in t.oat.iter().zip(&sh.one[b][o]) { let q = e * cs[*n] * gs[*b as usize]; u[o][*i] += q * v[o][*j]; if i != j || *n == 1 { u[o][*j] += q * v[o][*i]; } if *j == N1 - 1 { qb[o][*i] += q; } }
        for ((s, n, b), e) in t.sat.iter().zip(&sh.side[b][o]) { row[s[o]] += e * cs[*n] * gs[*b as usize]; } }
    for ((s, n), e) in t.mat.iter().zip(&sh.mid[b][1]) { row[*s] += e * cs[*n]; } let b2 = row[BB]; let r: [f64; 1 + 2 * NK] = std::array::from_fn(|i| row[i]); merge::<G>(h, a, b, &at, &v, &u, &qb, &r, b2, 0., wt);
}
/// TT and scalar loops in S_C: vertices tt::loop_c and tt::loop_s by rows over places. r = |q_perp|^2.
#[allow(clippy::too_many_arguments)]
fn curved<const G: bool>(t: &[Scal; 5], h: &Here, a: &mut Acc, sh: &Shape, c: f64, pp: f64, px: f64, r: f64, wt: f64) {
    let at: [[usize; 6]; 2] = [0, 1].map(|o| [KP, NP[o], KPQ, NB[o], NQ[o], KQ]); let cs = [1., c]; let k = h.z[1]; let sk = r / k; let (d, cc) = (1 + NK, 1);
    // TT: helicities 2, 1, 0 with multiplicity 2, 2, 1
    let v = [0, 1].map(|o| slots(h, &at[o], o, 2)); let (mut u, mut qb) = ([[0.; N1]; 2], [[0.; N1]; 2]); let mut row = [0.; 1 + 2 * NK]; let mut b2 = 0.;
    for o in 0..2 { let xx = [-px, px][o]; let kj = h.z[2 * o]; let mut m = [[0.; 3]; N1]; for ((i, s, n), e) in t[0].at.iter().zip(&sh.raw[0][o]) { m[*i][*s] += cs[*n] * e; }
        let co = (k + xx) / (k * kj).sqrt(); let pi = pp * (sk * r / kj).sqrt(); for (n, s) in [(2., [1., 0., 0.]), (2., [co, 0.5 * pi, 0.]), (1., [(1. + 2. * co * co) / 3., 2. / 3. * pi * co, 2. / 3. * pi * pi])] {
            let mut l: [f64; N1] = std::array::from_fn(|i| m[i][0] * s[0] + m[i][1] * s[1] + m[i][2] * s[2]);
            let nn = 16. * s[0] * s[0]; b2 += n * (nn * (0.75 * k + 0.25 * kj) - 4. * s[0] * ((6. * k + 6. * xx + 4. * pp) * s[0] + 4. * s[1])); let q = 4. * n * s[0]; row[0] += q * l[0] + n * nn * 0.125 * (3. * k + kj); for i in 0..6 { row[cc + at[o][i]] += q * l[1 + i]; row[d + at[o][i]] += q * l[7 + i]; } row[d + KQ] += n * nn * 0.375 * k * k; row[d + NB[o]] += n * nn * 0.125 * kj * kj;
            l[0] += s[0] * (k + kj); l[12] += s[0] * k * k; l[10] += s[0] * kj * kj; l[N1 - 1] = -(k + kj + pp) * s[0] - 4. * s[1]; let x = n * (0..N1).map(|i| l[i] * v[o][i]).sum::<f64>(); let y = n * l[N1 - 1]; for i in 0..N1 { u[o][i] += x * l[i]; qb[o][i] += y * l[i]; } } }
    let s = [5., 5. / 3. * pp * sk, 2. / 3. * (pp * sk).powi(2)]; for ((i, j, n), e) in t[1].at.iter().zip(&sh.raw[1][1]) { row[*i] += cs[*n] * e * s[*j]; } b2 += (20. * k + 36. * pp) * s[0] + 16. * s[1]; row[0] -= 8. * k * s[0]; row[d + KQ] -= 8. * k * k * s[0]; merge::<G>(h, a, 0, &at, &v, &u, &qb, &row, b2, -80., wt);
    // scalar
    let v = [0, 1].map(|o| slots(h, &at[o], o, 3)); let (mut u, mut qb) = ([[0.; N1]; 2], [[0.; N1]; 2]); let mut row = [0.; 1 + 2 * NK]; let mut b2 = 0.; let n0 = 0.75 * k * k;
    for o in 0..2 { let xx = [-px, px][o]; let kj = h.z[2 * o]; let nn = 0.75 * k * kj; let mut l = [0.; N1]; for ((i, _, n), e) in t[2].at.iter().zip(&sh.raw[2][o]) { l[*i] += cs[*n] * e / nn; }
        let n1 = (-2.5 * pp * k - 1.5 * pp * xx + xx * xx) / nn; let bw = (-1.5 * pp * pp * (k + xx) - 7.5 * pp * k * k - 13.5 * pp * k * xx - 6. * pp * xx * xx - 1.5 * k.powi(3) - 4.5 * k * k * xx - 3. * k * xx * xx) / nn; b2 += n1 * n1 * (0.75 * k + 0.25 * kj) - n1 * bw; let q = n1 * n1; row[0] -= n1 * l[0] + q * 0.0625 * (3. * k + kj); for i in 0..6 { row[cc + at[o][i]] -= n1 * l[1 + i]; row[d + at[o][i]] -= n1 * l[7 + i]; } row[cc + KQ] -= q * 0.5625 * k * k; row[cc + NB[o]] -= q * 0.1875 * kj * kj;
        l[0] += 0.125 * n1 * (k + kj); l[6] += 0.375 * n1 * k * k; l[4] += 0.375 * n1 * kj * kj; l[N1 - 1] = bw - 0.5 * n1 * (k + kj); let x: f64 = (0..N1).map(|i| l[i] * v[o][i]).sum(); for i in 0..N1 { u[o][i] = x * l[i]; qb[o][i] = l[N1 - 1] * l[i]; }
        let f = (2. * xx - pp) * (pp * k - xx * xx) / (kj * kj) / n0; let g = f * (2. * pp - 4. * k + 4. * xx); b2 += f * (2. * pp * pp + 14. * pp * k + 16. * pp * xx - 4. * k * k - 4. * k * xx) - g * k; for ((i, _, n), e) in t[4].at.iter().zip(&sh.raw[4][o]) { row[*i] += f * cs[*n] * e; } row[0] += 0.25 * g * k; row[cc + KQ] += 0.75 * g * k * k; }
    let n2 = (4. * pp * k + 2. * px * px) / n0; b2 += (4. * pp * pp * k + 30. * pp * k * k + 2. * pp * px * px + 3. * k.powi(3) + 6. * k * px * px) / n0 - n2 * k; for ((i, _, n), e) in t[3].at.iter().zip(&sh.raw[3][1]) { row[*i] += cs[*n] * e / n0; } row[0] += 0.25 * n2 * k; row[cc + KQ] += 0.75 * n2 * k * k; merge::<G>(h, a, 1, &at, &v, &u, &qb, &row, b2, -16., wt);
}
/// Weight of the exchange: f Y / (A0^2 Aj), mode q of branch b, the neighbour of the other; returns the factor of f and distributes the derivatives.
#[inline(always)]
fn chain<const G: bool>(h: &Here, a: &mut Acc, b: usize, o: usize, f: f64) -> f64 { let (g0, gj, y) = (h.g[b][1], h.g[1 - b][2 * o], h.k[KQ][4 + b]); let q = h.f[o] * g0 * g0 * gj; let v = f * y * q; a.part[2] += v; if !G { return 0.; } a.k[KQ][4 + b] += f * q; den::<G>(a, h, b, 1, -2. * v * g0); den::<G>(a, h, 1 - b, 2 * o, -v * gj); y * q }
/// Scalar - TT exchange in S_C, vertex closed::exchange_full.
fn swap<const G: bool>(h: &Here, a: &mut Acc, z: f64, c: f64, r: f64, wt: f64) {
    for o in (0..2).filter(|o| h.f[*o] != 0.) { for b in 0..2 { // b = 0: mode q is TT, the neighbour is scalar; b = 1 - the other way round
        let (k, q) = if b == 0 { (h.z[1], h.z[2 * o]) } else { (h.z[2 * o], h.z[1]) }; let (sc, scp, ttp) = if b == 0 { (NB[o], NP[o], KPQ) } else { (KQ, KPQ, NP[o]) }; let v = 3. * k - 3. * q + z + 2. * c * (q - 2. * k - 2. * z); let l = [(sc, 0, q), (scp, 0, 3. * z * q), (KP, 0, -z * v / q), (ttp, 1, k / 6. * (2. * k - 3. * q)), (NQ[o], 1, k / 6. * (2. * k - 3. * z)), (scp, 1, k / 6. * (3. * k - 2. * z - 2. * q))]; let lw = -(2. + v / q) / 3.;
        let u = lw * h.w + l.iter().map(|(k, i, x)| x * h.k[*k][*i]).sum::<f64>(); let f = wt * (r / k).powi(2); let d = 2. * f * u * chain::<G>(h, a, b, o, f * u * u); if !G { continue; } a.w += d * lw; for (k, i, x) in l { a.k[k][i] += d * x; } } }
}
/// Scalar - TT exchange in S_D, vertex closed::trade; the weight includes 1 / 9 from it.
fn trade<const G: bool>(h: &Here, a: &mut Acc, pp: f64, s: f64, wt: f64) {
    for o in (0..2).filter(|o| h.f[*o] != 0.) { for b in 0..2 { let (kk, z) = if b == 0 { (h.z[1], h.z[2 * o]) } else { (h.z[2 * o], h.z[1]) }; let (sc, scp, ttp) = if b == 0 { (NB[o], NP[o], KPQ) } else { (KQ, KPQ, NP[o]) }; let (pk, qk, qp) = (0.5 * (z - pp - kk), 0.5 * (pp - z - kk), 0.5 * (kk - z - pp));
        // rows a, b, g in w, C(z), D(p), D[z, kk], D[z, p], D[p, kk]
        let (oa, ob) = (2. * qk / z - s, 4. * s / z); let la = [pp + pp * oa, 3. * pp * z, pp * pp * oa, 2. * kk * qp * (qp + 0.5 * pp), 2. * pp * qk * (qk + 0.5 * kk), -0.5 * pp * kk * (pp + kk + z)]; let lb = [pp * ob, 0., pp * pp * ob, 4. * kk * qp, 4. * pp * qk, -2. * pp * kk]; let lg = [0., 0., 0., 2. * kk, 2. * pp, 0.];
        let x = [h.w, h.k[sc][0], h.k[KP][1], h.k[NQ[o]][1], h.k[scp][1], h.k[ttp][1]]; let dot = |l: &[f64; 6]| (0..6).map(|i| l[i] * x[i]).sum::<f64>(); let (va, vb, vg) = (dot(&la), dot(&lb), dot(&lg));
        let c = (pk * pk / (pp * kk)).min(1.); let s = 1. - c; let m = pp * kk; let aa = (19. + 22. * c + 4. * c * c) / 45.; let ab = -pk * s * (1. / 3. - 4. * s / 45.); let bb = m * s * s * (0.1 + 4. * c / 45.); let ah = 2. / 45. * m * s * s * (1. + 2. * c); let bh = -4. / 45. * m * pk * s * s * s; let hh = 4. / 45. * m * m * s.powi(4);
        let (ea, eb, eg) = (aa * va + ab * vb + ah * vg, ab * va + bb * vb + bh * vg, ah * va + bh * vb + hh * vg); let d = 2. * wt * chain::<G>(h, a, b, o, wt * (ea * va + eb * vb + eg * vg)); if !G { continue; } let e: [f64; 6] = std::array::from_fn(|i| d * (ea * la[i] + eb * lb[i] + eg * lg[i])); a.w += e[0]; for (i, (k, l)) in [(sc, 0), (KP, 1), (NQ[o], 1), (scp, 1), (ttp, 1)].into_iter().enumerate() { a.k[k][l] += e[1 + i]; } } }
}
#[cfg(test)]
mod tests {
    use super::*;
    /// The closed formulas of the ghosts are the average of the frame::ghosts matrices over directions.
    #[test]
    fn ghosts_closed() { for wave in 0..2 { let ds = dirs(wave); for (x, y, p) in [(0.3, 0.5, 0.7), (-1.1, 0.2, 0.4), (0.9, 1.3, 2.), (0.05, 0.02, 0.03), (6.2, 0.7, 6.)] { let mut o = [0.; 3]; for d in &ds { let q = [x, y * d[0], y * d[1], y * d[2]].map(|v| [v; crate::cx::L]); let g = crate::frame::ghosts(&crate::frame::Fr::new(&q, p, WAVES[wave]), 0.); for i in 0..3 { o[i] += g[i][0] / ds.len() as f64; } } let g = ghost_at(wave, x, y, p); for i in 0..3 { assert!((g[i] / o[i] - 1.).abs() < 1e-10, "wave {wave} ({x} {y} {p}) {i}: {} {}", g[i], o[i]); } } } }
    /// Where both sums go over the same points, the grid is sparse.
    const SAME: f64 = 0.25;
    const P: [f64; 9] = [0., 0.3, 0.7, 1.2, 1.8, 2.6, 4., 7., 12.];
    fn base() -> Vec<Fun> { (0..9).map(|j| Fun::nodal(&P, &[0.3], &std::array::from_fn::<f64, 9, _>(|i| (i == j) as u8 as f64))).collect() }
    fn links(sc: f64) -> (Vec<f64>, Vec<f64>) { (P.iter().map(|p| sc * 0.4 / (1. + 0.3 * p * p)).collect(), P.iter().map(|p| 0.1 / (1. + 0.2 * p * p)).collect()) }
    /// Parts at couplings x and regulator r: S_D and the exchange with ghosts are the direct sum of the general expression of the action (sum::Table); the S_C loops are the formulas tt, their integrand differs from the direct one by a change of coordinates, and on one grid the sums differ by 1e-5 (tt::loop_is_exact cross-checks them on two grids).
    fn direct(p: f64, wave: usize, r: &Ready) -> [f64; 4] { let mut a = crate::sum::shared(p, wave, 0., SAME).parts(r, 1); if wave == 1 { a[0] = loop_c(p, r, SAME); a[1] = loop_s(p, r, SAME); } a }
    fn state(s: f64, m: f64, w: f64, c: &[f64], d: &[f64], reg: f64) -> State { State { s, m, w, c: Fun::nodal(&P, &[0.3], c), d: Fun::nodal(&P, &[0.3], d), reg } }
    fn same(p: f64, s: f64, m: f64, reg: f64) { let (c, d) = links(if m > 0. { -1. } else { 1. }); let q = Quick::on(&base(), reg, &[p], &|p| crate::sum::grid(p, SAME), 2); let (o, ok) = q.eval(s, m, 0.25, &c, &d, 1); assert!(ok); let x = state(s, m, 0.25, &c, &d, reg); let r = x.ready(0., top(p)); assert!(r.clean);
        for wave in 0..2 { let a = direct(p, wave, &r); let k = AMP[wave] / p.powi(4); for i in 0..4 { let b = o[0][wave].part[i] * k; assert!((a[i] - b).abs() < 1e-8 * (1. + a[i].abs()), "p {p} s {s} wave {wave} part {i}: {} {b}", a[i]); } } }
    #[test]
    fn same_small() { same(0.4, 0., 0., 2.); }
    /// The working momenta of the descent are from 0.03 to 60 (here above 25 the state itself changes sign); at zero rounding is amplified by division by p^4.
    #[test]
    fn same_far() { for p in [0.1, 6., 20.] { same(p, 0., 0., 2.); } }
    #[test]
    fn same_middle() { same(1.3, 0., 0., 1.7); }
    #[test]
    fn same_large() { same(2.5, 0., 0., 2.5); }
    #[test]
    fn same_massive() { same(0.7, 0.6, 1., 1.); }
    /// Derivatives against central differences.
    fn slope(p: f64, s: f64, m: f64) { let (c, d) = links(if m > 0. { -1. } else { 1. }); let q = Quick::new(&base(), 2., &[p], 0.7, 2); let mut x = vec![m, 0.25]; x.extend(&c); x.extend(&d); let run = |x: &[f64]| q.eval(s, x[0], x[1], &x[2..11], &x[11..], 1).0.remove(0); let o = run(&x);
        for j in 0..x.len() { let h = 1e-5; let (mut a, mut b) = (x.clone(), x.clone()); a[j] += h; b[j] -= h; let (a, b) = (run(&a), run(&b)); for w in 0..2 { let n = (a[w].t() - b[w].t()) / (2. * h); assert!((n - o[w].grad[j]).abs() < 1e-6 * (n.abs() + 1e-2), "p {p} wave {w} coupling {j}: {n} {}", o[w].grad[j]); } } }
    /// Derivative with respect to c against the difference in s.
    #[test]
    fn slope_c() { let (c, d) = links(-1.); let q = Quick::new(&base(), 1., &[0.4, 1.3], 0.7, 2); let at = |s: f64| q.run(s, 1., 0.25, &c, &d, true, 1).0; let (o, a, b) = (at(0.6), at(0.59), at(0.61)); for i in 0..2 { for w in 0..2 { let n = (a[i][w].t() - b[i][w].t()) / 0.01; assert!((n - o[i][w].ins).abs() < 1e-9 * (1. + n.abs()), "{i} {w}: {n} {}", o[i][w].ins); } } }
    #[test]
    fn slope_small() { slope(0.3, 0., 0.); }
    #[test]
    fn slope_massive() { slope(1.3, 0.6, 1.); }
    /// Responses to the rates of the couplings against direct sums where rho[v] stands instead of Y.
    fn speeds(p: f64, s: f64, m: f64) { let (c, d) = links(if m > 0. { -1. } else { 1. }); let o = Quick::on(&base(), 2., &[p], &|p| crate::sum::grid(p, SAME), 2).eval(s, m, 0.25, &c, &d, 1).0.remove(0); let st = state(s, m, 0.25, &c, &d, 2.); let v = state(s, 0., 0.3, &d, &c, 2.); let r = st.speed(&v, 0., top(p));
        for w in 0..2 { let a: f64 = direct(p, w, &r)[..3].iter().sum(); let b = AMP[w] / p.powi(4) * (0.3 * o[w].resp[0] + (0..9).map(|j| d[j] * o[w].resp[1 + j] + c[j] * o[w].resp[10 + j]).sum::<f64>()); assert!((a - b).abs() < 1e-8 * (1. + a.abs()), "p {p} wave {w}: {a} {b}"); } }
    #[test]
    fn speeds_small() { speeds(0.3, 0., 0.); }
    #[test]
    fn speeds_massive() { speeds(1.3, 0.6, 1.); }
    /// A zero of the denominator beyond the momenta that enter the sum is not a failure, but inside them it is a failure.
    #[test]
    fn zero_beyond() { let (c, d) = links(1.); let x = state(0., 0., 0.25, &c, &d, 2.); let far = |k: f64| -> State { let p: Vec<f64> = (0..80).map(|i| 0.25 * i as f64).collect(); State { d: Fun::engine(&p, &p.iter().map(|p| -0.25 * p * p / k.powi(4)).collect::<Vec<_>>(), 2., 8.), ..x.clone() } }; let (a, b) = (Field::new(&far(8.), &x, 4.5, 2), Field::new(&far(6.), &x, 4.5, 2)); assert!(a.clean && !b.clean); let v = a.sum(4.5, &halves(4.5, 1.), [1.; 2]); assert!(v.iter().all(|v| v.is_finite())); }
    /// The field of couplings gives the same sums as the set of functions, and the points refined towards the sphere give the same as halves, for a moderate dip of the denominator.
    #[test]
    fn field_and_sphere() { let (c, d) = links(1.); let x = state(0., 0., 0.25, &c, &d, 2.); let q = Quick::new(&base(), 2., &[1.3], 1., 2).eval(0., 0., 0.25, &c, &d, 1).0.remove(0); let f = Field::new(&x, &x, 4.5, 2); assert!(f.clean); let v = f.sum(1.3, &halves(1.3, 1.), [1.; 2]); for w in 0..2 { let t = q[w].t() - q[w].part[3]; assert!((v[w] - t).abs() < 1e-11 * (1. + t.abs()), "{w}: {} {t}", v[w]); }
        let dip: Vec<f64> = P.iter().map(|p| -0.25 * 0.9 * (p / 4.).powi(2) * 2. / (1. + (p / 4.).powi(4)) / (p * p).max(0.1)).collect(); let y = state(0., 0., 0.25, &c, &dip, 2.); let f = Field::new(&y, &x, 4.5, 2); assert!(f.clean); for p in [1.3, 3., 4.5] { let (a, b) = (f.sum(p, &halves(p, 2.5), [1.; 2]), f.sum(p, &sphere(p, 4., 0.3, 1.8), [2., 0.])); for w in 0..2 { assert!((a[w] - b[w]).abs() < 1e-6 * a[w].abs(), "p {p} wave {w}: {} {}", a[w], b[w]); } } }
    /// Sums four points at a time (wide::sums) are the same as one at a time (sums), for any remainder of points, at zero and far away, with both neighbours and with one. Rounding is from terms of order one, at zero the sum itself is much smaller than them. Prints the time per point.
    #[test]
    fn four_at_once() { let (c, d) = links(1.); let x = state(0., 0., 0.25, &c, &d, 2.); let mut e = d.clone(); e[2] *= 1.3; let y = state(0., 0., 0.31, &c, &e, 2.); let (f, g) = (Field::new(&x, &x, 21., 2), Field::new(&y, &x, 21., 2)); let ls: Vec<Links> = [&f, &g].iter().map(|f| (&f.grid, &f.f[..], f.sm)).collect();
        for (p, at, fw) in [(0.03, halves(0.03, 0.8), [1.; 2]), (0.4, halves(0.4, 0.8)[..1001].to_vec(), [1.; 2]), (3., halves(3., 0.8), [1.; 2]), (4.5, sphere(4.5, 4., 0.1, 0.8), [2., 0.]), (20., halves(20., 0.8), [1.; 2])] { let t = std::time::Instant::now(); let a = sums(&ls, p, &at, fw, false, false); let t1 = t.elapsed(); let b = crate::wide::sums(&ls, p, &at, fw); let t2 = t.elapsed() - t1; println!("p {p}: points {}, one at a time {:.0} ns, four at a time {:.0} ns", at.len(), 1e9 * t1.as_secs_f64() / at.len() as f64, 1e9 * t2.as_secs_f64() / at.len() as f64);
            for (a, b) in a.iter().zip(&b) { for w in 0..2 { let v: f64 = a.0[w].part.iter().sum(); let size = a.0[w].part.iter().fold(0f64, |m, v| m.max(v.abs())); assert!((v - b[w]).abs() < 1e-10 * (1. + size), "p {p} wave {w}: {v} {}", b[w]); } } } }
    /// M_F against the pole of the loops, as sum::tests::pole, but on own points: the sums without subtraction go as 2 M_F / p^2 and -10 M_F / p^2.
    #[test]
    fn pole() { let (c, d) = links(1.); let x = state(0., 0., 0.25, &c, &d, 2.); let m = x.ready(-4e-9, 40.).mf(); let p = [0.04, 0.055, 0.075, 0.1]; let o = Quick::new(&base(), 2., &p, 2.2, 4).eval(0., 0., 0.25, &c, &d, 4).0;
        for (w, k) in [(1, 2.), (0, -10.)] { let v = p.iter().zip(&o).map(|(p, o)| AMP[w] * o[w].t() / (p * p * k)).collect(); let e = solve(p.iter().map(|p| vec![1., p * p, p * p * p.ln(), p.powi(4) * p.ln()]).collect(), v)[0]; assert!((e - m).abs() < 1e-4 * (1. + m.abs()), "{w}: {e} {m}"); } }
    /// The short series in v is the same as the general one, and it is also the series of the function itself.
    #[test]
    fn axis_series() { let p: Vec<f64> = std::iter::once(0.).chain((0..40).map(|i| 0.02 * 1.18f64.powi(i))).collect(); let v: Vec<f64> = p.iter().map(|p| 0.3 / (1. + p) + 0.05 * (2. * p).sin()).collect(); let f = Fun::engine(&p, &v, 2., 8.); for z in [1e-4, 0.03, 0.9, 7., 120.] { let mut x = NIL; x[0] = Dd(z, 0.); x[1] = Dd(1., 0.); /* four roots at once and one at a time - one double precision */ let e = Axis::new(&x, f.far); let (o, t) = (e.pair(&f, &f), e.of(&f)); for o in &o { for k in 0..J { let d = (o[k].0 - t[k].0) + (o[k].1 - t[k].1); let far = d.abs() / t[k].0.abs().max(1e-300); assert!(far < 1e-20, "z {z}, term {k}: {far:e}"); } } let (a, b) = (couples([[&f, &f]], &x)[0][0], blend(&coefs(&f), &terms(&f, &x))); let n = f.near(z); for k in 0..J { let s = n.powi(k as i32); assert!((a[k].0 - b[k].0).abs() * s < 1e-12, "z {z}, term {k}: {} {}", a[k].0 * s, b[k].0 * s); } assert!((a[0].0 - f.at(z)).abs() < 1e-12); } }
    /// The series cover all points of both grids.
    #[test]
    fn covers() { for p in [0.02, 0.7, 3.3, 11., 60.857] { for at in [halves(p, 1.), sphere(p, p.max(1.), 0.05, 1.)] { let far = at.iter().map(|(x, y, _)| (x.abs() + p).powi(2) + y * y).fold(0., f64::max); assert!(far < reach(p), "p {p}: {far} {}", reach(p)); } } }
    #[test]
    fn refuses_zero() { let (c, mut d) = links(1.); for d in &mut d { *d = -0.1; } assert!(!Quick::new(&base(), 2., &[0.4], 0.7, 2).eval(0., 0., 0.25, &c, &d, 1).1); }
}
